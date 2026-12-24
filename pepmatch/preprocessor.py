import hashlib
import json
import os
import struct
import time
from pathlib import Path
from ._rs import rs_preprocess

# preprocess.rs packs each k-mer into a u128, one byte per residue, so no index can be
# built for k above 16.
MAX_INDEX_K = 16

# Every k a search reads an index for. A peptide is searched at the largest of these that
# still splits it into edits + 1 seeds (k_for). Seeds longer than 5 residues find
# nothing faster in a proteome: a 5-mer already occurs only a handful of times, so a larger k
# would add an index and a separate search for no gain (measured on human, caps 4 to 16).
SEARCH_KS = (2, 3, 4, 5)


def k_for(length, edits):
  """The k a peptide of `length` is searched at with `edits` mismatches or indels: the
  largest that still splits it into edits + 1 disjoint k-mers, so at least one of them is
  untouched in any match (pigeonhole) and recall is complete. Floored at 2, the smallest
  index, where a peptide shorter than 2 * (edits + 1) loses that guarantee, and capped at
  5, the largest (see SEARCH_KS): a smaller k only adds seeds, so the guarantee holds."""
  return min(SEARCH_KS[-1], max(SEARCH_KS[0], length // (edits + 1)))


# The .pepidx header: magic, k, protein count, sequence length, unique k-mers, positions,
# metadata length. Every section's size follows from it (see preprocess.rs write_pepidx).
PEPIDX_MAGIC = b'PEPIDX05'
PEPIDX_HEADER = struct.Struct('<8sBIQQQQ')


def check_index(path, k):
  """Raise a ValueError if `path` is not a complete k-mer index for this k. The search reads
  the file by fixed offsets, so a truncated, foreign or mislabeled file would otherwise crash
  inside the engine or return wrong hits."""
  with open(path, 'rb') as f:
    head = f.read(PEPIDX_HEADER.size)
  if len(head) < PEPIDX_HEADER.size or head[:8] != PEPIDX_MAGIC:
    problem = 'is not a PEPMatch index from this version'
  else:
    _, index_k, proteins, residues, kmers, positions, metadata = PEPIDX_HEADER.unpack(head)
    expected = (PEPIDX_HEADER.size + residues + 16 * proteins + metadata
                + kmers * (8 + index_k + 4) + 8 * positions)
    size = os.path.getsize(path)
    if index_k != k:
      problem = f'holds {index_k}-mers, not {k}-mers'
    elif size != expected:
      problem = f'is {size} bytes but its header describes {expected}, so it is incomplete or damaged'
    else:
      return
  raise ValueError(f'{path} {problem}. Delete it and PEPMatch will rebuild it.')


def build_index(fasta, k, path):
  """Build the k-mer index for `fasta` at `path`. Sequence lines before the first header
  belong to no record, so the engine leaves them out; say so rather than drop them silently."""
  if not os.path.isfile(fasta):
    raise FileNotFoundError(f'Proteome file not found: {fasta}')
  orphan = 0
  with open(fasta) as f:
    for line in f:
      if line.startswith('>'):
        break
      orphan += bool(line.strip())
  if orphan:
    print(f'Warning: {fasta} has {orphan} sequence line(s) before its first ">" header; '
          f'they belong to no protein and are left out of the index.')
  os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)   # a Matcher may name a new folder
  rs_preprocess(str(fasta), k, str(path))
  record_source(path, fasta)


# Next to each index, a record of the FASTA it was built from: size, modification time and
# sha256. An index is named only by the FASTA's name and k, so without it a FASTA replaced by
# a new version under the same name would be searched through its old index.
SOURCE_SUFFIX = '.source'


def fasta_sha256(fasta):
  digest = hashlib.sha256()
  with open(fasta, 'rb') as f:
    for block in iter(lambda: f.read(1 << 20), b''):
      digest.update(block)
  return digest.hexdigest()


def record_source(path, fasta, sha256=None):
  """Write the source record for the index at `path`. Best effort: an index in a read-only
  directory still works, its FASTA is just checksummed again on the next search."""
  stat = os.stat(fasta)
  record = {'fasta_size': stat.st_size, 'fasta_mtime_ns': stat.st_mtime_ns,
            'fasta_sha256': sha256 or fasta_sha256(fasta)}
  try:
    with open(str(path) + SOURCE_SUFFIX, 'w') as f:
      json.dump(record, f)
  except OSError:
    pass


def _read_source(path):
  try:
    with open(str(path) + SOURCE_SUFFIX) as f:
      return json.load(f)
  except (OSError, ValueError):
    return None


def _fasta_counts(fasta):
  """(proteins, residues) as the engine reads the FASTA: every '>' line starts a record and
  lines before the first one belong to none."""
  proteins = residues = 0
  with open(fasta, 'rb') as f:
    for line in f:
      if line.startswith(b'>'):
        proteins += 1
      elif proteins:
        residues += len(line.strip())
  return proteins, residues


def _index_counts(path):
  with open(path, 'rb') as f:
    _, _, proteins, residues, _, _, _ = PEPIDX_HEADER.unpack(f.read(PEPIDX_HEADER.size))
  return proteins, residues


def built_from(path, fasta):
  """Whether the index at `path` was built from this FASTA's current content.

  The size and modification time are compared with the record first, which costs nothing
  and is the answer almost every time. Only when they differ (the file was replaced, copied
  or checked out again) is the FASTA checksummed: the same content means only the time
  moved, so the record is updated and nothing is rebuilt. An index from before records
  existed is accepted if its protein count and length match the FASTA's."""
  stat = os.stat(fasta)
  record = _read_source(path)
  if record and (record.get('fasta_size'), record.get('fasta_mtime_ns')) == (stat.st_size, stat.st_mtime_ns):
    return True
  if record:
    sha256 = fasta_sha256(fasta)
    if sha256 != record.get('fasta_sha256'):
      return False
  elif _fasta_counts(fasta) != _index_counts(path):
    return False
  else:
    sha256 = None
  record_source(path, fasta, sha256)
  return True


def ready_index(fasta, path, k):
  """`path` once it holds a complete k-mer index of `fasta`'s current content: built if it is
  missing and rebuilt if the FASTA's content changed since (see built_from), with the same
  progress line prepare_indexes prints. An index whose FASTA is gone is used as it is."""
  state = index_state(fasta, path, k)
  if state != 'ready':
    if not os.path.isfile(fasta):
      raise FileNotFoundError(f'Proteome file not found: {fasta}')
    build_reporting(fasta, k, path, state)
  return path


def elapsed(start):
  """Time since `start` (a time.perf_counter() reading), for the progress lines."""
  seconds = time.perf_counter() - start
  if seconds < 90:
    return f'{seconds:.1f} s'
  minutes, rest = divmod(round(seconds), 60)   # rounded first, so never "1 min 60 s"
  return f'{minutes} min {rest} s'


def index_state(fasta, path, k):
  """'ready' if `path` holds a complete k-mer index of `fasta`'s current content (see
  built_from; an index whose FASTA is gone is used as it is), 'missing' if there is no index,
  'changed' if the FASTA changed since it was built. A damaged index raises (check_index)."""
  if not os.path.isfile(path):
    return 'missing'
  check_index(path, k)
  if not os.path.isfile(fasta) or built_from(path, fasta):
    return 'ready'
  return 'changed'


def build_reporting(fasta, k, path, state, place=''):
  """Build the k-mer index at `path` (state 'missing' or 'changed', see index_state) on one
  progress line, `place` naming its place in a list of builds, e.g. ' (2 of 3)'."""
  what = f'{fasta} changed since it was built, rebuilding' if state == 'changed' else 'building'
  print(f'  k={k}{place}: {what}...', end='', flush=True)
  start = time.perf_counter()
  build_index(fasta, k, path)
  check_index(path, k)
  print(f' done in {elapsed(start)}', flush=True)


def prepare_indexes(fasta, paths, name, need='need'):
  """Make every index in `paths` ({k: path}) ready to search, saying what is being done: the
  proteome, which indexes are needed, which were found and which have to be built, and how
  long each build took. With no k option, this is how a user sees what a search costs.
  `need` words the request, e.g. 'round 1 needs' when later rounds may ask for more."""
  ks = sorted(paths)
  states = {k: index_state(fasta, paths[k], k) for k in ks}
  found = [k for k in ks if states[k] == 'ready']
  todo = [k for k in ks if states[k] != 'ready']
  if todo and not os.path.isfile(fasta):
    raise FileNotFoundError(f'Proteome file not found: {fasta}')

  # A ready index already holds the counts; the FASTA is read for them only when an index is
  # about to be built from it anyway.
  if found:
    counts = _index_counts(paths[found[0]])
  else:
    counts = _fasta_counts(fasta) if todo else None
  print(f'Proteome: {name} ({fasta})' + (f', {counts[0]:,} protein{"s" * (counts[0] != 1)}, {counts[1]:,} residues' if counts else ''))
  if not ks:
    print('Indexes:  none needed')
    return paths
  line = f'Indexes:  {need} k={",".join(map(str, ks))}; '
  line += 'found all' if not todo else f'found {"k=" + ",".join(map(str, found)) if found else "none"}'
  if todo:
    line += f'; building k={",".join(map(str, todo))}'
  print(line)

  for i, k in enumerate(todo, 1):
    build_reporting(fasta, k, paths[k], states[k], f' ({i} of {len(todo)})')
  return paths


class Preprocessor:
  """Preprocesses a proteome FASTA file into a .pepidx binary index
  optimized for fast peptide searching. The index stores k-mer positions,
  protein sequences, and metadata in a single memory-mapped file."""

  def __init__(
    self,
    proteome,
    proteome_name='',
    preprocessed_files_path='.',
  ):
    if not os.path.isfile(str(proteome)):
      raise FileNotFoundError(f'Proteome file not found: {proteome}')

    os.makedirs(preprocessed_files_path, exist_ok=True)
    self.preprocessed_files_path = preprocessed_files_path
    self.proteome_file = str(proteome)

    if not proteome_name:
      self.proteome_name = Path(proteome).stem
    else:
      self.proteome_name = proteome_name

  def index_path(self, k):
    return os.path.join(self.preprocessed_files_path, f'{self.proteome_name}_{k}mers.pepidx')

  def preprocess(self, k=None):
    """Build every index a search can read (k in SEARCH_KS), keeping the ones that are
    already there and match the FASTA, and return their paths. Any search of this proteome
    then finds its index ready.

    With `k`, build that one index instead, as <proteome_name>_<k>mers.pepidx, replacing
    any index already there."""
    if k is None:
      paths = list(prepare_indexes(self.proteome_file, {k: self.index_path(k) for k in SEARCH_KS},
                                   self.proteome_name).values())
      size = sum(os.path.getsize(path) for path in paths)
      size = f'{size / 1e9:.1f} GB' if size >= 1e9 else f'{size / 1e6:.1f} MB'
      print(f"{self.proteome_name} indexes ready in {self.preprocessed_files_path}: "
            f"k={', '.join(map(str, SEARCH_KS))} ({len(paths)} files, {size})")
      return paths
    if k < 2:
      raise ValueError('k must be >= 2.')
    if k > MAX_INDEX_K:
      raise ValueError(f'k must be <= {MAX_INDEX_K}, the longest k-mer the index can store.')
    output_path = self.index_path(k)
    print(f"Preprocessing {self.proteome_name} with k={k}...")
    build_index(self.proteome_file, k, output_path)
    print(f"Saved to {output_path}")
