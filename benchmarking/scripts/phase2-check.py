"""Phase 2: the whole integration branch checked against master (build plan, section 6).

Builds are given as --variant NAME=FOLDER, each an unpacked wheel; the first is master, the
second the branch. Every search runs in a fresh process with only its build's folder on
sys.path, so the builds share the Python and polars and differ only in pepmatch; a worker
refuses to run if pepmatch was imported from anywhere else.

Parts (--parts, default compare,oracles):

compare: every query set x mode, master and branch.
  Timing: a cold process (empty index folder: first-use cost, index builds) and a warm one
  (one untimed search, then at least --repeats timed ones, more until --min-timed-s, at most
  --max-repeats; the median is reported). For the branch, the time spent in the reverse
  (Short Targets) search is reported separately: it is new work on every search.
  Rows, from the warm run's last result:
    exact / mm1-3 / indel1-2   the branch's forward rows (Direction == forward, without the
        new Query start, Query end and Direction columns) equal master's hit rows, as a multiset over
        every column the two share, so order inside and between queries may differ (the
        indel search now lists a query's hits by protein, then position, and master's put
        the k = 2 group first). The queries with no forward hit are the same. Reverse rows
        are new and only counted.
    best    master's best match has no indels, so per query the branch's edit count must be
        no higher than master's; queries that improved are counted by Mutation Type, and
        a query master matched that the branch did not is a failure.
    counts_mm1 / counts_mm2   master's Count equals the branch's Forward, per query and level.
    counts_indel1   branch only (master cannot count indel hits).
oracles: the branch alone, against brute-force definitions (pepmatch/tests' oracles).
  reverse   synthetic entries and queries with planted hits, in all five search modes:
            every row reported (forward and reverse) is a valid alignment with the right edit
            count, and every row the seed guarantee covers is found (entries from 5 residues).
  reverse-human   the human proteome's entries of 5-49 standard residues found inside the
            human paper sets' and two mixed sets' queries (the smallest and mixed-10000),
            exact and with 1 mismatch, against a brute-force scan: nothing invalid, nothing
            missed.
  best      a small proteome cut from human: each query's reported edit count equals the
            brute-force minimum over mismatches and indels within the ceilings wherever the
            search guarantees recall, is never below it anywhere, and the reported match is
            real. Run with the ceilings -m 3 -i 2, -m 2 -i 1, -m 0, -i 0 and none.
  counts    Forward and Reverse equal the rows the matching search returns, per query, level
            and direction; a query with no hit has one row with Count 0.
  stable    the branch's whole output, row order included, is the same on 1 thread and on all.
            (Hit order inside a query is not compared with master's, which changes with the
            thread count; it is reported as forward_order_as_master.)

Output in --outdir: run-info.txt, phase2-summary.tsv (one line per compare config),
phase2-results.jsonl (everything), phase2-oracles.tsv, diffs/ (sample rows of any difference).

  phase2-check.py --workdir W --outdir R --variant master=DIR --variant branch=DIR [--smoke]
"""
import argparse
import contextlib
import csv
import hashlib
import io
import json
import os
import platform
import random
import re
import resource
import shutil
import statistics
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BENCH = REPO / 'benchmarking'
sys.path.insert(0, str(REPO / 'pepmatch' / 'tests'))   # the brute-force oracles (no pepmatch import)
MODES = {
  'exact': {'max_mismatches': 0},
  'mm1': {'max_mismatches': 1},
  'mm2': {'max_mismatches': 2},
  'mm3': {'max_mismatches': 3},
  'indel1': {'max_indels': 1},
  'indel2': {'max_indels': 2},
  'best': {'best_match': True},
  'counts_mm1': {'counts_only': True, 'max_mismatches': 1},
  'counts_mm2': {'counts_only': True, 'max_mismatches': 2},
  'counts_indel1': {'counts_only': True, 'max_indels': 1},
}
NORMAL = {'exact', 'mm1', 'mm2', 'mm3', 'indel1', 'indel2'}
BRANCH_ONLY = {'counts_indel1'}
INDEL_SET_MODES = ['exact', 'indel1', 'indel2', 'best', 'counts_indel1']
NEW_COLUMNS = ['Query start', 'Query end', 'Direction']   # right after Index end, in this order
# The reverse step as a whole: engine calls, rows, metadata and the merge into the forward rows.
REVERSE_METHODS = ['_short_target_search', '_merge_short_targets', '_reverse_counts']
PAPER_SETS = {
  'mhc-ligands': ('queries/mhc-ligands-test.fasta', 'human'),
  'neoepitopes': ('queries/neoepitopes-test.fasta', 'human'),
  'milk-peptides': ('queries/milk-peptides-test.fasta', 'human'),
  'coronavirus': ('queries/coronavirus-test.fasta', 'betacoronaviruses'),
}
INDEL_SETS = {'cosmic-indel': 'queries/cosmic-indel-test.fasta', 'cedar-indel': 'queries/cedar-indel-test.fasta'}
AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'
SEED = 20261207
MIN_TARGET_LEN = 5


# ---------------------------------------------------------------- shared helpers

def read_fasta(path, limit=None):
  """[(header, sequence)]"""
  records, header, seq = [], None, []
  with open(path) as f:
    for line in f:
      if line.startswith('>'):
        if header is not None:
          records.append((header, ''.join(seq)))
          if limit and len(records) >= limit:
            return records
        header, seq = line[1:].rstrip('\n'), []
      else:
        seq.append(line.strip().upper())
  if header is not None:
    records.append((header, ''.join(seq)))
  return records


def clean(seq):
  return set(seq) <= set(AMINO_ACIDS)


def cut(proteins, length, rng):
  while True:
    protein = rng.choice(proteins)
    if len(protein) >= length:
      start = rng.randrange(len(protein) - length + 1)
      piece = protein[start:start + length]
      if clean(piece):
        return piece


def substitute(seq, n, rng):
  residues = list(seq)
  for position in rng.sample(range(len(seq)), min(n, len(seq))):
    residues[position] = rng.choice(AMINO_ACIDS.replace(residues[position], ''))
  return ''.join(residues)


def indel(seq, n, insert, rng):
  """n interior insertions or n interior deletions (homogeneous, as the engine searches)."""
  residues = list(seq)
  for _ in range(n):
    if insert:
      residues.insert(rng.randrange(1, len(residues)), rng.choice(AMINO_ACIDS))
    elif len(residues) > 3:
      del residues[rng.randrange(1, len(residues) - 1)]
  return ''.join(residues)


def mismatches(a, b):
  return sum(x != y for x, y in zip(a, b))


def frame_rows_hash(frame, columns):
  """One 64-bit hash per row over `columns`, all read as text (null kept apart from '')."""
  import polars as pl
  return frame.select(pl.concat_str([pl.col(c).cast(pl.Utf8).fill_null('\x00') for c in columns],
                                    separator='\x1f').hash(seed=0).alias('h'))


def multiset_diff(a, b, columns):
  """(rows only in a, rows only in b), as frames over `columns`, counting repeats."""
  import polars as pl
  a = a.select(columns).with_columns(frame_rows_hash(a, columns))
  b = b.select(columns).with_columns(frame_rows_hash(b, columns))
  ca, cb = a.group_by('h').len(), b.group_by('h').len()
  left = ca.join(cb, on='h', how='left', suffix='_b').with_columns(pl.col('len_b').fill_null(0))
  right = cb.join(ca, on='h', how='left', suffix='_a').with_columns(pl.col('len_a').fill_null(0))
  only_a = left.filter(pl.col('len') > pl.col('len_b'))['h']
  only_b = right.filter(pl.col('len') > pl.col('len_a'))['h']
  return (a.filter(pl.col('h').is_in(only_a.implode())).drop('h'),
          b.filter(pl.col('h').is_in(only_b.implode())).drop('h'))


# ---------------------------------------------------------------- compare worker (one build, one config)

def compare_worker(args):
  site = Path(args.site).resolve()
  import pepmatch
  import pepmatch.matcher as matcher_module
  import pepmatch.preprocessor as preprocessor
  from pepmatch import Matcher, _rs
  if site not in Path(pepmatch.__file__).resolve().parents:
    sys.exit(f'FATAL: pepmatch imported from {pepmatch.__file__}, not from {site}')

  spent = {'build': 0.0, 'builds': 0, 'reverse': 0.0}

  def wrap(module, name, bucket, count=False):
    real = getattr(module, name)

    def timed(*a, **kw):
      start = time.perf_counter()
      try:
        return real(*a, **kw)
      finally:
        spent[bucket] += time.perf_counter() - start
        if count:
          spent['builds'] += 1
    setattr(module, name, timed)

  for module in (preprocessor, matcher_module):
    if hasattr(module, 'rs_preprocess'):
      wrap(module, 'rs_preprocess', 'build', count=True)
  for name in REVERSE_METHODS:
    if hasattr(Matcher, name):
      wrap(Matcher, name, 'reverse')

  def search():
    matcher = Matcher(query=args.query, proteome_file=args.proteome, preprocessed_files_path=args.index_dir,
                      output_format='dataframe', **MODES[args.mode])
    if args.no_reverse:   # the branch's forward search alone (fwd-only-ab.py): no reverse engine call, no merge
      matcher.reverses = False
      matcher._run_reverse_search = lambda *a, **k: None
    spent['reverse'] = 0.0
    with contextlib.redirect_stdout(io.StringIO()):
      start = time.perf_counter()
      frame = matcher.match()
      return time.perf_counter() - start, spent['reverse'], frame

  out = {'engine_sha256': hashlib.sha256(Path(_rs.__file__).read_bytes()).hexdigest()}
  if args.phase == 'cold':
    seconds, _, _ = search()
    indexes = sorted(Path(args.index_dir).glob('*.pepidx'))
    out.update(cold_s=seconds, build_s=spent['build'], builds=spent['builds'],
               ks=sorted(int(re.search(r'_(\d+)mers', p.name)[1]) for p in indexes),
               index_bytes=sum(p.stat().st_size for p in indexes))
  else:
    search()   # untimed: pages the indexes in
    spent['builds'] = 0
    times, reverse = [], []
    frame = None
    while len(times) < args.repeats or (sum(times) < args.min_timed_s and len(times) < args.max_repeats):
      frame = None   # do not hold two result frames at once
      seconds, reverse_s, frame = search()
      times.append(seconds)
      reverse.append(reverse_s)
    if spent['builds']:
      sys.exit('FATAL: a warm run built an index; the cold run did not leave them all behind')
    frame.write_parquet(args.dump)
    out.update(warm_s=statistics.median(times), warm_min_s=min(times), warm_max_s=max(times), warm_runs=len(times),
               reverse_s=statistics.median(reverse), rows=frame.height,
               peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
  print('RESULT ' + json.dumps(out))


# ---------------------------------------------------------------- row comparison (driver)

def input_keys(path):
  """[(Query ID, Query Sequence)] in file order, as both builds read a query file."""
  if str(path).endswith('.txt'):
    lines = [line.strip() for line in open(path) if line.strip()]
    return [(str(i + 1), s.upper()) for i, s in enumerate(lines)]
  return [(h.split()[0] if h.split() else '', s.upper()) for h, s in read_fasta(path)]


def runs(frame, key):
  """The key of each run of consecutive rows with the same key, in order."""
  import polars as pl
  k = frame.select(key)
  if not k.height:
    return []
  changed = pl.any_horizontal([pl.col(c).ne_missing(pl.col(c).shift(1)) for c in key]).fill_null(True)
  return k.filter(changed).rows()


def compare_rows(mode, master_dump, branch_dump, diff_stem, query_file):
  """{'same': bool, ...details}. Writes sample differing rows next to diff_stem."""
  import polars as pl
  m, b = pl.read_parquet(master_dump), pl.read_parquet(branch_dump)
  key = ['Query ID', 'Query Sequence']
  wanted = input_keys(query_file)
  out, failures = {}, []

  def dump(name, frame):
    if frame.height:
      frame.head(200).write_csv(f'{diff_stem}-{name}.tsv', separator='\t')

  def check(name, ok):
    if not ok:
      failures.append(name)

  if mode in NORMAL:
    edit = 'Indels' if mode.startswith('indel') else 'Mismatches'
    # Columns: master's, plus Query start, Query end and Direction right after Index end.
    columns_ok = set(b.columns) == set(m.columns) | set(NEW_COLUMNS) and 'Index end' in b.columns and \
      b.columns[b.columns.index('Index end') + 1:b.columns.index('Index end') + 4] == NEW_COLUMNS
    check('columns', columns_ok)
    hit = pl.col('Matched Sequence').is_not_null()
    check('direction values', b.filter(hit & ~pl.col('Direction').is_in(['forward', 'reverse'])).height == 0
          and b.filter(~hit & pl.any_horizontal(pl.col(c).is_not_null() for c in NEW_COLUMNS)).height == 0)
    # A forward hit covers the whole query (epitopes, which leave these empty, are not in these sets).
    check('forward query positions', b.filter(hit & (pl.col('Direction') == 'forward') & ~(
      pl.col('Query start').eq_missing(1)
      & pl.col('Query end').eq_missing(pl.col('Query Sequence').str.len_chars().cast(pl.Int64)))).height == 0)
    # Query order: one run per query, in input order; each query's forward rows before its reverse rows.
    branch_runs = runs(b, key)
    check('query order', branch_runs == wanted)
    indexed = b.with_row_index('_i')
    placed = indexed.filter(hit).group_by(key).agg(
      pl.col('_i').filter(pl.col('Direction') == 'forward').max().alias('last_forward'),
      pl.col('_i').filter(pl.col('Direction') == 'reverse').min().alias('first_reverse'))
    check('reverse after forward', placed.filter(pl.col('last_forward') > pl.col('first_reverse')).height == 0)
    # Miss rows: exactly one for a query with no hit at all (forward or reverse), none otherwise.
    per = b.group_by(key).agg(hit.sum().alias('hits'), (~hit).sum().alias('misses'))
    bad_miss = per.filter(((pl.col('hits') == 0) & (pl.col('misses') != 1)) | ((pl.col('hits') > 0) & (pl.col('misses') > 0)))
    check('miss rows', bad_miss.height == 0)
    # Forward rows: master's hit rows, over every column the two share.
    shared = [c for c in m.columns if c in b.columns]
    m_hits = m.filter(hit)
    b_hits = b.filter(hit & (pl.col('Direction') == 'forward'))
    only_m, only_b = multiset_diff(m_hits, b_hits, shared)
    dump('only-master', only_m)
    dump('only-branch', only_b)
    check('forward rows', only_m.height == 0 and only_b.height == 0)
    m_none = set(m.filter(~hit).select(key).rows())
    b_none = {k for k in set(b.select(key).unique().rows())} - set(b_hits.select(key).unique().rows())
    check('queries with no forward hit', m_none == b_none)
    # Hit order inside a query, reported only: master's changes with the thread count (seen
    # 2026-12-07: the same exact search on 1 and 4 threads ordered a query's hits differently),
    # so there is no master order to hold the branch to. The branch's own order is checked to
    # be the same on 1 thread and on all (the 'stable' part).
    if not only_m.height and not only_b.height:
      out['forward_order_as_master'] = frame_rows_hash(m_hits, shared)['h'].equals(frame_rows_hash(b_hits, shared)['h'])
    # Reverse rows: the whole entry (5 residues or more), at a span of the query, with the
    # edit count the span and entry give.
    reverse = b.filter(hit & (pl.col('Direction') == 'reverse'))
    bad_reverse = []
    for r in reverse.select(key + ['Matched Sequence', 'Index start', 'Index end', 'Query start', 'Query end', edit]).iter_rows():
      qid, q, entry, start, end, qs, qe, edits = r
      if qs is None or qe is None or not 1 <= qs <= qe <= len(q):
        bad_reverse.append(r)
        continue
      window = q[qs - 1:qe]
      want = mismatches(window, entry) if edit == 'Mismatches' else abs(len(entry) - len(window))
      if (start, end) != (1, len(entry)) or len(entry) < MIN_TARGET_LEN or len(entry) >= len(q) or \
         (edit == 'Mismatches' and len(window) != len(entry)) or edits != want:
        bad_reverse.append(r)
    dump('bad-reverse', pl.DataFrame(bad_reverse, schema=key + ['Matched Sequence', 'Index start', 'Index end',
                                                                'Query start', 'Query end', edit], orient='row')
         if bad_reverse else pl.DataFrame())
    check('reverse rows', not bad_reverse)
    out.update(master_hits=m_hits.height, branch_forward=b_hits.height, reverse_rows=reverse.height,
               only_master=only_m.height, only_branch=only_b.height, bad_reverse=len(bad_reverse),
               bad_miss_rows=bad_miss.height, no_hit_master_only=len(m_none - b_none),
               no_hit_branch_only=len(b_none - m_none), missing_columns=sorted(set(m.columns) - set(b.columns)),
               extra_columns=sorted(set(b.columns) - set(m.columns) - set(NEW_COLUMNS)))
  elif mode == 'best':
    me = m.group_by(key).agg(pl.col('Mismatches').min().alias('m'))
    be = b.group_by(key).agg(pl.col('Mutations').min().alias('b'), pl.col('Mutation Type').first().alias('type'))
    check('one row per query', b.height == be.height)
    check('query order', runs(b, key) == wanted)
    check('same queries', be.join(me, on=key, how='anti').height == 0 and me.join(be, on=key, how='anti').height == 0)
    j = be.join(me, on=key, how='inner').with_columns(
      (pl.col('Query Sequence').str.len_chars() // 2 - 1).alias('guaranteed_up_to'))
    worse = j.filter(pl.col('m').is_not_null() & (pl.col('b').is_null() | (pl.col('b') > pl.col('m'))))
    worse_in = worse.filter(pl.col('m') <= pl.col('guaranteed_up_to'))
    better = j.filter(pl.col('m').is_not_null() & pl.col('b').is_not_null() & (pl.col('b') < pl.col('m')))
    branch_only = j.filter(pl.col('m').is_null() & pl.col('b').is_not_null())
    dump('worse', worse)
    dump('better', better)
    check('no worse inside the guarantee', worse_in.height == 0)
    out.update(queries=be.height, master_queries=me.height, worse=worse_in.height,
               worse_past_guarantee=worse.height - worse_in.height, better=better.height,
               branch_only_matched=branch_only.height,
               better_by_type=dict(better.group_by('type').len().rows()) if better.height else {})
  else:   # counts with mismatches
    level = 'Mismatches'
    mc = m.filter(pl.col('Count') > 0).select(key + [level, pl.col('Count').cast(pl.Int64).alias('n')])
    bc = b.filter(pl.col('Forward') > 0).select(key + [level, pl.col('Forward').cast(pl.Int64).alias('n')])
    only_m, only_b = multiset_diff(mc, bc, key + [level, 'n'])
    dump('only-master', only_m)
    dump('only-branch', only_b)
    check('forward counts', only_m.height == 0 and only_b.height == 0)
    check('count = forward + reverse', b.filter(pl.col('Count') != pl.col('Forward') + pl.col('Reverse')).height == 0)
    out.update(master_levels=mc.height, branch_levels=bc.height, only_master=only_m.height,
               only_branch=only_b.height, reverse_total=int(b['Reverse'].sum()))
  out['failed'] = failures
  out['same'] = not failures
  return out


# ---------------------------------------------------------------- query sets

def synthetic_sets(proteins, sizes, fixed, folder):
  """{name: .txt file}: mixed lengths 8-25 at each size, and at `fixed` queries the short,
  outlier, long and single-length sets of the per-length-k run. Half carry 1-2 substitutions."""
  folder.mkdir(parents=True, exist_ok=True)
  sets = {}

  def write(name, lengths):
    rng = random.Random(f'{SEED}-{name}')
    peptides = [substitute(p, rng.choice((1, 2)), rng) if rng.random() < 0.5 else p
                for p in (cut(proteins, n, rng) for n in lengths)]
    sets[name] = folder / f'{name}.txt'
    sets[name].write_text('\n'.join(peptides) + '\n')

  layout = random.Random(SEED)
  for n in sizes:
    write(f'mixed-{n}', [layout.randint(8, 25) for _ in range(n)])
  if fixed:
    write(f'short-{fixed}', [layout.randint(5, 12) for _ in range(fixed)])
    few = max(1, fixed // 1000)
    outlier = [15] * (fixed - few) + [8] * few
    layout.shuffle(outlier)
    write(f'outlier-{fixed}', outlier)
    write(f'long-{fixed}', [layout.randint(30, 50) for _ in range(fixed)])
    write(f'only9-{fixed}', [9] * fixed)
    write(f'only15-{fixed}', [15] * fixed)
  return sets


def count_queries(path):
  with open(path) as f:
    if str(path).endswith('.txt'):
      return sum(1 for line in f if line.strip())
    return sum(1 for line in f if line.startswith('>'))


# ---------------------------------------------------------------- oracles (branch only, one process)

def _windows(short, long_, kind, edits):
  """(0-based start, window) for every window of long_ that short aligns to in full."""
  if kind == 'mm':
    n = len(short)
    return {(s, long_[s:s + n]) for s in range(len(long_) - n + 1) if mismatches(short, long_[s:s + n]) <= edits}
  from indel2_brute_force import brute_force_search
  return brute_force_search(short, long_, edits)


_ORACLE = {}


def _reverse_expected(job):
  """Expected rows for one query: {row: guaranteed}, row = (query, protein ID, matched,
  index start, index end, query start, query end), as test_short_targets_property defines it."""
  q = job
  entries, kind, edits = _ORACLE['entries'], _ORACLE['kind'], _ORACLE['edits']
  floor = 2 * (edits + 1)
  rows = {}
  for name, t in entries:
    pid = f'{name}.1'
    if len(t) >= len(q) - (edits if kind == 'indel' else 0):
      for s, w in _windows(q, t, kind, edits):
        rows[(q, pid, w, s + 1, s + len(w), 1, len(q))] = len(q) >= floor
    if MIN_TARGET_LEN <= len(t) < len(q):
      for s, w in _windows(t, q, kind, edits):
        row = (q, pid, t, 1, len(t), s + 1, s + len(w))
        rows[row] = rows.get(row, False) or len(t) >= floor
  return rows


def _init_oracle(state):
  _ORACLE.update(state)


def oracle_reverse(proteins, workdir, n_queries, n_entries, threads):
  """Per mode: rows checked, invalid rows, guaranteed rows missed, wrong edit counts."""
  from pepmatch import Matcher
  results = []
  for mode, (kind, edits) in {'exact': ('mm', 0), 'mm1': ('mm', 1), 'mm2': ('mm', 2),
                              'indel1': ('indel', 1), 'indel2': ('indel', 2)}.items():
    rng = random.Random(f'{SEED}-reverse-{mode}')
    queries = list(dict.fromkeys(cut(proteins, rng.randint(12, 25), rng) for _ in range(n_queries)))
    entries = []
    for i in range(n_entries):
      roll = rng.random()
      if roll < 0.05:     # 2-4 residues: below the floor of 5, must never be reported in reverse
        q = rng.choice(queries)
        n = rng.randint(2, MIN_TARGET_LEN - 1)
        start = rng.randrange(len(q) - n + 1)
        t = q[start:start + n]
      elif roll < 0.3:    # an entry inside a query (reverse), with up to `edits` edits
        q = rng.choice(queries)
        n = rng.randint(MIN_TARGET_LEN, len(q) - 1)
        start = rng.randrange(len(q) - n + 1)
        t = q[start:start + n]
        e = rng.randint(0, edits)
        t = substitute(t, e, rng) if kind == 'mm' else indel(t, e, rng.random() < 0.5, rng)
      elif roll < 0.4:    # a query inside an entry (forward)
        q = rng.choice(queries)
        e = rng.randint(0, edits)
        q = substitute(q, e, rng) if kind == 'mm' else indel(q, e, rng.random() < 0.5, rng)
        t = cut(proteins, rng.randint(0, 6), rng) if rng.random() < 0.5 else ''
        t = t + q + cut(proteins, rng.randint(1, 6), rng)
      else:
        t = cut(proteins, rng.randint(MIN_TARGET_LEN, 30), rng)
      entries.append((f'E{i:06d}', t))
    fasta = workdir / f'oracle-reverse-{mode}.fasta'
    fasta.write_text(''.join(f'>{name}\n{t}\n' for name, t in entries))
    index_dir = workdir / f'oracle-reverse-{mode}-idx'
    index_dir.mkdir(exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
      df = Matcher(query=queries, proteome_file=str(fasta), preprocessed_files_path=str(index_dir),
                   output_format='dataframe',
                   **({'max_mismatches': edits} if kind == 'mm' else {'max_indels': edits})).match()
    edit_col = 'Mismatches' if kind == 'mm' else 'Indels'
    found, bad_span, bad_edits = [], 0, 0
    for row in df.filter(df['Matched Sequence'].is_not_null()).iter_rows(named=True):
      q, m = row['Query Sequence'], row['Matched Sequence']
      qs, qe = row['Query start'], row['Query end']
      if qs is None or qe is None or not 1 <= qs <= qe <= len(q) or \
         row['Direction'] not in ('forward', 'reverse') or (row['Direction'] == 'forward' and (qs, qe) != (1, len(q))):
        bad_span += 1
        continue
      window = q[qs - 1:qe]
      want = mismatches(window, m) if kind == 'mm' else abs(len(m) - len(window))
      bad_edits += row[edit_col] != want
      found.append((q, row['Protein ID'], m, row['Index start'], row['Index end'], qs, qe))
    with Pool(threads, initializer=_init_oracle, initargs=({'entries': entries, 'kind': kind, 'edits': edits},)) as pool:
      expected = {}
      for part in pool.imap_unordered(_reverse_expected, queries, chunksize=4):
        for row, guaranteed in part.items():
          expected[row] = expected.get(row, False) or guaranteed
    found_set = set(found)
    invalid = found_set - set(expected)
    missed = {r for r, g in expected.items() if g} - found_set
    results.append({'check': 'reverse', 'mode': mode, 'queries': len(queries), 'entries': len(entries),
                    'rows': len(found), 'reverse_rows': df.filter(df['Direction'] == 'reverse').height, 'expected_rows': len(expected),
                    'guaranteed_rows': sum(expected.values()), 'invalid': len(invalid), 'missed': len(missed),
                    'duplicates': len(found) - len(found_set), 'bad_span': bad_span, 'bad_edits': bad_edits,
                    'ok': not invalid and not missed and len(found) == len(found_set) and not bad_span and not bad_edits,
                    'examples': [list(r) for r in sorted(invalid)[:3]] + [list(r) for r in sorted(missed)[:3]]})
    print(f"  oracle reverse {mode}: {results[-1]['rows']} rows, invalid {len(invalid)}, missed {len(missed)}", flush=True)
  return results


def _best_truth(q):
  """(min mismatches over every window, min indels (1-2) or None) for one query."""
  import numpy as np
  arr, proteins = _ORACLE['arr'], _ORACLE['proteins']
  n = len(q)
  qa = np.frombuffer(q.encode(), dtype=np.uint8)
  if len(arr) < n:
    best_mm = None
  else:
    counts = np.zeros(len(arr) - n + 1, dtype=np.int32)
    for j in range(n):
      counts += arr[j:len(arr) - n + 1 + j] != qa[j]
    counts[_ORACLE['crosses'][n]] = n + 1   # windows over a protein boundary
    best_mm = int(counts.min()) if counts.min() <= n else None
  from indel2_brute_force import brute_force_search
  best_indel = None
  for p in proteins:
    for _, w in brute_force_search(q, p, 2):
      d = abs(len(w) - n)
      if d and (best_indel is None or d < best_indel):
        best_indel = d
    if best_indel == 1:
      break
  return q, best_mm, best_indel


def oracle_best(records, workdir, n_proteins, n_queries, threads):
  import numpy as np
  from pepmatch import Matcher
  from indel2_brute_force import brute_force_search
  rng = random.Random(f'{SEED}-best')
  pool_records = [r for r in records if 50 <= len(r[1]) <= 1000 and clean(r[1])]
  chosen = rng.sample(pool_records, n_proteins)
  proteins = [s for _, s in chosen]
  fasta = workdir / 'oracle-best.fasta'
  fasta.write_text(''.join(f'>{h}\n{s}\n' for h, s in chosen))
  queries = []
  for i in range(n_queries):
    q = cut(proteins, rng.randint(8, 20), rng)
    kind = i % 4
    if kind == 1:
      q = substitute(q, rng.randint(1, 3), rng)
    elif kind == 2:
      q = indel(q, rng.randint(1, 2), rng.random() < 0.5, rng)
    elif kind == 3:
      q = ''.join(rng.choice(AMINO_ACIDS) for _ in range(rng.randint(8, 20)))
    queries.append(q)
  queries = list(dict.fromkeys(queries))
  joined = '\n'.join(proteins)
  arr = np.frombuffer(joined.encode(), dtype=np.uint8)
  newline = np.concatenate([[0], np.cumsum(arr == ord('\n'))])
  crosses = {n: np.nonzero(newline[n:] - newline[:len(arr) - n + 1])[0] for n in {len(q) for q in queries}}
  with Pool(threads, initializer=_init_oracle, initargs=({'arr': arr, 'proteins': proteins, 'crosses': crosses},)) as pool:
    truth = {q: (mm, ind) for q, mm, ind in pool.imap_unordered(_best_truth, queries, chunksize=2)}

  results = []
  # The README's ceiling cases: both given, -m 0 (indels only), -i 0 (mismatches only), and none.
  for label, ceilings in (('m3-i2', {'max_mismatches': 3, 'max_indels': 2}), ('m2-i1', {'max_mismatches': 2, 'max_indels': 1}),
                          ('m0', {'max_mismatches': 0}), ('i0', {'max_indels': 0}), ('none', {})):
    index_dir = workdir / 'oracle-best-idx'
    index_dir.mkdir(exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
      df = Matcher(query=queries, proteome_file=str(fasta), preprocessed_files_path=str(index_dir),
                   output_format='dataframe', best_match=True, **ceilings).match()
    cap_mm, cap_indel = ceilings.get('max_mismatches'), ceilings.get('max_indels', 2)
    tally = {'equal': 0, 'wrong_in_guarantee': 0, 'below_truth': 0, 'above_truth_past_guarantee': 0,
             'no_match_past_guarantee': 0, 'fake_match': 0, 'rows_not_one_per_query': 0,
             'over_ceiling': 0, 'wrong_type': 0}
    examples = []
    per_query = {}
    for row in df.iter_rows(named=True):
      per_query.setdefault(row['Query Sequence'], []).append(row)
    for q in queries:
      rows = per_query.get(q, [])
      if len(rows) != 1:
        tally['rows_not_one_per_query'] += 1
        continue
      row = rows[0]
      mm, ind = truth[q]
      if cap_mm is not None and mm is not None and mm > cap_mm:
        mm = None
      if ind is not None and ind > cap_indel:
        ind = None
      want = min([x for x in (mm, ind) if x is not None], default=None)
      got = row['Mutations'] if row['Mutation Type'] != 'no match' else None
      if got is not None:   # the reported match must be real, with that many edits, its type and within its ceiling
        m = row['Matched Sequence']
        kind = row['Mutation Type']
        right_type = (kind == 'exact' and got == 0 and m == q) or (kind == 'mismatch' and got > 0 and len(m) == len(q)) or \
          (kind == 'deletion' and len(m) < len(q)) or (kind == 'insertion' and len(m) > len(q))
        cap = cap_mm if kind in ('exact', 'mismatch') else cap_indel
        if not right_type:
          tally['wrong_type'] += 1
          examples.append([label, 'type', q, m, got, kind])
        if want is None or (cap is not None and got > cap):
          tally['over_ceiling'] += 1
          examples.append([label, 'ceiling', q, m, got, kind, want])
          continue
        real = m in joined and (
          (row['Mutation Type'] in ('exact', 'mismatch') and len(m) == len(q) and mismatches(q, m) == got) or
          (row['Mutation Type'] in ('insertion', 'deletion') and abs(len(m) - len(q)) == got
           and any(w == m for _, w in brute_force_search(q, m, 2))))
        if not real:
          tally['fake_match'] += 1
          examples.append([label, q, m, got, row['Mutation Type']])
          continue
      guaranteed = want is not None and (want == ind or want <= len(q) // 2 - 1)
      if got == want:
        tally['equal'] += 1
      elif want is not None and got is not None and got < want:
        tally['below_truth'] += 1
        examples.append([label, q, got, want])
      elif guaranteed:
        tally['wrong_in_guarantee'] += 1
        examples.append([label, q, got, want])
      elif got is None:
        tally['no_match_past_guarantee'] += 1
      else:
        tally['above_truth_past_guarantee'] += 1
    ok = all(tally[k] == 0 for k in ('wrong_in_guarantee', 'below_truth', 'fake_match', 'rows_not_one_per_query',
                                     'over_ceiling', 'wrong_type'))
    results.append({'check': 'best', 'mode': label, 'queries': len(queries), 'proteins': len(proteins),
                    **tally, 'ok': ok, 'examples': examples[:6]})
    print(f'  oracle best {label}: {tally}', flush=True)
  return results


def oracle_counts(query_sets, workdir):
  import polars as pl
  from pepmatch import Matcher
  results = []
  key = ['Query ID', 'Query Sequence']
  index_dir = workdir / 'oracle-counts-idx'
  index_dir.mkdir(exist_ok=True)
  for name, (query, proteome) in query_sets.items():
    for mode in ('exact', 'mm1', 'mm2', 'indel1', 'indel2'):
      budget = MODES[mode]
      with contextlib.redirect_stdout(io.StringIO()):
        rows = Matcher(query=str(query), proteome_file=str(proteome), preprocessed_files_path=str(index_dir),
                       output_format='dataframe', **budget).match()
        counts = Matcher(query=str(query), proteome_file=str(proteome), preprocessed_files_path=str(index_dir),
                         output_format='dataframe', counts_only=True, **budget).match()
      level = 'Indels' if 'indel' in mode else 'Mismatches'
      hits = rows.filter(pl.col('Matched Sequence').is_not_null())
      want = (hits.group_by(key + [level]).agg((pl.col('Direction') == 'forward').sum().cast(pl.Int64).alias('Forward'),
                                               (pl.col('Direction') == 'reverse').sum().cast(pl.Int64).alias('Reverse')))
      got = counts.filter(pl.col('Count') > 0).select(
        key + [pl.col(level).cast(want[level].dtype), pl.col('Forward').cast(pl.Int64), pl.col('Reverse').cast(pl.Int64)])
      only_rows, only_counts = multiset_diff(want, got, key + [level, 'Forward', 'Reverse'])
      sums = counts.filter(pl.col('Count') != pl.col('Forward') + pl.col('Reverse')).height
      zero = counts.filter(pl.col('Count') == 0)
      no_hit = set(rows.select(key).unique().rows()) - set(hits.select(key).unique().rows())
      zero_ok = set(zero.select(key).rows()) == no_hit and zero.height == len(no_hit)
      ok = not only_rows.height and not only_counts.height and not sums and zero_ok
      results.append({'check': 'counts', 'mode': mode, 'set': name, 'levels': got.height,
                      'only_in_rows': only_rows.height, 'only_in_counts': only_counts.height,
                      'count_not_forward_plus_reverse': sums, 'zero_rows_match_no_hit': zero_ok, 'ok': ok})
      print(f"  oracle counts {name} {mode}: {'ok' if ok else 'DIFFERENT'}", flush=True)
  return results


def _human_reverse_expected(q):
  """(query, entry, query start, query end) for every human entry found inside q."""
  edits, rows = _ORACLE['edits'], []
  for t in _ORACLE['entries']:
    n = len(t)
    if n < len(q):
      rows += [(q, t, s + 1, s + n) for s in range(len(q) - n + 1) if mismatches(t, q[s:s + n]) <= edits]
  return rows


def oracle_reverse_human(records, query_sets, workdir, threads):
  """The reverse search on the real proteome: every human entry of 5 to 49 standard residues
  found inside a query, exactly and with 1 mismatch (both covered by the seed guarantee from
  5 residues), against what the engine reports in reverse. Entries holding other letters are
  left out of the definition, and reverse rows on them are counted, not judged."""
  from collections import Counter
  import polars as pl
  from pepmatch import Matcher
  entries = [s for _, s in records if MIN_TARGET_LEN <= len(s) < 50 and clean(s)]
  index_dir = workdir / 'oracle-human-idx'
  index_dir.mkdir(exist_ok=True)
  results = []
  for name, (query, proteome) in query_sets.items():
    sequences = [s for _, s in input_keys(query)]
    for mode, edits in (('exact', 0), ('mm1', 1)):
      with contextlib.redirect_stdout(io.StringIO()):
        df = Matcher(query=str(query), proteome_file=str(proteome), preprocessed_files_path=str(index_dir),
                     output_format='dataframe', max_mismatches=edits).match()
      reverse = df.filter(pl.col('Direction') == 'reverse')
      found = Counter()
      other_letters = 0
      for q, m, qs, qe in reverse.select('Query Sequence', 'Matched Sequence', 'Query start', 'Query end').iter_rows():
        if not clean(m):
          other_letters += 1
          continue
        found[(q, m, qs, qe)] += 1
      with Pool(threads, initializer=_init_oracle, initargs=({'entries': entries, 'edits': edits},)) as pool:
        per_seq = dict(zip(sorted(set(sequences)), pool.map(_human_reverse_expected, sorted(set(sequences)), chunksize=16)))
      expected = Counter()
      for q in sequences:
        expected.update(per_seq[q])
      invalid, missed = found - expected, expected - found
      results.append({'check': 'reverse-human', 'mode': mode, 'set': name, 'entries': len(entries),
                      'reverse_rows': reverse.height, 'expected_rows': sum(expected.values()),
                      'invalid': sum(invalid.values()), 'missed': sum(missed.values()),
                      'rows_on_entries_with_other_letters': other_letters,
                      'ok': not invalid and not missed,
                      'examples': [list(r) for r in list(invalid)[:3] + list(missed)[:3]]})
      print(f"  oracle reverse-human {name} {mode}: {reverse.height} reverse rows, invalid {sum(invalid.values())}, "
            f"missed {sum(missed.values())}", flush=True)
  return results


def oracle_worker(args):
  site = Path(args.site).resolve()
  import pepmatch
  if site not in Path(pepmatch.__file__).resolve().parents:
    sys.exit(f'FATAL: pepmatch imported from {pepmatch.__file__}, not from {site}')
  workdir = Path(args.workdir) / 'oracles'
  workdir.mkdir(parents=True, exist_ok=True)
  records = read_fasta(args.proteome)
  proteins = [s for _, s in records]
  plan = json.loads(args.oracle_plan)
  sets = {name: (Path(q), Path(p)) for name, (q, p) in plan['sets'].items()}
  part = plan['part']
  if part == 'reverse':
    results = oracle_reverse(proteins, workdir, plan['rev_queries'], plan['rev_entries'], plan['threads'])
  elif part == 'reverse-human':
    results = oracle_reverse_human(records, sets, workdir, plan['threads'])
  elif part == 'best':
    results = oracle_best(records, workdir, plan['best_proteins'], plan['best_queries'], plan['threads'])
  else:
    results = oracle_counts(sets, workdir)
  print('RESULT ' + json.dumps(results))


# ---------------------------------------------------------------- driver

def run_worker(args, site, extra, threads, timeout_min):
  env = dict(os.environ, PYTHONPATH=str(site), RAYON_NUM_THREADS=str(threads), POLARS_MAX_THREADS=str(threads))
  command = [sys.executable, str(Path(__file__).resolve()), '--site', str(site), *extra]
  try:
    done = subprocess.run(command, env=env, capture_output=True, text=True, timeout=timeout_min * 60, cwd=str(args.workdir))
  except subprocess.TimeoutExpired:
    return {'capped': True}
  for line in done.stdout.splitlines():
    if line.startswith('RESULT '):
      return json.loads(line[7:])
  return {'error': ((done.stderr or done.stdout).strip().splitlines() or ['no output'])[-1]}


def fmt(value, digits=3):
  return '' if value is None else f'{value:.{digits}f}'


SUMMARY = ['set', 'queries', 'mode', 'threads', 'master_warm_s', 'branch_warm_s', 'speedup', 'branch_reverse_s',
           'master_cold_s', 'branch_cold_s', 'master_ks', 'branch_ks', 'master_rows', 'branch_rows', 'same', 'detail']


def summary_line(r, names):
  m, b = (r['variants'].get(n, {}) for n in names)
  c = r.get('compare', {})
  if r['mode'] in BRANCH_ONLY:
    same = 'n/a' if 'warm_s' in b else 'FAIL'
  elif 'same' in c:
    same = 'yes' if c['same'] else 'NO'
  else:
    same = 'FAIL'
  detail = ' '.join(f'{k}={v}' for k, v in c.items() if k != 'same' and v not in (0, [], {}, None)) \
    + ''.join(f" {n}:{'capped' if v.get('capped') else v.get('error', '')}" for n, v in r['variants'].items()
              if v.get('capped') or v.get('error'))
  speedup = m['warm_s'] / b['warm_s'] if m.get('warm_s') and b.get('warm_s') else None
  return [r['set'], r['queries'], r['mode'], r['threads'], fmt(m.get('warm_s')), fmt(b.get('warm_s')), fmt(speedup, 2),
          fmt(b.get('reverse_s')), fmt(m.get('cold_s'), 2), fmt(b.get('cold_s'), 2),
          ','.join(map(str, m.get('ks', []))), ','.join(map(str, b.get('ks', []))),
          m.get('rows', ''), b.get('rows', ''), same, detail.strip()]


def stable_check(args, site, sets, threads):
  """The branch's whole output, row order included, on 1 thread and on `threads`: one row per
  set and mode, ok when the two frames are equal."""
  import polars as pl
  rows = []
  for name, (query, proteome) in sets.items():
    index_dir = args.workdir / 'stable-idx'
    index_dir.mkdir(exist_ok=True)
    for mode in ('exact', 'mm1', 'mm2', 'indel1', 'indel2', 'best', 'counts_mm1', 'counts_indel1'):
      common = ['--worker', 'compare', '--query', str(query), '--proteome', str(proteome), '--mode', mode,
                '--index-dir', str(index_dir), '--repeats', '1', '--min-timed-s', '0', '--max-repeats', '1']
      run_worker(args, site, common + ['--phase', 'cold'], threads, args.cap_min)   # builds what is missing
      frames = {}
      for n in (1, threads):
        dump = args.workdir / f'stable-{n}.parquet'
        result = run_worker(args, site, common + ['--phase', 'warm', '--dump', str(dump)], n, args.cap_min)
        frames[n] = pl.read_parquet(dump) if 'warm_s' in result else None
        dump.unlink(missing_ok=True)
      ok = frames[1] is not None and frames[threads] is not None and frames[1].equals(frames[threads])
      rows.append({'check': 'stable', 'mode': mode, 'set': name, 'threads': f'1 vs {threads}',
                   'rows': frames[1].height if frames[1] is not None else None, 'ok': ok})
      print(f"  stable {name} {mode}: {'same' if ok else 'DIFFERENT'}", flush=True)
  return rows


def driver(args):
  args.workdir, args.outdir = Path(args.workdir).resolve(), Path(args.outdir).resolve()
  for d in (args.workdir, args.outdir, args.outdir / 'diffs'):
    d.mkdir(parents=True, exist_ok=True)
  sites = dict(spec.split('=', 1) for spec in args.variant)
  sites = {n: Path(p).resolve() for n, p in sites.items()}
  names = list(sites)
  parts = set(args.parts.split(','))
  threads_list = [int(t) for t in args.threads.split(',')]
  sizes = [int(s) for s in args.sizes.split(',') if s]

  proteomes = {'human': Path(args.proteome).resolve(), 'betacoronaviruses': BENCH / 'proteomes' / 'betacoronaviruses.fasta'}
  plan = {'rev_queries': 400, 'rev_entries': 4000, 'best_proteins': 200, 'best_queries': 400, 'threads': max(threads_list)}
  if args.smoke:
    records = read_fasta(proteomes['human'], limit=3000)
    small = args.workdir / 'human-smoke.fasta'
    small.write_text(''.join(f'>{h}\n{s}\n' for h, s in records))
    proteomes['human'] = small
    sizes, args.fixed_size, args.repeats, args.min_timed_s = [200], 200, 1, 0
    plan.update(rev_queries=40, rev_entries=400, best_proteins=30, best_queries=60)
  records = read_fasta(proteomes['human'])
  proteins = [s for _, s in records if clean(s)]

  query_sets = {name: (BENCH / q, proteomes[p]) for name, (q, p) in PAPER_SETS.items()}
  indel_sets = {name: BENCH / q for name, q in INDEL_SETS.items()}
  for folder in [BENCH / 'queries'] + [Path(d) for d in args.synth_dir.split(',') if d]:
    for path in sorted(folder.glob('synth-*indel-*.fasta')):
      if re.fullmatch(r'synth-\dindel-\d+k?\.fasta', path.name):   # not the 1m sets
        indel_sets.setdefault(path.stem, path)
  for name, path in synthetic_sets(proteins, sizes, args.fixed_size, args.workdir / 'queries').items():
    query_sets[name] = (path, proteomes['human'])
  modes = args.modes.split(',') if args.modes else list(MODES)
  configs = []

  def add(name, query, proteome, set_modes):
    n = count_queries(query)
    for mode in set_modes:
      skipped = any(name.startswith(s.split(':')[0]) and mode == s.split(':')[1] for s in args.skip.split(',') if ':' in s)
      if mode not in modes or (mode == 'best' and n > args.best_max) or skipped:
        continue
      for threads in threads_list:
        configs.append({'set': name, 'queries': n, 'mode': mode, 'threads': threads, 'query': query, 'proteome': proteome})

  if 'compare' in parts:
    for name, (query, proteome) in query_sets.items():
      add(name, query, proteome, list(MODES))
    for name, query in indel_sets.items():
      add(name, query, proteomes['human'], INDEL_SET_MODES)
    if args.sets:
      wanted = args.sets.split(',')
      configs = [c for c in configs if any(c['set'] == w or c['set'].startswith(w + '-') for w in wanted)]

  import polars
  info = [f'host        : {platform.node()}', f'python      : {sys.version.split()[0]}  polars {polars.__version__}',
          f'cpus        : {os.cpu_count()}',
          f'threads     : {args.threads}', f'labels      : {args.labels}',
          'variants    : ' + '  '.join(f'{n}={sites[n]}' for n in names),
          f'human       : {len(records)} entries ({proteomes["human"]})',
          f'indel sets  : {", ".join(f"{n} ({count_queries(p)})" for n, p in indel_sets.items())}',
          f'repeats     : at least {args.repeats}, until {args.min_timed_s} s timed, at most {args.max_repeats}; cap {args.cap_min} min per process',
          f'parts       : {args.parts}', f'configs     : {len(configs)}', f'started     : {time.strftime("%Y-%m-%dT%H:%M:%S%z")}']
  (args.outdir / 'run-info.txt').write_text('\n'.join(info) + '\n')
  print('\n'.join(info), flush=True)

  # Oracles first (branch only), each part in its own process, so a crash or a cap in one
  # loses only that part, and a long compare cannot starve them.
  oracle_rows = []
  if 'oracles' in parts:
    human_sets = {name: (str(q), str(p)) for name, (q, p) in query_sets.items()
                  if p == proteomes['human'] and (name in PAPER_SETS or name in (f'mixed-{min(sizes)}', 'mixed-10000'))}
    count_sets = {name: (str(q), str(p)) for name, (q, p) in query_sets.items()
                  if name in PAPER_SETS or name in (f'mixed-{min(sizes)}', 'mixed-1000')}
    print('oracles (branch only):', flush=True)
    oracle_rows += stable_check(args, sites[names[-1]], {n: tuple(map(Path, v)) for n, v in count_sets.items()},
                                max(threads_list))
    for part, sets in (('reverse', {}), ('reverse-human', human_sets), ('best', {}), ('counts', count_sets)):
      found = run_worker(args, sites[names[-1]], ['--worker', 'oracle', '--workdir', str(args.workdir), '--proteome',
                                                  str(proteomes['human']), '--oracle-plan',
                                                  json.dumps(dict(plan, part=part, sets=sets))],
                         max(threads_list), args.cap_min * 4)
      oracle_rows += found if isinstance(found, list) else [{'check': part, 'ok': False, 'error': found}]
      with open(args.outdir / 'phase2-oracles.tsv', 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['check', 'mode', 'set', 'ok', 'detail'])
        for r in oracle_rows:
          detail = ' '.join(f'{k}={v}' for k, v in r.items() if k not in ('check', 'mode', 'set', 'ok') and v not in (0, [], None))
          w.writerow([r.get('check'), r.get('mode', ''), r.get('set', ''), 'yes' if r.get('ok') else 'NO', detail])

  results, engines = [], {n: set() for n in names}
  with open(args.outdir / 'phase2-results.jsonl', 'w') as log, open(args.outdir / 'phase2-summary.tsv', 'w', newline='') as table:
    out = csv.writer(table, delimiter='\t')
    out.writerow(SUMMARY)
    for number, config in enumerate(configs):
      record = {k: config[k] for k in ('set', 'queries', 'mode', 'threads')}
      record['variants'] = {}
      tag = f"{config['set']}-{config['mode']}-t{config['threads']}"
      dumps = {}
      order = names if number % 2 == 0 else names[::-1]
      for name in order:
        if config['mode'] in BRANCH_ONLY and name == names[0]:
          continue
        index_dir = args.workdir / 'idx' / name
        shutil.rmtree(index_dir, ignore_errors=True)
        index_dir.mkdir(parents=True)
        common = ['--query', str(config['query']), '--proteome', str(config['proteome']), '--mode', config['mode'],
                  '--index-dir', str(index_dir), '--min-timed-s', str(args.min_timed_s), '--max-repeats', str(args.max_repeats)]
        result = run_worker(args, sites[name], ['--worker', 'compare', '--phase', 'cold', '--repeats', '1'] + common,
                            config['threads'], args.cap_min)
        if 'cold_s' in result:
          # A search that takes minutes is timed once (after the untimed warm-up), so the warm
          # process stays under the cap.
          repeats = args.repeats if result['cold_s'] < 60 else 1
          common += ['--repeats', str(repeats)] + (['--min-timed-s', '0'] if repeats == 1 else [])
          dumps[name] = args.workdir / f'dump-{name}.parquet'
          warm = run_worker(args, sites[name], ['--worker', 'compare', '--phase', 'warm', '--dump', str(dumps[name])] + common,
                            config['threads'], args.cap_min)
          engines[name].add(result.pop('engine_sha256'))
          warm.pop('engine_sha256', None)
          result.update(warm)
        record['variants'][name] = result
        shutil.rmtree(index_dir, ignore_errors=True)
      if config['mode'] not in BRANCH_ONLY and all('warm_s' in record['variants'].get(n, {}) for n in names):
        try:
          record['compare'] = compare_rows(config['mode'], dumps[names[0]], dumps[names[1]], args.outdir / 'diffs' / tag,
                                          config['query'])
        except Exception as error:   # a comparison that cannot run is a failure, not a crash
          record['compare'] = {'error': repr(error)[:300]}
      for path in dumps.values():
        path.unlink(missing_ok=True)
      results.append(record)
      log.write(json.dumps(record) + '\n')
      log.flush()
      line = summary_line(record, names)
      out.writerow(line)
      table.flush()
      print(f"[{number + 1}/{len(configs)}] {tag}: master {line[4] or '-'} branch {line[5] or '-'} "
            f"(reverse {line[7] or '-'}) rows {line[14]}", flush=True)

  compared = [r for r in results if r['mode'] not in BRANCH_ONLY]
  same = sum(1 for r in compared if r.get('compare', {}).get('same'))
  failed = [r for r in results if any(v.get('capped') or v.get('error') for v in r['variants'].values())]
  with open(args.outdir / 'run-info.txt', 'a') as f:
    f.write(f'finished    : {time.strftime("%Y-%m-%dT%H:%M:%S%z")}\n')
    for name in names:
      f.write(f'engine {name}: {sorted(engines[name])}\n')
    f.write(f'rows as master: {same} of {len(compared)} compared configs\n')
    f.write(f'capped or failed runs: {len(failed)}\n')
    if 'oracles' in parts:
      f.write(f'oracles ok  : {sum(1 for r in oracle_rows if r.get("ok"))} of {len(oracle_rows)}\n')
  print(f'\nrows as master in {same} of {len(compared)} configs; capped/failed {len(failed)}; '
        f'oracles ok {sum(1 for r in oracle_rows if r.get("ok"))} of {len(oracle_rows)}')
  branch_only_bad = [r for r in results if r['mode'] in BRANCH_ONLY and 'warm_s' not in r['variants'].get(names[-1], {})]
  return 0 if same == len(compared) and not failed and not branch_only_bad and all(r.get('ok') for r in oracle_rows) else 1


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument('--worker', choices=['compare', 'oracle'])
  parser.add_argument('--site')
  parser.add_argument('--phase', choices=['cold', 'warm'])
  parser.add_argument('--query')
  parser.add_argument('--mode', choices=list(MODES))
  parser.add_argument('--index-dir')
  parser.add_argument('--dump')
  parser.add_argument('--no-reverse', action='store_true', help='worker: skip the reverse (Short Targets) search')
  parser.add_argument('--oracle-plan')
  parser.add_argument('--workdir')
  parser.add_argument('--outdir')
  parser.add_argument('--variant', action='append', default=[], help='NAME=FOLDER: master first, then the branch')
  parser.add_argument('--labels', default='', help='free text for run-info, e.g. the commits')
  parser.add_argument('--parts', default='compare,oracles')
  parser.add_argument('--proteome', default=str(BENCH / 'proteomes' / 'human.fasta'))
  parser.add_argument('--threads', default=str(os.cpu_count()))
  parser.add_argument('--sizes', default='100,1000,10000,100000', help='query counts for the mixed sets')
  parser.add_argument('--fixed-size', type=int, default=10000, help='query count for the other synthetic sets')
  parser.add_argument('--synth-dir', default='', help='more folders holding synth-*indel-*.fasta (comma-separated)')
  parser.add_argument('--sets', default='', help='only these sets, by name or prefix')
  parser.add_argument('--modes', default='')
  parser.add_argument('--skip', default='short:mm3,synth-1indel-100k:best,synth-2indel-100k:best',
                      help='set-name-prefix:mode pairs to leave out. short:mm3 ran out of memory in every build on '
                      '2026-11-16 (5-12-mers at 3 mismatches hit much of the proteome); best match on the 100k '
                      'synthetic indel sets would take hours in master, whose best match searches up to the '
                      "query's length in mismatches")
  parser.add_argument('--repeats', type=int, default=3)
  parser.add_argument('--min-timed-s', type=float, default=1.0)
  parser.add_argument('--max-repeats', type=int, default=15)
  parser.add_argument('--cap-min', type=float, default=30)
  parser.add_argument('--best-max', type=int, default=100000)
  parser.add_argument('--smoke', action='store_true')
  args = parser.parse_args()
  if args.worker == 'compare':
    compare_worker(args)
  elif args.worker == 'oracle':
    oracle_worker(args)
  else:
    if not (args.workdir and args.outdir):
      parser.error('--workdir and --outdir are required')
    if len(args.variant) != 2 or any('=' not in v for v in args.variant):
      parser.error('give --variant master=FOLDER --variant branch=FOLDER')
    sys.exit(driver(args))


if __name__ == '__main__':
  main()
