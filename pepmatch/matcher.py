import heapq
import operator
import os
import re
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
import polars as pl
from pathlib import Path
from Bio import SeqIO
from .preprocessor import SEARCH_KS, elapsed, prepare_indexes, ready_index
from ._rs import (rs_match, rs_discontinuous, rs_discontinuous_fewest, rs_discontinuous_rows,
                  rs_metadata, rs_match_counts, rs_indel_match, rs_short_lengths, rs_short_target_match,
                  rs_short_target_counts, rs_queries_index)

VALID_OUTPUT_FORMATS = ['dataframe', 'polars', 'pandas', 'csv', 'tsv', 'xlsx', 'json']
DATAFRAME_OUTPUT_FORMATS = frozenset({'dataframe', 'polars', 'pandas'})
FASTA_EXTENSIONS = {
  '.fasta', '.fas', '.fa', '.fna', '.ffn', '.faa', '.mpfa', '.frn'
}

# Shortest proteome entry the short-target (reverse) search looks for inside the queries:
# entries of 4 residues or fewer are skipped. This floor of 5 is Roman's call for the automatic
# reverse search (2026-12-05), PENDING DAN'S CONFIRMATION, and users must be told about it in the
# release notes. Entries from 5 up to 2 * (edits + 1) - 1 residues are searched with a recall
# warning, as a short forward query is.
MIN_TARGET_LEN = 5
# A short-target hit sharing fewer residues than this with the query is flagged as a likely
# chance match: on the human proteome every such hit came from a 2-7 residue entry.
SHORT_TARGET_CHANCE_RESIDUES = 5
# The reverse search builds one queries index per k group. Up to this many k-mer occurrences
# over all of a search's groups (about 0.5 GB of sort buffers at 24 bytes each), the groups'
# indexes are built at the same time, one thread each: a build sorts on every core but does the
# rest on one, so four in a row leave most cores idle. Past it they are built one after another,
# so a huge query set never holds several large indexes at once.
CONCURRENT_QUERY_INDEX_MAX_OCCURRENCES = 20_000_000

def _after_index_end(columns, names):
  """`columns` with `names` placed right after Index end."""
  i = columns.index('Index end') + 1
  return columns[:i] + list(names) + columns[i:]


def output_matches(df: pl.DataFrame, output_format: str, output_name: str) -> str:
  """Write the results to disk in `output_format`, appending the extension if absent, and
  return the path written."""
  path = output_name.__str__()
  if not path.lower().endswith(f".{output_format}"):
    path += f".{output_format}"
  if output_format == 'csv':
    df.write_csv(path)
  elif output_format == 'tsv':
    df.write_csv(path, separator='\t')
  elif output_format == 'xlsx':
    df.write_excel(path)
  elif output_format == 'json':
    df.write_json(path)
  return path


def _return_dataframe(df: pl.DataFrame, output_format: str):
  """Return the finished frame as Polars ('dataframe' is an alias for it) or as pandas.

  The pandas conversion needs pyarrow, so pandas-only installs fall back to building
  the frame column by column."""
  if output_format in ('dataframe', 'polars'):
    return df
  try:
    import pandas as pd
  except ImportError as e:
    raise ImportError(
      "output_format='pandas' requires pandas. "
      "Install with: pip install 'pepmatch[pandas]'"
    ) from e
  try:
    return df.to_pandas()
  except ModuleNotFoundError:
    return pd.DataFrame({col: df[col].to_list() for col in df.columns})


def _indel_placements(query, matched):
  """Every valid placement of the edits between `query` and `matched`, each a tuple of
  (1-based query position, residue) per edit; a repeat makes placements equivalent.
  Query-terminal deletions and boundary insertions are barred, and an inserted
  residue's position counts the query residues preceding it.

  Removing n positions from the longer string splits it into n + 1 stretches, and
  stretch t must equal the shorter string shifted by t residues. Placements are read
  off precomputed agreement runs for each shift, left to right so they come out in
  lexicographic order (_indel_edits reads placements[0]), instead of rebuilding the
  string for every combination of positions. With one edit that reduces to two numbers:
  position c is valid when the strings agree before it (common prefix) and after it
  (common suffix), so the valid positions are one run, read off those two lengths."""
  L, M = len(query), len(matched)
  n = abs(M - L)
  if n == 0:
    return []
  longer, shorter = (query, matched) if M < L else (matched, query)
  N = len(longer)
  if n == 1:
    prefix = 0
    while prefix < N - 1 and longer[prefix] == shorter[prefix]:
      prefix += 1
    suffix = 0
    while suffix < N - 1 and longer[N - 1 - suffix] == shorter[N - 2 - suffix]:
      suffix += 1
    combos = [(c,) for c in range(max(1, N - 1 - suffix), min(prefix, N - 2) + 1)]
  else:
    # runs[s][x]: consecutive positions from x where longer[y + s] == shorter[y].
    runs = []
    for s in range(n + 1):
      run = [0] * (N + 1)
      for x in range(len(shorter) - 1, -1, -1):
        if x + s < N and longer[x + s] == shorter[x]:
          run[x] = run[x + 1] + 1
      runs.append(run)

    combos = []

    def place(t, start, combo):
      if t == n:
        if runs[n][start - n] >= N - start:
          combos.append(combo)
        return
      for c in range(max(start, 1), N - 1):   # never an end residue: the terminal rule
        if c - start > runs[t][start - t]:
          break
        place(t + 1, c + 1, combo + (c,))

    place(0, 0, ())
  if M < L:
    return [tuple((i + 1, query[i]) for i in combo) for combo in combos]
  return [tuple((k - u + 1, matched[k]) for u, k in enumerate(combo)) for combo in combos]


def _indel_edits(query, matched):
  """Entries for the Indel Positions column as (kind, residues, low, high).

  One edit gives one position range. Two edits at the same site collapse to a chunk,
  ranged only across starts that remove identical residues (in a periodic repeat the
  missing pair changes along the range); independent edits each get their own range."""
  placements = _indel_placements(query, matched)
  if not placements:
    return []
  kind = 'd' if len(matched) < len(query) else 'i'

  if len(placements[0]) == 1:
    positions = sorted(p for ((p, _),) in placements)
    residue = placements[0][0][1]
    return [(kind, residue, positions[0], positions[-1])]

  chunks = sorted({
    (p1, r1 + r2) for (p1, r1), (p2, r2) in placements
    if (p2 == p1 + 1 if kind == 'd' else p2 == p1)
  })
  if chunks:
    entries = []
    for start, residues in chunks:
      if entries and entries[-1][1] == residues and entries[-1][3] + 1 == start:
        k, r, low, _ = entries[-1]
        entries[-1] = (k, r, low, start)
      else:
        entries.append((kind, residues, start, start))
    return entries

  entries = []
  for slot in (0, 1):
    positions = sorted({pl[slot][0] for pl in placements})
    entries.append((kind, placements[0][slot][1], positions[0], positions[-1]))
  return entries


def format_indel_positions(query, matched, offset=0):
  """Render the Indel Positions column, e.g. 'd: A[6]', 'd: AA[2,4]', 'd: C[3], d: E[5]',
  or '[]' for an exact match. A 1-based range collapses when the placement is unambiguous.
  `offset` shifts every position, for when `query` is a window starting `offset` residues
  into the full query."""
  edits = _indel_edits(query, matched)
  if not edits:
    return '[]'
  return ', '.join(
    f'{kind}: {residues}[{low + offset}]' if low == high
    else f'{kind}: {residues}[{low + offset},{high + offset}]'
    for kind, residues, low, high in edits
  )


def _count(n, singular, plural=None):
  """'1 peptide', '2 peptides', '0 mismatches'."""
  return f'{n:,} {singular if n == 1 else plural or singular + "s"}'


def k_for(length, edits):
  """The k a peptide of `length` is searched at with `edits` mismatches or indels: the
  largest that still splits it into edits + 1 disjoint k-mers, so at least one of them is
  untouched in any match (pigeonhole) and recall is complete. Floored at 2, the smallest
  index, where a peptide shorter than 2 * (edits + 1) loses that guarantee, and capped at
  5, the largest (see SEARCH_KS): a smaller k only adds seeds, so the guarantee holds."""
  return min(SEARCH_KS[-1], max(SEARCH_KS[0], length // (edits + 1)))


# The most mismatch levels one best-match round adds. A round must find every match up to
# its budget, so a wide one checks and collects far more than the best match needs; a narrow
# one costs another round for a peptide without a close match. Three was fastest on human.
BEST_MATCH_STEP = 3


def best_match_budgets(length, cap=None):
  """The mismatch budgets best match tries for a peptide of `length`, in order. While the
  recall guarantee holds, a round goes as far as its k guarantees, but adds at most
  BEST_MATCH_STEP levels: a 15-mer's three 5-mers guarantee 2 mismatches and are searched
  once at 2, while a 40-mer's eight guarantee 7 and are searched at 2, 5 and 7. Every
  budget is one its k guarantees, so the first round with a hit holds the closest match.
  Past the guarantee, one more mismatch at a time. A ceiling `cap` (-m with best match)
  ends the list there: the budgets below it, then the cap itself, so 0 is exact only."""
  budgets = []
  m = 0
  while length >= 2 * (m + 1):
    m = min(length // k_for(length, m) - 1, m + BEST_MATCH_STEP - 1)
    budgets.append(m)
    m += 1
  budgets += range(m, length + 1)
  if cap is None or cap >= budgets[-1]:
    return budgets
  return [b for b in budgets if b < cap] + [cap]


# Best match searches indels up to 2, the most the indel search supports (check_search_options).
BEST_MATCH_MAX_INDELS = 2


def best_match_rounds(length, mismatch_cap=None, indel_cap=None):
  """The rounds best match searches a peptide of `length` in, in order, each a (mismatch
  budget, indel budget) pair where None means that search does not run. The ceilings are -m
  and -i: None leaves mismatches uncapped and indels at BEST_MATCH_MAX_INDELS, 0 turns that
  kind off. An indel counts the same as a mismatch, so with indels on the first rounds go
  one edit at a time -- exact, then 1 edit and 2 edits in both searches -- and the first
  round with a hit holds the fewest edits of either kind; past 2 edits only mismatches are
  left, and the mismatch ladder (best_match_budgets) carries on. With indels off this is the
  mismatch ladder alone."""
  ladder = best_match_budgets(length, mismatch_cap)
  indels = best_match_indel_ceiling(indel_cap)
  if indels == 0:
    return [(budget, None) for budget in ladder]
  rounds = []
  for edits in range(BEST_MATCH_MAX_INDELS + 1):
    mismatches = edits if edits <= ladder[-1] else None   # the ladder ends at the cap (or the length)
    indel = edits if 1 <= edits <= indels else None
    if (mismatches, indel) != (None, None):
      rounds.append((mismatches, indel))
  return rounds + [(budget, None) for budget in ladder if budget > BEST_MATCH_MAX_INDELS]


def best_match_indel_ceiling(indel_cap):
  """How many indels best match searches up to: -i, or BEST_MATCH_MAX_INDELS when not given."""
  return BEST_MATCH_MAX_INDELS if indel_cap is None else min(indel_cap, BEST_MATCH_MAX_INDELS)


def index_ks(lengths, edits=0, best_match=False, mismatch_cap=None, indel_cap=None):
  """Every k a search of peptides of these `lengths` reads an index for: one per distinct
  k_for at `edits` mismatches or indels, or every k best match can step through up to its
  ceilings (see best_match_rounds)."""
  if best_match:
    return sorted({k_for(length, budget) for length in lengths
                   for search in best_match_rounds(length, mismatch_cap, indel_cap)
                   for budget in search if budget is not None})
  return sorted({k_for(length, edits) for length in lengths})


# The tie-breakers after the edit count, in order, as (expression, descending): gene priority,
# canonical (unhyphenated) Protein ID, SwissProt reviewed, protein existence level and
# non-fragment. A hit with no Protein Name ties with a Fragment, as in the old chain.
TIE_BREAKERS = [
  (pl.col('Gene Priority'), True),
  (~pl.col('Protein ID').str.contains('-', literal=True), True),
  (pl.col('SwissProt Reviewed'), True),
  (pl.col('Protein Existence Level'), False),
  ((~pl.col('Protein Name').str.contains('Fragment', literal=True)).fill_null(False), True),
]


def first_per_query(df, keys, descending):
  """Each Query ID's first row after one stable sort by Query ID then `keys`, missing values
  last (so missing metadata loses a tie but never drops a query). Rows come out by Query ID."""
  df = df.sort([pl.col('Query ID'), *keys], descending=[False, *descending], nulls_last=True, maintain_order=True)
  return df.filter(pl.col('Query ID').ne_missing(pl.col('Query ID').shift(1)))


def pick_best_rows(df, edit_col):
  """One row per Query ID, the best: fewest edits (`edit_col`), then TIE_BREAKERS, then the
  first row in engine order (indel rows: by protein, then position; mismatch rows: by the
  first full-seeding tile they hold, then position). One stable sort and a scan for each
  Query ID's first row, in place of a filter per criterion. Rows come out ordered by Query ID."""
  return first_per_query(df, [pl.col(edit_col), *(e for e, _ in TIE_BREAKERS)], [False, *(d for _, d in TIE_BREAKERS)])


# Best match reports its edits as Mutations / Mutation Type / Mutated Positions: it is the one
# search that can mix kinds of edit, so the count and its kind are separate columns.
BEST_MATCH_COLUMNS = [
  'Query ID', 'Query Sequence', 'Matched Sequence', 'Protein ID', 'Protein Name', 'Species',
  'Taxon ID', 'Gene', 'Mutations', 'Mutation Type', 'Mutated Positions', 'Index start', 'Index end',
  'Protein Existence Level', 'Gene Priority', 'SwissProt Reviewed',
]


def best_match_layout(df):
  """A mismatch or indel results frame in the best-match columns: its edit count becomes
  Mutations and its positions Mutated Positions ('[2, 8]' for mismatches, 'd: A[6]' for
  indels), and Mutation Type says exact, mismatch, insertion, deletion, or no match, where the
  edit cells are empty. A shorter match is a deletion from the query, a longer one an
  insertion, as in the positions text ('d:' / 'i:')."""
  indels = 'Indels' in df.columns
  edits, positions = (pl.col('Indels'), 'Indel Positions') if indels else (pl.col('Mismatches'), 'Mutated Positions')
  df = df.with_columns(pl.col('Matched Sequence').cast(pl.Utf8))   # Null-typed when every row missed
  matched = pl.col('Matched Sequence')
  kind = (pl.when(matched.str.len_bytes() < pl.col('Query Sequence').str.len_bytes()).then(pl.lit('deletion'))
            .otherwise(pl.lit('insertion'))) if indels else pl.lit('mismatch')
  return df.with_columns(
    pl.when(matched.is_not_null()).then(edits).alias('Mutations'),
    pl.when(matched.is_null()).then(pl.lit('no match')).when(edits == 0).then(pl.lit('exact'))
      .otherwise(kind).alias('Mutation Type'),
    pl.when(matched.is_not_null()).then(pl.col(positions)).alias('Mutated Positions'),
  ).select(BEST_MATCH_COLUMNS)


def whole_budget(name, value):
  """`value` as a plain int, or None when the budget was not passed. A float or a string is
  refused here, up front: the engine takes ints, and best match computes with the ceilings."""
  if value is None:
    return None
  try:
    return operator.index(value)
  except TypeError:
    raise TypeError(f'{name} must be a whole number, not {value!r}.') from None


def check_search_options(max_mismatches=None, max_indels=None, best_match=False, counts_only=False):
  """Raise a ValueError for a combination of search options that is not supported. A budget
  of None was not passed, and counts as 0."""
  max_mismatches = whole_budget('max_mismatches', max_mismatches)
  max_indels = whole_budget('max_indels', max_indels)
  if any(budget is not None and budget < 0 for budget in (max_mismatches, max_indels)):
    raise ValueError('max_mismatches and max_indels must be >= 0.')
  max_mismatches, max_indels = max_mismatches or 0, max_indels or 0
  if max_indels > 2:
    raise ValueError('max_indels > 2 is not yet supported. Only max_indels<=2 has been validated.')
  if max_indels > 0 and max_mismatches > 0 and not best_match:   # best match takes both as ceilings
    raise ValueError('max_indels and max_mismatches are mutually exclusive (except with best_match, '
                     'where both are ceilings).')
  if counts_only and best_match:
    raise ValueError('counts_only is not supported with best_match.')


class Matcher:
  """Searches query peptides against a preprocessed proteome index
  and returns matches as a DataFrame (Polars by default, or pandas) or output file."""

  def __init__(
    self,
    query,
    proteome_file,
    max_mismatches=None,
    max_indels=None,
    preprocessed_files_path='.',
    best_match=False,
    output_format='dataframe',
    output_name='',
    sequence_version=True,
    counts_only=False,
    proteome_name='',
  ):

    max_mismatches = whole_budget('max_mismatches', max_mismatches)
    max_indels = whole_budget('max_indels', max_indels)
    check_search_options(max_mismatches, max_indels, best_match, counts_only)
    # A budget that was not passed is None. Best match takes the budgets as ceilings, where
    # a given 0 turns that kind of edit off and None leaves it uncapped; every other search
    # reads them through max_mismatches / max_indels, where not passed means 0.
    self.mismatch_cap, self.indel_cap = max_mismatches, max_indels
    self.max_mismatches, self.max_indels = max_mismatches or 0, max_indels or 0

    if output_format not in VALID_OUTPUT_FORMATS:
      raise ValueError(
        f'Invalid output format. Choose from: {VALID_OUTPUT_FORMATS}'
      )

    self.proteome_file = str(proteome_file)
    # A custom name must match the one given to Preprocessor, which names the index files.
    self.proteome_name = proteome_name or Path(proteome_file).stem
    self.preprocessed_files_path = preprocessed_files_path
    self.best_match = best_match
    self.output_format = output_format
    self.sequence_version = sequence_version
    self.counts_only = counts_only
    # Exact, mismatch and indel searches and counts also look for proteome entries shorter
    # than a query inside it (_run_reverse_search); best match does not yet.
    self.reverses = not best_match
    self._ready_indexes = {}
    self._build_seconds = 0.0
    self._query_frame = None      # _queries(), built on first use
    self._metadata_cache = {}     # _metadata_table(), per match() call: index path -> rows read
    self.output_name = output_name or 'PEPMatch_results'

    self.query = self._parse_query(query)
    self.discontinuous_epitopes = self._find_discontinuous_epitopes()
    if self.max_indels > 0 and self.discontinuous_epitopes and not best_match and not counts_only:
      # best match searches epitopes with -m alone, and counts never count them
      raise ValueError('max_indels and discontinuous epitopes are not supported together.')
    self.query = self._clean_query()
    self.unsearchable = self._set_aside_unsearchable()
    if not self.query and not self.discontinuous_epitopes and not self.unsearchable:
      raise ValueError('Query is empty.')

  def _parse_query(self, query):
    """Normalize the query into (id, sequence) pairs from a list, .txt file, or FASTA."""
    if isinstance(query, list):
      return [(str(i + 1), seq.upper()) for i, seq in enumerate(query)]

    path = Path(query)
    if not path.is_file():
      raise FileNotFoundError(f'Query file not found: {query}')

    if path.suffix.lower() in FASTA_EXTENSIONS:
      return [
        (record.id, str(record.seq).upper())
        for record in SeqIO.parse(str(path), 'fasta')
      ]
    elif path.suffix.lower() == '.txt':
      with open(path) as f:
        lines = [line.strip() for line in f if line.strip()]
      return [(str(i + 1), seq.upper()) for i, seq in enumerate(lines)]

    raise ValueError(
      f'Unsupported query format: {path.suffix}. '
      f'Use a Python list, .txt file, or FASTA file for the query.'
    )

  def _find_discontinuous_epitopes(self):
    """Pick out the queries written as residue/position lists, e.g. 'N1, A3, L5' or
    'N1,A3,L5'. No peptide contains a comma, so either spacing is unambiguous. An epitope
    with a position below 1 is noted for _set_aside_unsearchable."""
    discontinuous_epitopes = {}
    self._negative_epitopes = set()
    for query_id, peptide in self.query:
      if len(peptide) < 2 or peptide[1] not in '-0123456789':   # an epitope starts with a residue and its position
        continue
      try:
        epitope = [(x[0], int(x[1:])) for x in re.split(r'\s*,\s*', peptide.strip())]
      except (ValueError, IndexError):
        continue
      if any(position < 1 for _, position in epitope):   # 0 too: no protein has a residue 0
        self._negative_epitopes.add((query_id, peptide))
        continue
      discontinuous_epitopes[query_id] = epitope
    return discontinuous_epitopes

  def _clean_query(self):
    """Drop the discontinuous epitopes from the linear query set."""
    if not self.discontinuous_epitopes:
      return self.query
    discontinuous_ids = set(self.discontinuous_epitopes.keys())
    return [
      (qid, seq) for qid, seq in self.query
      if qid not in discontinuous_ids
    ]

  def _set_aside_unsearchable(self):
    """Remove the linear queries that cannot be searched -- empty, containing whitespace, '>'
    or a non-ASCII character, or an epitope with a position below 1 -- and warn about them.
    They are reported as misses instead of stopping the run. Each also records how many
    searchable queries came before it, so its miss row can go back in its place."""
    # One pass in Polars clears almost every query: non-empty printable ASCII without '>' (no
    # whitespace, which is below '!' or non-ASCII) passes every check below. Only the rest, and
    # the epitopes with a bad position, are looked at one by one.
    sequences = pl.Series([seq for _, seq in self.query], dtype=pl.Utf8)
    flagged = sequences.str.contains(r'^[!-=?-~]+$').not_().arg_true().to_list()
    if self._negative_epitopes:
      flagged = sorted(set(flagged) | {i for i, q in enumerate(self.query) if q in self._negative_epitopes})
    if not flagged:
      return []
    searchable, unsearchable = [], []
    flagged = set(flagged)
    for i, (qid, seq) in enumerate(self.query):
      if i not in flagged:
        searchable.append((qid, seq))
        continue
      if (qid, seq) in self._negative_epitopes:
        reason = 'lists a position below 1 (positions are 1-based)'
      elif seq.split() != [seq]:   # empty, or whitespace anywhere
        reason = 'is empty or contains whitespace'
      elif '>' in seq:   # a FASTA header in a .txt query file
        reason = "contains '>' (a FASTA header in a .txt file?)"
      elif not seq.isascii():   # no residue letter is; the engine compares bytes
        reason = 'contains a non-ASCII character'
      else:
        searchable.append((qid, seq))
        continue
      unsearchable.append((qid, seq, reason, len(searchable)))
    if unsearchable:
      fate = 'are reported as misses'
      if self.counts_only:   # epitopes are never counted, valid or not
        fate = 'are counted as 0' + (', except epitopes, which are not counted'
                                     if any((q, s) in self._negative_epitopes for q, s, _, _ in unsearchable) else '')
      print(f'Warning: {len(unsearchable)} query(s) cannot be searched and {fate}:')
      for qid, seq, reason, _ in unsearchable[:10]:
        print(f'  {qid} ({seq!r}) {reason}')
      if len(unsearchable) > 10:
        print(f'  ... and {len(unsearchable) - 10} more')
    self.query = searchable
    return unsearchable

  def _miss_rows(self, queries, is_indels=False):
    """A results frame of miss rows for (id, sequence) `queries`, as the engine reports them."""
    empty = self._to_dataframe(tuple([] for _ in range(8)), [], is_indels)
    misses = pl.DataFrame(
      {'Query ID': [q for q, _ in queries], 'Query Sequence': [s for _, s in queries]},
      schema={'Query ID': pl.Utf8, 'Query Sequence': pl.Utf8},
    )
    if not is_indels:
      misses = misses.with_columns(pl.lit('[]').alias('Mutated Positions'))
    return pl.concat([empty, misses], how='diagonal_relaxed').select(empty.columns)

  def _unsearchable_rows(self):
    """The set-aside queries that get a row: all of them, except that counts never count an
    epitope, so one with a bad position gets no row there either."""
    if not self.counts_only:
      return self.unsearchable
    return [u for u in self.unsearchable if (u[0], u[1]) not in self._negative_epitopes]

  def _add_unsearchable_misses(self, df):
    """`df` with a miss row for each query _set_aside_unsearchable removed, each in its place
    in query order."""
    unsearchable = self._unsearchable_rows()
    if not unsearchable:
      return df
    is_indels = self.max_indels > 0 and not self.best_match
    if self.counts_only:   # a count of 0, as for a searched query with no hits
      misses = pl.DataFrame([(q, s, None, 0, 0, 0) for q, s, _, _ in unsearchable],
                            schema=self._count_schema(), orient='row')
    else:
      misses = self._miss_rows([(q, s) for q, s, _, _ in unsearchable], is_indels)
    if self.best_match:
      misses = best_match_layout(misses)
    elif not self.counts_only:
      misses = self._as_forward(misses, is_indels)
    if not df.height:
      return misses

    # The rows of `df` come query by query, at least one each, so a new (ID, sequence) pair
    # starts the next query's run (identical neighbouring queries share one, as in
    # _merge_short_targets). Forward rows sort at 2 * run; a miss goes at 2 * run - 1, just
    # before the run of the first searchable query after it, or after the last run.
    runs = self._query_runs()['_run']
    same = pl.struct('Query ID', 'Query Sequence')
    df = df.with_columns(_order=(same.ne_missing(same.shift(1)).cum_sum().cast(pl.Int64) - 1) * 2)
    if df['_order'].max() != 2 * runs[-1]:   # not one run per query: keep the misses last
      return pl.concat([df.drop('_order'), misses], how='vertical_relaxed')
    before = pl.Series([before for _, _, _, before in unsearchable], dtype=pl.Int64)
    last = len(runs) - 1
    misses = misses.with_columns(_order=pl.when(before <= last)
                                 .then(2 * runs.gather(before.clip(upper_bound=last)) - 1)
                                 .otherwise(2 * runs[-1] + 1))
    return pl.concat([df, misses], how='vertical_relaxed').sort('_order', maintain_order=True).drop('_order')

  def index_ks(self):
    """Every k this search reads an index for (discontinuous epitopes use the 2-mer index)."""
    lengths = self._query_lengths()
    ks = set(index_ks(lengths, max(self.max_mismatches, self.max_indels), self.best_match,
                      self.mismatch_cap, self.indel_cap))
    return sorted(ks | {2} if self.discontinuous_epitopes and not self.counts_only else ks)

  def _first_ks(self):
    """The ks to make ready before the search starts: all of index_ks, except that best match
    asks only for its first round's, and builds a later round's when it gets there (_index),
    since most peptides match before they reach the smaller ks."""
    if not self.best_match:
      return self.index_ks()
    lengths = self._query_lengths()
    ks = {k_for(length, budget) for length in lengths
          for budget in best_match_rounds(length, self.mismatch_cap, self.indel_cap)[0] if budget is not None}
    return sorted(ks | {2} if self.discontinuous_epitopes else ks)

  def match(self):
    """Run the search, returning a DataFrame or writing the results to `output_name`."""
    linear_df = pl.DataFrame()
    discontinuous_df = pl.DataFrame()
    self._build_seconds = 0.0   # this run's builds only, if match() is called again
    self._metadata_cache = {}
    self._no_match = (0, [])    # best match: how many linear queries found nothing, the first IDs
    self._epitope_no_match = (0, [])   # and how many epitopes
    self._announce()
    start = time.perf_counter()

    if self.counts_only:
      return self._finish(self._report(self._add_unsearchable_misses(self._count()), start))

    if self.query:
      linear_df = self.best_match_search() if self.best_match else self._search()
      if self.reverses:
        linear_df = self._merge_short_targets(linear_df, self._short_target_search())
    linear_df = self._add_unsearchable_misses(linear_df)
    if self.best_match and self._no_match[0]:   # right after the rounds, before any epitope line
      self._say_no_match(*self._no_match)

    if self.discontinuous_epitopes and self.best_match:
      discontinuous_df = self._best_match_epitopes()
    elif self.discontinuous_epitopes:
      pepidx_path = self._index(2)
      epitopes = [
        (qid, residues) for qid, residues in self.discontinuous_epitopes.items()
      ]
      print(f"Searching {_count(len(epitopes), 'discontinuous epitope')} against {self.proteome_name} "
            f"(max_mismatches={self.max_mismatches})...")
      results = rs_discontinuous(pepidx_path, epitopes, self.max_mismatches)
      discontinuous_df = self._to_dataframe(results, [pepidx_path])
      if self.reverses:   # epitopes are searched forward only; the columns keep the concat aligned
        discontinuous_df = self._as_forward(discontinuous_df, False)

    if self.best_match and self._epitope_no_match[0]:
      self._say_epitope_no_match(*self._epitope_no_match)

    dfs = [d for d in [linear_df, discontinuous_df] if d.height > 0]
    df = pl.concat(dfs, how="vertical_relaxed") if dfs else linear_df
    return self._finish(self._report(df, start))

  def _announce(self):
    """Say what this search is about to do: the queries and the kind of search, then the
    proteome and its indexes, building any that are missing (prepare_indexes). With no k
    option, this is how a terminal user sees what is going on before the search runs."""
    parts = []
    if self.query:
      lengths = self._queries()['length']
      span = f'{lengths.min()}-{lengths.max()}' if lengths.min() != lengths.max() else f'{lengths.min()}'
      parts.append(f'{_count(len(self.query), "peptide")} ({span} aa)')
    if self.discontinuous_epitopes:   # counts are kept for linear peptides only
      epitopes = _count(len(self.discontinuous_epitopes), 'discontinuous epitope')
      parts.append(epitopes + (' (not counted)' if self.counts_only else ''))
    if self.unsearchable:
      parts.append(f'{len(self.unsearchable):,} set aside')
    if self.best_match:
      mode = self._best_match_mode()
    elif self.counts_only and self.max_indels:
      mode = f'counts up to {_count(self.max_indels, "indel")}'
    elif self.counts_only:
      mode = f'counts up to {_count(self.max_mismatches, "mismatch", "mismatches")}'
    elif self.max_indels:
      mode = f'up to {_count(self.max_indels, "indel")}'
    elif self.max_mismatches:
      mode = f'up to {_count(self.max_mismatches, "mismatch", "mismatches")}'
    else:
      mode = 'exact'
    print(f'Queries:  {", ".join(parts + [mode])}')
    paths = {k: self._pepidx_path(k) for k in self._first_ks()}
    need = 'round 1 needs' if self.best_match else 'need'
    self._ready_indexes.update(prepare_indexes(self.proteome_file, paths, self.proteome_name, need))

  def _report(self, df, start):
    """Say how long the search took and what it found, and pass `df` on. Queries are counted
    by position, as the table lists them: two records with the same ID and sequence are two."""
    start += self._build_seconds   # indexes a best-match round built report their own time
    if self.counts_only and not self.query and not self._unsearchable_rows():
      print(f'Count done in {elapsed(start)}: no linear peptides to count')
    elif self.counts_only:   # epitopes are not counted, so they are not among the queries
      total = len(self.query) + len(self._unsearchable_rows())
      key = [pl.col('Query ID').cast(pl.Utf8), pl.col('Query Sequence').cast(pl.Utf8)]
      counted = df.filter(pl.col('Count') > 0).select(*key, 'Count')
      queries = self._queries().select('Query ID', 'Query Sequence')
      matched = queries.join(counted, on=['Query ID', 'Query Sequence'], how='semi').height
      split = ''
      if self.query:   # the reverse search ran (set-aside queries alone are not searched)
        forward, reverse = (int(df[c].sum() or 0) for c in ('Forward', 'Reverse'))
        split = f' ({forward:,} forward, {reverse:,} reverse)'
      print(f'Count done in {elapsed(start)}: {matched:,} of {total:,} queries matched, '
            f'{_count(int(counted["Count"].sum() or 0), "hit")}{split}')
    else:
      # Every query that found nothing has exactly one row with no Matched Sequence.
      total = len(self.query) + len(self.discontinuous_epitopes) + len(self.unsearchable)
      misses = df['Matched Sequence'].null_count() if df.height else total
      hits = df.height - df['Matched Sequence'].null_count() if df.height else 0
      split = ''
      if self.reverses and self.query and 'Direction' in df.columns:   # the reverse search ran: every hit is one or the other
        reverse = int(df['Direction'].cast(pl.Utf8).eq('reverse').sum())
        split = f' ({hits - reverse:,} forward, {reverse:,} reverse)'
      print(f'Search done in {elapsed(start)}: {total - misses:,} of {total:,} queries matched, '
            f'{_count(hits, "hit")}{split}')
    return df

  def _finish(self, df):
    """Return the results as a DataFrame or write them to `output_name`."""
    if self.output_format in DATAFRAME_OUTPUT_FORMATS:
      return _return_dataframe(df, self.output_format)
    print(f'Saved to {output_matches(df, self.output_format, self.output_name)}')

  def _best_match_mode(self):
    """The kind of search, for the Queries line, when it is best match with its ceilings.
    Epitopes take mismatches only, so a run of nothing else never mentions indels."""
    mismatches, indels = self.mismatch_cap, best_match_indel_ceiling(self.indel_cap)
    if not indels or not self.query:
      if mismatches == 0:
        return 'best match (exact only)'
      return 'best match (fewest mismatches' + (f', up to {mismatches:,})' if mismatches is not None else ')')
    kinds = []
    if mismatches is None:
      kinds.append('any number of mismatches')
    elif mismatches:
      kinds.append(f'up to {_count(mismatches, "mismatch", "mismatches")}')
    kinds.append(f'up to {_count(indels, "indel")}')
    return f'best match (fewest edits: {" or ".join(kinds)})'

  def _slots(self, queries, edits, action='Searching', is_indels=False):
    """The indexes `queries` are searched against, one per k, and for each query the position
    of its index in that list: what rs_match and its siblings take to search every query at its
    own k in one call."""
    lengths = pl.Series([seq for _, seq in queries], dtype=pl.Utf8).str.len_chars()
    k_of_length = {length: k_for(length, edits) for length in lengths.unique().to_list()}
    ks = sorted(set(k_of_length.values()))
    slot_of_k = {k: slot for slot, k in enumerate(ks)}
    slot_series = lengths.replace_strict({n: slot_of_k[k] for n, k in k_of_length.items()}, return_dtype=pl.UInt8)
    slots = slot_series.to_list()
    paths = [self._index(k) for k in ks]
    per_k = dict(zip(*slot_series.value_counts().to_dict(as_series=False).values()))
    for slot, k in enumerate(ks):
      print(f"{action} {_count(per_k[slot], 'peptide')} against {self.proteome_name} (k={k}, "
            f"{'max_indels' if is_indels else 'max_mismatches'}={edits})...")
    return paths, slots

  def _search_peptides(self, queries, edits, is_indels=False):
    """Search each of (id, sequence) `queries` at its own k, in one engine call, and return the
    results frame, rows in query order."""
    if not queries:
      return self._miss_rows([], is_indels)
    paths, slots = self._slots(queries, edits, is_indels=is_indels)
    search = rs_indel_match if is_indels else rs_match
    cols, row_slots = search(paths, queries, edits, slots)
    return self._to_dataframe(cols, paths, is_indels, row_slots)

  def _search(self):
    """Mismatch or indel search of every linear query, each at its own k.

    max_indels=2 is homogeneous: two insertions or two deletions, never one of each. The
    text columns are cast to String so an indel batch that hits nothing has the same schema
    as one that does."""
    is_indels = self.max_indels > 0
    edits = self.max_indels if is_indels else self.max_mismatches
    self._recall_warning(edits)
    df = self._search_peptides(self.query, edits, is_indels)
    if is_indels:
      df = df.with_columns(pl.col('Matched Sequence', 'Indel Positions').cast(pl.Utf8))
    return df

  def _count_schema(self):
    """Counts columns; the level is named after the search, Mismatches or Indels. Count is
    Forward + Reverse: hits holding the whole query, and entries found inside it."""
    level = 'Indels' if self.max_indels > 0 else 'Mismatches'
    return {'Query ID': pl.Utf8, 'Query Sequence': pl.Utf8, level: pl.Int64, 'Count': pl.UInt64,
            'Forward': pl.UInt64, 'Reverse': pl.UInt64}

  def _count(self):
    """Hits per (peptide, mismatch or indel level), each peptide counted at its own k: one row
    per level with a hit, or one row with no level and Count 0 for a peptide with none. Forward
    counts come from the forward search's own matching and Reverse from the reverse search's
    hits, so they equal the search's rows per level and Direction. Both are tallied in the
    engine without keeping any hit, so memory is O(queries), independent of the number of
    hits."""
    schema = self._count_schema()
    if not self.query:   # counts are kept only for linear peptides
      return pl.DataFrame(schema=schema)
    is_indels = self.max_indels > 0
    edits = self.max_indels if is_indels else self.max_mismatches
    self._recall_warning(edits)
    paths, slots = self._slots(self.query, edits, action='Counting', is_indels=is_indels)
    level = next(iter(set(schema) - {'Query ID', 'Query Sequence', 'Count', 'Forward', 'Reverse'}))
    forward = pl.DataFrame(rs_match_counts(paths, self.query, edits, slots, is_indels),
                           schema={k: schema[k] for k in ('Query ID', 'Query Sequence', level, 'Count')}, orient='col')
    forward = forward.with_columns(pl.col('Count').alias('Forward'))
    reverse = self._reverse_counts(level)
    if reverse is None:
      return forward.with_columns(pl.lit(0, dtype=pl.UInt64).alias('Reverse')).select(list(schema))

    # Which query each forward row belongs to: rows come query by query, a query's levels
    # ascending, or one row with no level for a query with no hit, so a new query starts where
    # the (ID, sequence) pair changes, the level does not rise, or either row has no level. This
    # also splits identical neighbouring queries, each with its own rows.
    lvl, key = pl.col(level), pl.struct('Query ID', 'Query Sequence')
    starts = key.ne_missing(key.shift(1)) | lvl.is_null() | lvl.shift(1).is_null() | (lvl <= lvl.shift(1))
    forward = forward.with_columns(_q=(starts.cum_sum() - 1).cast(pl.Int64))
    if forward['_q'].max() != len(self.query) - 1:
      raise RuntimeError('counts rows do not line up with the queries')
    # A query's no-hit row goes once it has a reverse hit.
    forward = forward.filter(~(lvl.is_null() & pl.col('_q').is_in(reverse['_q'].implode())))
    merged = forward.join(reverse, on=['_q', level, 'Query ID', 'Query Sequence'], how='full', coalesce=True)
    return merged.with_columns(
      pl.col('Forward').fill_null(0),
      pl.col('Reverse').fill_null(0),
    ).with_columns(
      (pl.col('Forward') + pl.col('Reverse')).alias('Count'),
    ).sort('_q', level, maintain_order=True).select(list(schema)).cast(schema)

  def _reverse_counts(self, level):
    """Reverse hits per (query place, level), with the query's ID and sequence, or None. The
    engine tallies them without keeping any (rs_short_target_counts), so memory stays
    O(queries), however many hits there are. A reverse hit spanning the whole query (only
    possible with indels: an entry shorter by its deletions) is not tallied: it is the forward
    search's own alignment of the query on the whole entry -- the same interior, single-kind
    indels either way, and the forward search finds every one at these lengths (a query longer
    than an entry of MIN_TARGET_LEN residues has at least 2 * (2 + 1)) -- so it is counted once,
    as forward, as _merge_short_targets keeps it."""
    is_indels = self.max_indels > 0
    edits = self.max_indels if is_indels else self.max_mismatches
    found = self._run_reverse_search('Counting', lambda proteome, queries, lo, hi: rs_short_target_counts(
      proteome, queries, lo, hi, edits, is_indels, SHORT_TARGET_CHANCE_RESIDUES))
    if found is None:
      return None
    searched, parts = found
    self._chance_warning(sum(part[3] for part in parts), {n for part in parts for n in part[4]})
    schema = {'q_num': pl.Int64, level: pl.Int64, 'Reverse': pl.UInt64}
    counts = pl.concat([pl.DataFrame(part[:3], schema=schema, orient='col') for part in parts])
    if not counts.height:
      return None
    # An entry is in one k group only, but a query can hit entries of several.
    counts = counts.with_columns(searched.gather(counts['q_num'] - 1).alias('_q'))
    counts = counts.group_by('_q', level).agg(pl.col('Reverse').sum())
    queries = self._queries()
    return counts.with_columns(
      queries['Query ID'].gather(counts['_q']).alias('Query ID'),
      queries['Query Sequence'].gather(counts['_q']).alias('Query Sequence'),
    )

  def _run_reverse_search(self, action, run):
    """The reverse search: proteome entries shorter than the query that lie inside it, within
    the same edit budget. The forward search lays the whole query on a protein, so an entry
    shorter than the query never fits and is missed. Here the roles swap: the queries become a
    small index and each short entry is searched against it with the same engine, at the k its
    own length gets (k_for, as in the forward search). It runs on its own whenever it can find
    something: lengths are checked first, and it stops there when no entry of MIN_TARGET_LEN
    or more is shorter than the longest query; otherwise only the queries longer than the
    shortest such entry are indexed.

    `run(proteome index, queries index, lo, hi)` searches the entries of length [lo, hi) of one
    k group. The queries index is built in memory (rs_queries_index); only past preprocessing's
    batched-build size is it written to a temporary folder, as an index of a proteome would be.
    Returns None when the search does not run, else (searched, results): queries index protein
    n + 1 is self.query[searched[n]] (searched an Int64 Series), and results holds run's result
    per group."""
    is_indels = self.max_indels > 0
    edits = self.max_indels if is_indels else self.max_mismatches
    queries = self._queries()
    longest = queries['length'].max()
    # Any of this proteome's indexes holds every entry's sequence, and they all number the
    # proteins the same way; the forward search has just made its smallest-k one ready.
    pepidx_path = self._index(min(self.index_ks()))
    # (length, count) of the entries to search, shortest first. The entries themselves stay
    # in the index and the engine reads them there, so nothing that scales with the number of
    # entries crosses into Python.
    lengths = rs_short_lengths(pepidx_path, MIN_TARGET_LEN, longest)
    if not lengths:
      if longest <= MIN_TARGET_LEN:
        why = f"the longest query is {longest} aa, and an entry must be {MIN_TARGET_LEN}+ aa and shorter than it"
      else:
        why = (f"{self.proteome_name} has no entry of {MIN_TARGET_LEN}-{longest - 1} aa "
               f"({MIN_TARGET_LEN}+ aa, shorter than the longest query)")
      print(f"Reverse search skipped: {why}")
      return None
    # A query can hold only entries shorter than itself.
    shortest = lengths[0][0]
    searched = (queries['length'] > shortest).arg_true().cast(pl.Int64)

    # One group per k: k_for never falls as length grows, so each k covers one length range
    # [lo, hi), at most len(SEARCH_KS) of them.
    groups = []
    for length, _ in lengths:
      k = k_for(length, edits)
      if groups and groups[-1][0] == k:
        groups[-1][2] = length + 1
      else:
        groups.append([k, length, length + 1])

    self._recall_warning(edits, what='proteome entries', lengths=[length for length, _ in lengths])
    sequences = queries['Query Sequence'].gather(searched).to_list()   # protein n + 1 is query searched[n]
    print(f"{action} in reverse: {_count(sum(count for _, count in lengths), 'entry', 'entries')} of {self.proteome_name} "
          f"({MIN_TARGET_LEN}+ aa, shorter than the longest query) inside the queries "
          f"(k={','.join(str(k) for k, _, _ in groups)}, {'max_indels' if is_indels else 'max_mismatches'}={edits})...")
    results = []
    searched_lengths = queries['length'].gather(searched)
    occurrences = sum(int((searched_lengths - k + 1).clip(lower_bound=0).sum()) for k, _, _ in groups)
    with tempfile.TemporaryDirectory() as spill:
      def build(k):
        return rs_queries_index(sequences, k, os.path.join(spill, f'queries_{k}mers.pepidx'))

      if len(groups) > 1 and occurrences <= CONCURRENT_QUERY_INDEX_MAX_OCCURRENCES:
        # Every group's index at once (rs_queries_index releases the GIL), then the searches in
        # group order, as below: the same indexes and the same rows, sooner.
        with ThreadPoolExecutor(len(groups)) as pool:
          indexes = list(pool.map(build, [k for k, _, _ in groups]))
        for (k, lo, hi), queries_index in zip(groups, indexes):
          results.append(run(pepidx_path, queries_index, lo, hi))
        del indexes, queries_index   # a spilled index maps its file: let it go before the folder does
      else:
        for k, lo, hi in groups:
          queries_index = build(k)
          results.append(run(pepidx_path, queries_index, lo, hi))
          del queries_index   # a spilled index maps its file: let it go before the folder does
    return searched, results

  def _chance_warning(self, n, lengths):
    """An entry of a few residues occurs by chance in many queries, so its hits say little:
    warn about the `n` reverse hits sharing fewer than SHORT_TARGET_CHANCE_RESIDUES residues
    with their query (entry length minus the edits used, a lower bound for deletions)."""
    if n:
      print(f"Warning: {n} short-target hit(s) share fewer than {SHORT_TARGET_CHANCE_RESIDUES} "
            f"residues with their query (entry lengths: {sorted(lengths)}); sequences that short are likely "
            f"to occur in a query by chance.")

  def _reverse_hits(self):
    """The reverse search's hits (_run_reverse_search), or None when there are none: one row
    per hit, sorted by query, entry, then place in the query, with _q (0-based place in
    self.query), t_num (entry protein number), t_seq (the entry), win (the query window it
    aligned to), n (edits), qs / qe (1-based span of the query), positions (the Mutated or Indel
    Positions text, numbered along the query)."""
    is_indels = self.max_indels > 0
    edits = self.max_indels if is_indels else self.max_mismatches
    found = self._run_reverse_search('Searching', lambda proteome, queries, lo, hi: rs_short_target_match(
      proteome, queries, lo, hi, edits, is_indels))
    if found is None:
      return None
    searched, parts = found
    names = ['t_num', 't_seq', 'win', 'q_num', 'n', 'qs', 'qe', 'positions']
    schema = {'t_num': pl.Int64, 't_seq': pl.Utf8, 'win': pl.Utf8, 'q_num': pl.Int64, 'n': pl.Int64,
              'qs': pl.Int64, 'qe': pl.Int64, 'positions': pl.Utf8}
    hits = pl.concat([pl.DataFrame(dict(zip(names, cols)), schema=schema) for cols in parts])
    hits = hits.with_columns(searched.gather(hits['q_num'] - 1).alias('_q')).drop('q_num')
    # An entry as long as the query is the forward search's to find.
    q_len = self._queries()['length'].gather(hits['_q'])
    shorter = pl.col('t_seq').str.len_chars() < q_len
    # Reported as reverse rows: the hits _merge_short_targets does not fold into forward rows
    # (those span the whole query; see _reverse_counts).
    reported = shorter & ~((pl.col('qs') == 1) & (pl.col('qe') == q_len))
    chance = hits.filter(reported & (pl.col('t_seq').str.len_chars() - pl.col('n') < SHORT_TARGET_CHANCE_RESIDUES))
    self._chance_warning(chance.height, set(chance['t_seq'].str.len_chars().unique().to_list()))
    hits = hits.filter(shorter)
    if not hits.height:
      return None
    return hits.sort('_q', 't_num', 'qs', 'qe', maintain_order=True).select(
      '_q', 't_num', 't_seq', 'win', 'n', 'qs', 'qe', 'positions')

  def _short_target_search(self):
    """The reverse search's hits (_reverse_hits) as result rows, reported from the query's
    side: Matched Sequence is the whole entry, Index start/end span all of it, Query start/end
    say where it landed in the query (_merge_short_targets turns them into Query Span), and
    edit positions are numbered along the query (the engine writes them). Returns None when
    nothing was found. Built column by column: a hit-heavy search has a row per hit."""
    is_indels = self.max_indels > 0
    found = self._reverse_hits()
    if found is None:
      return None
    query = self._query_runs()[found['_q']]
    # Through _to_dataframe for the metadata join and Protein ID versioning.
    cols = (
      query['Query ID'], query['Query Sequence'], found['t_seq'], found['t_num'], found['n'],
      found['positions'], pl.repeat(1, found.height, dtype=pl.Int64, eager=True),
      found['t_seq'].str.len_chars(),
    )
    df = self._to_dataframe(cols, [self._index(min(self.index_ks()))], is_indels)
    return df.with_columns(
      found['qs'].alias('Query start'), found['qe'].alias('Query end'),
    ).select(_after_index_end(self._final_columns(is_indels), ['Query start', 'Query end'])).with_columns(
      query['_run'],
    )

  def _queries(self):
    """self.query as a frame -- Query ID, Query Sequence, length (residues) and _run -- built
    once, so no step walks the queries in Python again: the linear queries are fixed once
    __init__ has set aside the ones it cannot search. _run numbers the query runs as the result
    rows number them (_merge_short_targets, _add_unsearchable_misses): consecutive identical
    (ID, sequence) queries share one."""
    if self._query_frame is None:
      ids, seqs = zip(*self.query) if self.query else ((), ())
      queries = pl.DataFrame({'Query ID': pl.Series(ids, dtype=pl.Utf8), 'Query Sequence': pl.Series(seqs, dtype=pl.Utf8)})
      same = pl.struct('Query ID', 'Query Sequence')
      self._query_frame = queries.with_columns(
        length=pl.col('Query Sequence').str.len_chars().cast(pl.Int64),
        _run=same.ne_missing(same.shift(1)).cum_sum().cast(pl.Int64) - 1,
      )
    return self._query_frame

  def _query_lengths(self):
    """The distinct lengths of the linear queries."""
    return set(self._queries()['length'].unique().to_list())

  def _query_runs(self):
    """(Query ID, Query Sequence, _run) of every linear query (see _queries)."""
    return self._queries().select('Query ID', 'Query Sequence', '_run')

  def _merge_short_targets(self, forward, short):
    """Add the reverse hits to the forward results without changing any forward row, and give
    every row its Direction and Query Span: forward hits (the whole query on an entry) read
    'forward' with no span, reverse hits 'reverse' with the span of the query the entry covers,
    as 'start-end', 1-based. A reverse hit the forward search already reported -- an entry
    shorter than the query only by the indels it absorbs -- is kept once, as its forward row.
    A query's miss row goes once it has a reverse hit; miss rows have neither column."""
    forward = self._as_forward(forward, self.max_indels > 0)
    if short is None:
      return forward
    hit = pl.col('Matched Sequence').is_not_null()

    # Each query's rows stay together, in query order. Forward rows come query by query, at
    # least one each (a miss row if nothing hit), so a new (ID, sequence) pair starts the next
    # query's run; the reverse rows carry the run of the query they were found in.
    # Repeated identical queries share a run, and their rows are the same anyway.
    same = pl.struct('Query ID', 'Query Sequence')
    forward = forward.with_columns(_run=same.ne_missing(same.shift(1)).cum_sum() - 1)
    # The reverse rows carry _queries' run numbers; the matching below and the sort rely on the
    # forward rows numbering the same runs (every query has at least one forward row).
    if forward['_run'].max() != self._queries()['_run'].max():
      raise RuntimeError('forward rows do not line up with the queries')
    columns = forward.columns
    # Only the queries with a reverse hit can lose a reverse row to a forward one or their miss
    # row, so the matching below looks at their forward rows alone: usually a few of many.
    forward = forward.with_row_index('_row')
    touched = forward.filter(pl.col('_run').is_in(short['_run'].unique().implode()))

    # The query span is part of the key: an entry can sit at several places in one query,
    # and only the placement covering the whole query is the forward row's alignment.
    key = ['Query ID', 'Query Sequence', 'Protein ID', 'Matched Sequence',
           'Index start', 'Index end', 'Query start', 'Query end']
    # A forward search that hit nothing leaves its text columns typed Null, which cannot be
    # joined against strings.
    forward_keys = touched.filter(hit).with_columns(
      pl.lit(1, dtype=pl.Int64).alias('Query start'),
      pl.col('Query Sequence').str.len_chars().cast(pl.Int64).alias('Query end'),
    ).select(key).cast(dict(short.select(key).schema))
    short = short.join(forward_keys, on=key, how='anti', maintain_order='left')
    short = short.with_columns(
      pl.lit('reverse').alias('Direction'),
      pl.concat_str(pl.col('Query start'), pl.lit('-'), pl.col('Query end')).alias('Query Span'),
    ).select(columns)

    gained = short.select('Query ID', 'Query Sequence').unique()
    resolved = touched.filter(~hit).join(gained, on=['Query ID', 'Query Sequence'], how='semi').get_column('_row')
    forward = forward.filter(~pl.col('_row').is_in(resolved.implode())).drop('_row')
    # The stable sort puts each query's reverse rows right after its forward rows.
    merged = pl.concat([forward, short], how='vertical_relaxed')
    return merged.sort('_run', maintain_order=True).drop('_run')

  def _as_forward(self, df, is_indels):
    """`df`, rows of a forward search only, with Direction 'forward' on its hits and no Query
    Span; a miss row has neither."""
    return df.with_columns(
      pl.when(pl.col('Matched Sequence').is_not_null()).then(pl.lit('forward')).otherwise(None)
        .cast(pl.Utf8).alias('Direction'),
      pl.lit(None, dtype=pl.Utf8).alias('Query Span'),
    ).select(_after_index_end(self._final_columns(is_indels), ['Direction', 'Query Span']))

  def _recall_warning(self, edits, what='query peptides', lengths=None):
    """Warn about peptides too short for the seed guarantee: below 2 * (edits + 1) residues
    there are not edits + 1 disjoint 2-mers, so a real match may have an edit in every seed.
    The short-target search passes the lengths of the proteome entries it searches."""
    if lengths is None:
      lengths = [len(s) for _, s in self.query]
    unguaranteed = sorted({length for length in lengths if length < 2 * (edits + 1)})
    if unguaranteed:
      print(f"edits={edits}: complete recall is not guaranteed for {what} shorter "
            f"than {2 * (edits + 1)} residues (lengths: {unguaranteed}); a match may exist "
            f"but be missed.")

  def _pepidx_path(self, k):
    return os.path.join(
      self.preprocessed_files_path, f'{self.proteome_name}_{k}mers.pepidx'
    )

  def _index(self, k):
    """Path of this proteome's k-mer index, ready to search (see ready_index). Checked once per
    Matcher: best match asks again every round, and an index in a read-only folder, which
    cannot keep its source record, would have its FASTA checksummed each time."""
    if k not in self._ready_indexes:
      begun = time.perf_counter()
      self._ready_indexes[k] = ready_index(self.proteome_file, self._pepidx_path(k), k)
      self._build_seconds += time.perf_counter() - begun   # reported on its own line, not as search
    return self._ready_indexes[k]

  def _positional_query(self):
    """The query with each peptide's position as its ID. Searches run on positions, since
    FASTA IDs need not be unique; best_match_search puts the real IDs back."""
    return [(str(i), seq) for i, (_, seq) in enumerate(self.query)]

  def best_match_search(self):
    """Closest match per peptide, by fewest edits: each is searched in rounds (best_match_rounds),
    a mismatch search, an indel search or both, each at the k its budget allows, until a round
    finds a hit or its rounds, up to the ceilings -m and -i, run out. Rounds depend only on
    length, so they work length by length, and a round searches every unmatched peptide with
    one engine call per kind and budget. Each call's best rows are picked as they come
    (pick_best_rows), then a round's mismatch and indel picks against each other, mismatches
    first, so a full tie goes to the mismatch. Returns one row per peptide in the best-match
    columns, in query order, with the real Query IDs."""
    position = pl.col('Query ID').cast(pl.Int64)
    by_length = {}
    for qid, seq in self._positional_query():
      by_length.setdefault(len(seq), []).append((qid, seq))
    rounds = {length: best_match_rounds(length, self.mismatch_cap, self.indel_cap) for length in by_length}
    picked, exhausted = [], []
    past_guarantee, past_lengths = 0, set()
    round_number = 0
    while by_length:
      searched = sum(len(peptides) for peptides in by_length.values())
      before_round = len(exhausted)
      calls = ({}, {})   # [is_indels]: budget -> the peptides searched at it
      for length, peptides in by_length.items():
        searches = rounds[length][round_number]
        for is_indels, budget in enumerate(searches):
          if budget is not None:
            calls[is_indels].setdefault(budget, []).extend(peptides)
        edits = max(budget for budget in searches if budget is not None)
        if edits > length // 2 - 1 and length not in past_lengths:   # later rounds hold a subset
          past_lengths.add(length)
          past_guarantee += len(peptides)
      round_picks = []
      for is_indels in (False, True):
        for budget, peptides in sorted(calls[is_indels].items()):
          hits = self._search_peptides(peptides, budget, is_indels).filter(pl.col('Matched Sequence').is_not_null())
          hits = pick_best_rows(hits.with_columns(position), 'Indels' if is_indels else 'Mismatches')
          round_picks.append(best_match_layout(hits))
      best = pl.concat(round_picks, how='vertical_relaxed')
      if calls[0] and calls[1]:   # a peptide searched both ways has a row from each
        best = pick_best_rows(best, 'Mutations')
      picked.append(best)
      matched = {str(i) for i in best['Query ID'].to_list()}
      for length in list(by_length):
        left = [p for p in by_length[length] if p[0] not in matched]
        if left and round_number + 1 == len(rounds[length]):   # its last round: no match
          exhausted += left
          left = []
        if left:
          by_length[length] = left
        else:
          del by_length[length]
      remaining = sum(len(peptides) for peptides in by_length.values())
      out_of_rounds = len(exhausted) - before_round
      print(f"  -> round {round_number + 1}: {len(matched):,} of {searched:,} matched"
            + (f", {out_of_rounds:,} ended with no match" if out_of_rounds else "") + f", {remaining:,} left")
      round_number += 1
    if past_guarantee:
      # A peptide of length L has L // 2 disjoint 2-mers, so up to L // 2 - 1 edits one of
      # them is sure to match exactly. Past that a seed may hold an edit every time.
      print(f"Warning: {past_guarantee} peptide(s) had no match within the recall guarantee "
            f"(L // 2 - 1 edits for a peptide of length L) and were searched past it; for "
            f"them a closer match than the one reported, or any match at all, may have been missed.")

    if exhausted:
      first = heapq.nsmallest(10, (int(qid) for qid, _ in exhausted))
      self._no_match = (len(exhausted), [self.query[i][0] for i in first])
      picked.append(best_match_layout(self._miss_rows(exhausted)).with_columns(position))
    best = pl.concat(picked, how='vertical_relaxed').sort('Query ID')
    real_ids = pl.Series([qid for qid, _ in self.query], dtype=pl.Utf8)
    return best.with_columns(real_ids.gather(best['Query ID']).alias('Query ID'))

  def _best_match_epitopes(self, chunk=64):
    """Best match for the discontinuous epitopes: one row each, the fewest mismatches up to -m
    (uncapped: up to every residue) with the usual tie-breakers, in query order. Their positions
    are fixed, so indels never apply, and one scan of the proteome finds each epitope's fewest
    mismatches whatever the budget, so there is no ladder. The engine returns only (epitope,
    protein, mismatches) for the ties, which can be every protein long enough for an epitope
    whose best is poor; the pick runs on those and their metadata, and only the winners are
    built as rows. Chunks bound the ties held at once: an epitope that fits every human
    protein ties 82k times, and 64 of those take about 100 MB."""
    pepidx_path = self._index(2)
    epitopes = list(self.discontinuous_epitopes.items())
    budget = self.mismatch_cap if self.mismatch_cap is not None else max(len(r) for _, r in epitopes)
    within = ('exact only' if self.mismatch_cap == 0 else 'fewest mismatches'
              + (f', up to {self.mismatch_cap:,}' if self.mismatch_cap is not None else ''))
    print(f"Searching {_count(len(epitopes), 'discontinuous epitope')} against {self.proteome_name} ({within})...")
    winners = []
    for start in range(0, len(epitopes), chunk):
      ep, prot, mm = rs_discontinuous_fewest(pepidx_path, [r for _, r in epitopes[start:start + chunk]], budget)
      ties = pl.DataFrame({'Query ID': pl.Series(ep, dtype=pl.Int64) + start,
                           'protein_num': pl.Series(prot, dtype=pl.UInt32), 'Mismatches': pl.Series(mm, dtype=pl.Int64)})
      # The tie-breakers as small values, once per protein: joining the text metadata to every
      # tie would cost far more than the ties themselves.
      keys = self._metadata_table(pepidx_path, ties['protein_num'].unique().to_list()).select(
        'protein_num', *(e.alias(f'_tie{i}') for i, (e, _) in enumerate(TIE_BREAKERS)))
      ties = ties.join(keys, on='protein_num', how='left', maintain_order='left')
      winners.append(first_per_query(ties, ['Mismatches', *(f'_tie{i}' for i in range(len(TIE_BREAKERS)))],
                                     [False, *(d for _, d in TIE_BREAKERS)]).select('Query ID', 'protein_num'))
    winners = pl.concat(winners)
    # One row per epitope in order, the misses included, built by the engine.
    df = self._to_dataframe(rs_discontinuous_rows(pepidx_path, epitopes, winners['Query ID'].to_list(),
                                                  winners['protein_num'].to_list()), [pepidx_path])
    missed = df.filter(pl.col('Matched Sequence').is_null())['Query ID']
    if missed.len():
      self._epitope_no_match = (missed.len(), missed.head(10).to_list())
    return best_match_layout(df)

  def _say_no_match(self, n, first_ids):
    """Say how many peptides best match found no match for within its ceilings, naming the
    first by their IDs (`first_ids`, in query order)."""
    mismatches, indels = self.mismatch_cap, best_match_indel_ceiling(self.indel_cap)
    if mismatches is None:   # k=2 seeds still need one exact 2-mer, so "at any number" would overclaim
      kinds = ["the query's length in mismatches"]
    elif mismatches:
      kinds = [_count(mismatches, 'mismatch', 'mismatches')]
    else:
      kinds = []
    if indels:
      kinds.append(_count(indels, 'indel'))
    if mismatches is None:
      within = f'no match (searched up to {" / ".join(kinds)})'
    elif kinds:
      within = f'no match within {" / ".join(kinds)}'
    else:
      within = 'no exact match'
    more = f' ... and {n - len(first_ids):,} more' if n > len(first_ids) else ''
    print(f'{_count(n, "query", "queries")} had {within}: {", ".join(first_ids)}{more}')

  def _say_epitope_no_match(self, n, first_ids):
    """The no-match line for discontinuous epitopes, which take mismatches only. Uncapped, an
    epitope misses only when no protein reaches all its positions."""
    if self.mismatch_cap is None:
      within = 'no match (no protein reaches all its positions)'
    elif self.mismatch_cap:
      within = f'no match within {_count(self.mismatch_cap, "mismatch", "mismatches")}'
    else:
      within = 'no exact match'
    more = f' ... and {n - len(first_ids):,} more' if n > len(first_ids) else ''
    print(f'{_count(n, "discontinuous epitope")} had {within}: {", ".join(first_ids)}{more}')

  def _metadata_table(self, pepidx_path: str, protein_nums=None) -> pl.DataFrame:
    """Metadata for `protein_nums` (every protein when None), read from `pepidx_path`, the
    index the search just used. Protein numbers are that index's own FASTA ordinals, so any
    other file -- including one whose name merely shares this proteome's prefix, or a stale
    index of this proteome the freshness check cannot see -- would misattribute every hit.
    Searches pass only the proteins they hit: building the whole proteome's table (82k rows for
    human) cost more than the search itself on small queries. Within one match() each protein
    is read once per index (best match comes back to the same indexes every round): the frame
    returned holds at least the rows asked for, one per protein, so callers join on
    protein_num. A hit on a protein this index lacks means the search's indexes disagree,
    which raises."""
    if protein_nums is None:
      return self._read_metadata(pepidx_path, None)
    wanted = pl.Series(protein_nums, dtype=pl.UInt32)
    cache = self._metadata_cache.get(pepidx_path)
    if cache is not None:
      wanted = wanted.filter(~wanted.is_in(cache['protein_num'].implode()))
    if cache is None or wanted.len():
      fresh = self._read_metadata(pepidx_path, wanted.to_list())
      cache = fresh if cache is None else pl.concat([cache, fresh])
      self._metadata_cache[pepidx_path] = cache
    return cache

  def _read_metadata(self, pepidx_path, protein_nums):
    """_metadata_table's rows, read from the index (rs_metadata)."""
    try:
      pnum, pid, name, species, taxon, gene, exist, seqver, geneprio, swiss = rs_metadata(pepidx_path, protein_nums)
    except ValueError as e:   # .pepidx files are reused by name, so a FASTA edited in place leaves stale ones
      raise ValueError(
        f"{e}. This proteome's .pepidx files in {self.preprocessed_files_path} were most likely built "
        f"from different versions of {self.proteome_file}; delete them to rebuild."
      ) from e
    str_cols = ['Protein ID','Protein Name','Species','Taxon ID','Gene',
                'Protein Existence Level','Sequence Version','Gene Priority','SwissProt Reviewed']
    m = pl.DataFrame({
      'protein_num': pl.Series(pnum, dtype=pl.UInt32),
      'Protein ID': pid, 'Protein Name': name, 'Species': species, 'Taxon ID': taxon,
      'Gene': gene, 'Protein Existence Level': exist, 'Sequence Version': seqver,
      'Gene Priority': geneprio, 'SwissProt Reviewed': swiss,
    }, schema_overrides={c: pl.Utf8 for c in str_cols})   # String even when nothing was hit
    m = m.with_columns(
      pl.when(pl.col(c) == '').then(None).otherwise(pl.col(c)).alias(c) for c in str_cols
    )
    return m.with_columns([
      pl.col('Protein Existence Level').cast(pl.Int64),
      pl.col('Sequence Version').cast(pl.Int64),
      pl.col('Gene Priority').cast(pl.Int64),
      pl.col('SwissProt Reviewed').cast(pl.Int64).cast(pl.Boolean),
    ])

  def _final_columns(self, is_indels):
    """Column order of the results. Indel search reports Indels / Indel Positions and
    every other mode Mismatches / Mutated Positions, never both -- an empty twin column
    would imply a search that never ran."""
    edit_col = 'Indels' if is_indels else 'Mismatches'
    pos_col = 'Indel Positions' if is_indels else 'Mutated Positions'
    return [
      'Query ID','Query Sequence','Matched Sequence','Protein ID','Protein Name','Species',
      'Taxon ID','Gene', edit_col, pos_col,'Index start','Index end',
      'Protein Existence Level','Gene Priority','SwissProt Reviewed',
    ]

  def _to_dataframe(self, cols, pepidx_paths, is_indels=False, row_slots=None):
    """Build the results frame from the columnar Rust output, joining protein metadata
    once instead of cloning it into every hit row. Each row is labeled from the index that
    found it, `pepidx_paths[row_slots[i]]` (the first when row_slots is None): protein numbers
    are that index's own FASTA ordinals. Only the proteins the search hit are read, and the
    join keeps the hits' row order. rs_indel_match reuses the mismatch slot for its edit
    count and its `mutated` slot for the Indel Positions text, so only the column names differ by
    mode; an indel miss row's positions stay null."""
    qid, qseq, matched, pnum, mm, mutated, istart, iend = cols

    edit_col = 'Indels' if is_indels else 'Mismatches'
    pos_col = 'Indel Positions' if is_indels else 'Mutated Positions'
    final_columns = self._final_columns(is_indels)

    if not len(qid):   # lists from the engine, or Series
      schema = {c: pl.Utf8 for c in final_columns}
      for c in (edit_col, 'Index start', 'Index end', 'Protein Existence Level', 'Gene Priority'):
        schema[c] = pl.Int64
      schema['SwissProt Reviewed'] = pl.Boolean
      return pl.DataFrame(schema=schema)

    base = pl.DataFrame({
      'Query ID': qid,
      'Query Sequence': qseq,
      'Matched Sequence': matched,
      'protein_num': pl.Series(pnum, dtype=pl.UInt32),
      edit_col: pl.Series(mm, dtype=pl.Int64),
      pos_col: pl.Series(mutated, dtype=pl.Utf8),
      'Index start': pl.Series(istart, dtype=pl.Int64),
      'Index end': pl.Series(iend, dtype=pl.Int64),
    })
    if is_indels:   # an indel miss has no positions (a mismatch miss reports '[]', as before)
      base = base.with_columns(pl.when(pl.col('Matched Sequence').is_not_null()).then(pl.col(pos_col)).alias(pos_col))

    if len(pepidx_paths) > 1:
      base = base.with_columns(slot=pl.Series(row_slots, dtype=pl.UInt8))
      hits = base.filter(pl.col('protein_num').is_not_null())
      metadata = pl.concat([
        self._metadata_table(pepidx_paths[slot], group['protein_num'].unique())
          .with_columns(slot=pl.lit(slot, dtype=pl.UInt8))
        for (slot,), group in hits.group_by('slot')
      ] or [self._metadata_table(pepidx_paths[0], []).with_columns(slot=pl.lit(0, dtype=pl.UInt8))])
      keys = ['slot', 'protein_num']
    else:
      hit_proteins = base.get_column('protein_num').drop_nulls().unique()
      metadata = self._metadata_table(pepidx_paths[0], hit_proteins)
      keys = ['protein_num']
    df = base.join(metadata, on=keys, how='left', maintain_order='left').drop(keys)

    if self.sequence_version:
      df = df.with_columns(
        pl.when(pl.col('Sequence Version').is_not_null())
          .then(pl.col('Protein ID') + '.' + pl.col('Sequence Version').cast(pl.Utf8))
          .otherwise(pl.col('Protein ID'))
          .alias('Protein ID')
      )

    return df.drop('Sequence Version').select(final_columns)
