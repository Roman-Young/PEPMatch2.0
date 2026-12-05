import pytest
import polars as pl
import polars.testing as plt
from pathlib import Path
from pepmatch import Matcher


@pytest.fixture
def proteome_path() -> Path:
  return Path(__file__).parent / 'data' / 'proteome.fasta'

@pytest.fixture
def mismatch_query() -> Path:
  return Path(__file__).parent / 'data' / 'mismatching_query.fasta'

@pytest.fixture
def exact_query() -> Path:
  return Path(__file__).parent / 'data' / 'exact_match_query.fasta'


def _from_full(df: pl.DataFrame, level: str = 'Mismatches') -> pl.DataFrame:
  """The search's hit rows per (peptide, level, Direction)."""
  return (
    df.filter(pl.col('Matched Sequence').is_not_null())
      .group_by(['Query Sequence', level, 'Direction'])
      .agg(pl.len().alias('Count'))
      .with_columns(pl.col('Count').cast(pl.Int64))
      .sort(['Query Sequence', level, 'Direction'])
  )

def _from_counts(df: pl.DataFrame, level: str = 'Mismatches') -> pl.DataFrame:
  """The counts per (peptide, level, direction), Forward and Reverse as rows."""
  assert (df['Count'] == df['Forward'] + df['Reverse']).all()
  return (
    df.select('Query Sequence', level, 'Forward', 'Reverse')
      .unpivot(index=['Query Sequence', level], on=['Forward', 'Reverse'], variable_name='Direction', value_name='Count')
      .filter(pl.col('Count') > 0)
      .with_columns(pl.col('Direction').str.to_lowercase())
      .group_by(['Query Sequence', level, 'Direction'])
      .agg(pl.col('Count').sum().alias('Count'))
      .with_columns(pl.col('Count').cast(pl.Int64))
      .sort(['Query Sequence', level, 'Direction'])
  )

def _assert_zero_rows_are_the_misses(full: pl.DataFrame, counts: pl.DataFrame, level: str = 'Mismatches'):
  """A query with no hits has exactly one counts row, with no level and Count 0; the others
  have none."""
  key = ['Query ID', 'Query Sequence']
  zero = counts.filter(pl.col('Count') == 0)
  assert zero[level].null_count() == zero.height
  assert counts.filter(pl.col(level).is_null()).height == zero.height
  missed = full.group_by(key).agg(pl.col('Matched Sequence').is_not_null().any().alias('hit')).filter(~pl.col('hit'))
  assert sorted(zero.select(key).rows()) == sorted(missed.select(key).rows())


def test_counts_parity_mismatch(proteome_path, mismatch_query):
  """counts_only must equal the full output grouped by (peptide, mismatch level)."""
  full = Matcher(query=mismatch_query, proteome_file=proteome_path,
                 max_mismatches=3).match()
  counts = Matcher(query=mismatch_query, proteome_file=proteome_path,
                   max_mismatches=3, counts_only=True).match()
  assert counts.columns == ['Query ID', 'Query Sequence', 'Mismatches', 'Count', 'Forward', 'Reverse']
  plt.assert_frame_equal(_from_full(full), _from_counts(counts))
  _assert_zero_rows_are_the_misses(full, counts)


def test_counts_parity_exact(proteome_path, exact_query):
  full = Matcher(query=exact_query, proteome_file=proteome_path,
                 max_mismatches=0).match()
  counts = Matcher(query=exact_query, proteome_file=proteome_path,
                   max_mismatches=0, counts_only=True).match()
  plt.assert_frame_equal(_from_full(full), _from_counts(counts))
  _assert_zero_rows_are_the_misses(full, counts)


def _indel_queries(exact_query):
  """Each exact peptide as it is, with a residue added (a deletion from it), with one dropped
  (an insertion), with two dropped, and an unrelated peptide that matches nothing."""
  from Bio import SeqIO
  queries = []
  for record in list(SeqIO.parse(str(exact_query), 'fasta'))[:40]:
    s = str(record.seq)
    mid = len(s) // 2
    queries += [s, s[:mid] + 'W' + s[mid:], s[:mid] + s[mid + 1:], s[:mid - 1] + s[mid + 1:]]
  return queries + ['WWWWWWWWWWWWWW']


@pytest.mark.parametrize('indels', [1, 2])
def test_counts_parity_indels(proteome_path, exact_query, indels):
  """counts_only with indels must equal the indel search grouped by (peptide, indel level)."""
  query = _indel_queries(exact_query)
  full = Matcher(query=query, proteome_file=proteome_path, max_indels=indels).match()
  counts = Matcher(query=query, proteome_file=proteome_path, max_indels=indels, counts_only=True).match()
  assert set(full['Indels'].drop_nulls().to_list()) == set(range(indels + 1))   # every level occurs
  assert counts.columns == ['Query ID', 'Query Sequence', 'Indels', 'Count', 'Forward', 'Reverse']
  assert full['Matched Sequence'].is_not_null().sum() > 0
  plt.assert_frame_equal(_from_full(full, 'Indels'), _from_counts(counts, 'Indels'))
  _assert_zero_rows_are_the_misses(full, counts, 'Indels')


def test_counts_only_rejects_best_match(proteome_path, exact_query):
  with pytest.raises(ValueError):
    Matcher(query=exact_query, proteome_file=proteome_path,
            counts_only=True, best_match=True)


# With entries shorter than the queries, so the reverse search finds things: counts equal the
# search's rows per (peptide, level, Direction) in every mode. Queries include repeats (as
# neighbours and apart), ones too short to hold any entry, and set-aside ones.

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'


def _edit(rng, seq, indels, n):
  seq = list(seq)
  for _ in range(n):
    if not indels:
      i = rng.randrange(len(seq))
      seq[i] = rng.choice(AMINO_ACIDS)
    elif rng.random() < 0.5 and len(seq) > 3:
      del seq[rng.randrange(1, len(seq) - 1)]
    else:
      seq.insert(rng.randrange(1, len(seq)), rng.choice(AMINO_ACIDS))
  return ''.join(seq)


@pytest.mark.parametrize('kwargs', [{}, {'max_mismatches': 1}, {'max_mismatches': 2},
                                    {'max_indels': 1}, {'max_indels': 2}])
@pytest.mark.parametrize('seed', range(4))
def test_counts_equal_the_search_rows_by_direction(tmp_path, kwargs, seed):
  import random
  rng = random.Random(seed)
  indels = 'max_indels' in kwargs
  edits = kwargs.get('max_indels', kwargs.get('max_mismatches', 0))
  queries = [''.join(rng.choice('ACDEG') for _ in range(rng.randint(5, 18))) for _ in range(30)]
  entries = [''.join(rng.choice('ACDEG') for _ in range(rng.randint(40, 80))) for _ in range(5)]
  for _ in range(60):   # windows of queries, edited, as short entries
    q = rng.choice(queries)
    n = rng.randint(4, len(q))
    start = rng.randrange(len(q) - n + 1)
    entries.append(_edit(rng, q[start:start + n], indels, rng.randint(0, edits)))
  for _ in range(5):    # queries edited inside long entries, for forward hits
    entries.append('GGG' + _edit(rng, rng.choice(queries), indels, rng.randint(0, edits)) + 'GGG')
  queries += [queries[3], queries[3], 'ACD', '', queries[0]]
  fasta = tmp_path / 'p.fasta'
  fasta.write_text(''.join(f'>sp|E{i}|E{i} e OS=x OX=1 GN=E{i} PE=1 SV=1\n{e}\n' for i, e in enumerate(entries)))
  run = dict(query=queries, proteome_file=str(fasta), preprocessed_files_path=str(tmp_path), **kwargs)
  full = Matcher(**run).match()
  counts = Matcher(**run, counts_only=True).match()
  level = 'Indels' if indels else 'Mismatches'
  assert full.filter(pl.col('Direction') == 'reverse').height > 0
  plt.assert_frame_equal(_from_full(full, level), _from_counts(counts, level))
  _assert_zero_rows_are_the_misses(full, counts, level)
  # One block of rows per query, in query order.
  blocks = counts.select('Query ID').unique(maintain_order=True)['Query ID'].to_list()
  assert blocks == [str(i + 1) for i in range(len(queries))]
