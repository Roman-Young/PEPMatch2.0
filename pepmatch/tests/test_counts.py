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
  return (
    df.filter(pl.col('Matched Sequence').is_not_null())
      .group_by(['Query Sequence', level])
      .agg(pl.len().alias('Count'))
      .with_columns(pl.col('Count').cast(pl.Int64))
      .sort(['Query Sequence', level])
  )

def _from_counts(df: pl.DataFrame, level: str = 'Mismatches') -> pl.DataFrame:
  return (
    df.filter(pl.col('Count') > 0)
      .group_by(['Query Sequence', level])
      .agg(pl.col('Count').sum().alias('Count'))
      .with_columns(pl.col('Count').cast(pl.Int64))
      .sort(['Query Sequence', level])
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
  assert counts.columns == ['Query ID', 'Query Sequence', 'Mismatches', 'Count']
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
  assert counts.columns == ['Query ID', 'Query Sequence', 'Indels', 'Count']
  assert full['Matched Sequence'].is_not_null().sum() > 0
  plt.assert_frame_equal(_from_full(full, 'Indels'), _from_counts(counts, 'Indels'))
  _assert_zero_rows_are_the_misses(full, counts, 'Indels')


def test_counts_only_rejects_best_match(proteome_path, exact_query):
  with pytest.raises(ValueError):
    Matcher(query=exact_query, proteome_file=proteome_path,
            counts_only=True, best_match=True)
