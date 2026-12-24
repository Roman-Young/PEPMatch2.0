import random
import re

import polars as pl
import pytest

from pepmatch import Matcher
from pepmatch.best_match import best_match_budgets, pick_best_rows
from pepmatch.matcher import index_ks

# Best match with a ceiling: -m N caps the mismatch ladder at N (0 = exact only), and a
# query with nothing within the ceiling gets one "no match" row. These tests are about the
# mismatch ladder, so best() turns indels off unless a test passes max_indels; best match with
# indels is in test_best_match_indels.py. Best match reports its edits
# as Mutations / Mutation Type / Mutated Positions, since it is the one mode that will mix
# mismatches and indels.
BEST_MATCH_COLUMNS = [
  'Query ID', 'Query Sequence', 'Matched Sequence', 'Protein ID', 'Protein Name', 'Species',
  'Taxon ID', 'Gene', 'Mutations', 'Mutation Type', 'Mutated Positions', 'Index start', 'Index end',
  'Protein Existence Level', 'Gene Priority', 'SwissProt Reviewed',
]
TARGET = 'GGGGMKTAYIAKQRQISFVKSHFGGGG'   # holds MKTAYIAKQRQ exactly
THREE_OFF = 'MKTAYIAKQRQ'.replace('K', 'W').replace('Q', 'E', 1)   # 3 substitutions from it


def header(i, gene='A', pe=1, sp=True, name='Protein'):
  db = 'sp' if sp else 'tr'
  return f'>{db}|P{i:05d}|X_HUMAN {name} OS=Homo sapiens OX=9606 GN={gene} PE={pe} SV=1'


@pytest.fixture
def fasta(tmp_path):
  path = tmp_path / 'p.fasta'
  path.write_text(f'{header(1)}\n{TARGET}\n{header(2)}\nWWWWWWWWWWWWWWWWWWWWWWWW\n')
  return path


def best(fasta, tmp_path, query, **kwargs):
  kwargs.setdefault('max_indels', 0)
  return Matcher(query=query, proteome_file=str(fasta), preprocessed_files_path=str(tmp_path),
                 best_match=True, **kwargs).match()


def test_best_match_reports_mutations_mutation_type_and_positions(fasta, tmp_path):
  df = best(fasta, tmp_path, ['MKTAYIAKQRQ', THREE_OFF])
  assert df.columns == BEST_MATCH_COLUMNS
  exact, off = df.row(0, named=True), df.row(1, named=True)
  assert (exact['Mutations'], exact['Mutation Type'], exact['Mutated Positions']) == (0, 'exact', '[]')
  assert (off['Mutations'], off['Mutation Type']) == (3, 'mismatch')
  assert off['Mutated Positions'] == '[2, 8, 9]'


def test_a_ceiling_stops_the_ladder_and_reports_no_match(fasta, tmp_path):
  row = best(fasta, tmp_path, [THREE_OFF], max_mismatches=2).row(0, named=True)
  assert row['Mutation Type'] == 'no match'
  assert row['Matched Sequence'] is None and row['Mutations'] is None and row['Mutated Positions'] is None
  assert row['Query Sequence'] == THREE_OFF


def test_a_ceiling_at_the_best_distance_still_finds_it(fasta, tmp_path):
  row = best(fasta, tmp_path, [THREE_OFF], max_mismatches=3).row(0, named=True)
  assert (row['Mutations'], row['Mutation Type']) == (3, 'mismatch')


def test_ceiling_zero_is_exact_only(fasta, tmp_path):
  df = best(fasta, tmp_path, ['MKTAYIAKQRQ', 'MKTAYIAKQRE'], max_mismatches=0)
  assert df['Mutation Type'].to_list() == ['exact', 'no match']


def test_the_terminal_names_the_queries_with_no_match_in_range(fasta, tmp_path, capsys):
  best(fasta, tmp_path, ['MKTAYIAKQRQ', THREE_OFF], max_mismatches=2)
  assert '1 query had no match within 2 mismatches: 2\n' in capsys.readouterr().out


def test_without_a_ceiling_only_unmatchable_queries_have_no_match(fasta, tmp_path, capsys):
  # Longer than every protein: no number of mismatches finds it.
  long = 'M' * 40
  df = best(fasta, tmp_path, ['MKTAYIAKQRQ', long])
  assert df['Mutation Type'].to_list() == ['exact', 'no match']
  assert "1 query had no match (searched up to the query's length in mismatches): 2\n" in capsys.readouterr().out


def test_a_long_no_match_list_is_cut_after_ten(fasta, tmp_path, capsys):
  queries = [f'>q{i}\n{THREE_OFF}' for i in range(13)]
  path = tmp_path / 'q.fasta'
  path.write_text('\n'.join(queries) + '\n')
  best(fasta, tmp_path, str(path), max_mismatches=1)
  out = capsys.readouterr().out
  assert '13 queries had no match within 1 mismatch: q0, q1, q2, q3, q4, q5, q6, q7, q8, q9 ... and 3 more\n' in out


def test_the_queries_line_names_the_ceiling(fasta, tmp_path, capsys):
  best(fasta, tmp_path, ['MKTAYIAKQRQ'], max_mismatches=2)
  assert 'Queries:  1 peptide (11 aa), best match (fewest mismatches, up to 2)\n' in capsys.readouterr().out


def test_set_aside_queries_and_epitopes_use_the_best_match_columns(fasta, tmp_path):
  df = best(fasta, tmp_path, ['MKTAYIAKQRQ', 'AB CD', 'M5, K6, T7'])
  assert df.columns == BEST_MATCH_COLUMNS
  by_query = {r['Query Sequence']: r for r in df.iter_rows(named=True)}
  assert by_query['AB CD']['Mutation Type'] == 'no match'
  assert by_query['M5, K6, T7']['Mutation Type'] == 'exact'


def test_a_written_best_match_file_has_the_best_match_columns(fasta, tmp_path):
  name = str(tmp_path / 'out')
  best(fasta, tmp_path, ['MKTAYIAKQRQ', THREE_OFF], max_mismatches=2, output_format='csv', output_name=name)
  written = pl.read_csv(f'{name}.csv')
  assert written.columns == BEST_MATCH_COLUMNS
  assert written['Mutation Type'].to_list() == ['exact', 'no match']


@pytest.mark.parametrize('length, cap, expected', [
  (15, None, [2, 4, 6, *range(7, 16)]),
  (15, 0, [0]),
  (15, 1, [1]),           # below the first budget (2): one round at the ceiling
  (15, 3, [2, 3]),
  (15, 4, [2, 4]),        # a budget equal to the ceiling ends the list there
  (9, 100, best_match_budgets(9)),   # past the length: the full ladder
])
def test_best_match_budgets_stop_at_the_ceiling(length, cap, expected):
  assert best_match_budgets(length, cap) == expected


def test_a_ceiling_limits_the_indexes_best_match_needs():
  assert index_ks([15], best_match=True, mismatch_cap=0, indel_cap=0) == [5]
  assert index_ks([15], best_match=True, indel_cap=0) == [2, 3, 5]


def test_the_ceiling_only_ever_turns_a_match_beyond_it_into_no_match(tmp_path):
  # Against an uncapped run, each capped run keeps every match within the ceiling at the
  # same distance, and reports "no match" for exactly the queries whose best is beyond it.
  rng = random.Random(7)
  aa = 'ACDEFGHIKLMNPQRSTVWY'
  proteins = [''.join(rng.choice(aa) for _ in range(rng.randint(60, 200))) for _ in range(60)]
  fasta = tmp_path / 'r.fasta'
  fasta.write_text(''.join(f'{header(i, gene=f"G{i}")}\n{p}\n' for i, p in enumerate(proteins)))
  queries = []
  for _ in range(150):
    p = rng.choice(proteins)
    length = rng.randint(10, 18)
    start = rng.randrange(len(p) - length)
    q = list(p[start:start + length])
    for i in rng.sample(range(length), rng.randint(0, 4)):
      q[i] = rng.choice(aa)
    queries.append(''.join(q))
  free = best(fasta, tmp_path, queries)
  for cap in (0, 1, 2, 3):
    capped = best(fasta, tmp_path, queries, max_mismatches=cap)
    for a, b in zip(free.iter_rows(named=True), capped.iter_rows(named=True)):
      if a['Mutations'] is not None and a['Mutations'] <= cap:
        assert (b['Mutations'], b['Mutation Type']) == (a['Mutations'], a['Mutation Type'])
      else:
        assert b['Mutation Type'] == 'no match'


def reference_filter(df):
  """The tie-breaking filter chain best match used before (kept as the oracle)."""
  matched_df = df
  for col, how in (('Mismatches', 'min'), ('Gene Priority', 'max')):
    agg = pl.col(col).min() if how == 'min' else pl.col(col).max()
    matched_df = matched_df.with_columns(agg.over('Query ID').alias('_x')).filter(pl.col(col) == pl.col('_x')).drop('_x')
  matched_df = matched_df.with_columns((~pl.col('Protein ID').str.contains('-')).cast(pl.Int8).alias('_c')).with_columns(
    pl.col('_c').max().over('Query ID').alias('_m')).filter(pl.col('_c') == pl.col('_m')).drop(['_c', '_m'])
  matched_df = matched_df.with_columns(pl.col('SwissProt Reviewed').cast(pl.Int8).max().over('Query ID').alias('_r')).filter(
    pl.col('SwissProt Reviewed').cast(pl.Int8) == pl.col('_r')).drop('_r')
  matched_df = matched_df.with_columns(pl.col('Protein Existence Level').min().over('Query ID').alias('_p')).filter(
    pl.col('Protein Existence Level') == pl.col('_p')).drop('_p')
  matched_df = matched_df.with_columns((~pl.col('Protein Name').str.contains('Fragment')).alias('_n')).with_columns(
    pl.col('_n').any().over('Query ID').alias('_h')).filter((pl.col('_n') & pl.col('_h')) | ~pl.col('_h')).drop(['_n', '_h'])
  return matched_df.unique(subset=['Query ID'], keep='first', maintain_order=True)


NULLABLE = ['Gene Priority', 'SwissProt Reviewed', 'Protein Existence Level', 'Protein Name']


@pytest.mark.parametrize('nulls', [[], *[[c] for c in NULLABLE], NULLABLE])
@pytest.mark.parametrize('seed', range(5))
def test_the_tie_breaker_picks_what_the_old_filter_picked(seed, nulls):
  # Wherever the old chain kept a query, the same row; where it dropped one (every row of
  # the query missing a metadata value it compared with ==), still one row.
  rng = random.Random(seed)
  n = 3000

  def maybe_null(value, column):
    return None if column in nulls and rng.random() < 0.3 else value
  df = pl.DataFrame({
    'Query ID': [str(rng.randrange(400)) for _ in range(n)],
    'Matched Sequence': ['X'] * n,
    'Mismatches': [rng.randrange(3) for _ in range(n)],
    'Gene Priority': [maybe_null(rng.randrange(2), 'Gene Priority') for _ in range(n)],
    'Protein ID': [f'P{rng.randrange(50)}' + rng.choice(['', '-2']) for _ in range(n)],
    'SwissProt Reviewed': [maybe_null(rng.random() < 0.5, 'SwissProt Reviewed') for _ in range(n)],
    'Protein Existence Level': [maybe_null(rng.randrange(6), 'Protein Existence Level') for _ in range(n)],
    'Protein Name': [maybe_null(rng.choice(['Kinase', 'Kinase (Fragment)']), 'Protein Name') for _ in range(n)],
    'row': list(range(n)),
  }, schema_overrides={'Gene Priority': pl.Int64, 'SwissProt Reviewed': pl.Boolean,
                       'Protein Existence Level': pl.Int64, 'Protein Name': pl.Utf8})
  old = reference_filter(df)
  new = pick_best_rows(df, 'Mismatches')
  assert new['Query ID'].n_unique() == new.height == df['Query ID'].n_unique()
  kept = new.filter(pl.col('Query ID').is_in(old['Query ID'].implode()))
  assert old.sort('Query ID')['row'].to_list() == kept.sort('Query ID')['row'].to_list()


def test_the_tie_breaker_never_drops_a_query_with_missing_metadata():
  df = pl.DataFrame({
    'Query ID': ['0', '0', '1'], 'Matched Sequence': ['X', 'X', 'X'], 'Mismatches': [1, 1, 0],
    'Gene Priority': [None, None, None], 'Protein ID': ['A', 'B', 'C'],
    'SwissProt Reviewed': [None, True, None], 'Protein Existence Level': [None, 2, None],
    'Protein Name': [None, 'Kinase', None],
  }, schema_overrides={'Gene Priority': pl.Int64, 'SwissProt Reviewed': pl.Boolean, 'Protein Existence Level': pl.Int64})
  picked = pick_best_rows(df, 'Mismatches').sort('Query ID')
  assert picked['Query ID'].to_list() == ['0', '1']
  assert picked['Protein ID'].to_list() == ['B', 'C']   # known metadata beats missing


def test_best_match_names_the_queries_with_no_match_by_their_own_ids(fasta, tmp_path, capsys):
  path = tmp_path / 'q.fasta'
  path.write_text(f'>first\nMKTAYIAKQRQ\n>second\n{THREE_OFF}\n')
  df = best(fasta, tmp_path, str(path), max_mismatches=1)
  assert df['Query ID'].to_list() == ['first', 'second']
  assert re.search(r'1 query had no match within 1 mismatch: second\n', capsys.readouterr().out)


def test_a_ceiling_ends_the_rounds_without_an_empty_one(fasta, tmp_path, capsys):
  best(fasta, tmp_path, ['MKTAYIAKQRQ', 'MKTAYIAKQRE'], max_mismatches=0)
  out = capsys.readouterr().out
  assert '  -> round 1: 1 of 2 matched, 1 ended with no match, 0 left\n' in out and 'round 2' not in out
  assert '1 query had no exact match: 2\n' in out


# The rows of the ceiling table with indels off (indels join the ladder in the next step):
#   -b -i 0       mismatches uncapped
#   -b -m 0 -i 0  exact only
def test_indels_off_leaves_mismatches_uncapped(fasta, tmp_path):
  df = best(fasta, tmp_path, ['MKTAYIAKQRQ', THREE_OFF, 'M' * 40], max_indels=0)
  assert df['Mutations'].to_list() == [0, 3, None]
  assert df['Mutation Type'].to_list() == ['exact', 'mismatch', 'no match']


def test_mismatches_and_indels_off_is_exact_only(fasta, tmp_path):
  queries = ['MKTAYIAKQRQ', THREE_OFF, 'MKTAYIAKQRE']
  df = best(fasta, tmp_path, queries, max_mismatches=0, max_indels=0)
  assert df['Mutation Type'].to_list() == ['exact', 'no match', 'no match']
  assert df['Matched Sequence'].to_list() == ['MKTAYIAKQRQ', None, None]


def test_a_protein_with_no_name_ties_with_a_fragment_as_before(tmp_path):
  # A custom FASTA header has no description. The old chain let such a hit tie with a
  # Fragment (then the first row won); sorting a missing name last would hand the win to
  # the Fragment instead.
  path = tmp_path / 'custom.fasta'
  path.write_text('>seq1\nMKTAYIAKQRQISFVKSHF\n>seq2 something (Fragment)\nMKTAYIAKQRQAAAAA\n')
  row = best(path, tmp_path, ['MKTAYIAKQRQ']).row(0, named=True)
  assert (row['Protein ID'], row['Protein Name']) == ('seq1.1', None)


def test_an_epitope_with_no_match_is_a_no_match_row(fasta, tmp_path):
  df = best(fasta, tmp_path, ['MKTAYIAKQRQ', 'C5, C6, C7'], max_mismatches=1)
  row = df.filter(pl.col('Query Sequence') == 'C5, C6, C7').row(0, named=True)
  assert (row['Matched Sequence'], row['Mutations'], row['Mutation Type'], row['Mutated Positions']) == \
    (None, None, 'no match', None)
