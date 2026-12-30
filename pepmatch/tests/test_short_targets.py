import re
import pytest
import polars as pl
import polars.testing as plt

from pathlib import Path

from pepmatch import Matcher, Preprocessor
from pepmatch._rs import rs_metadata, rs_short_lengths, rs_short_proteins

# Lengths 18, 5, 2, 0, 10. The fourth record has no sequence line, so it is stored as an
# empty protein; it must still take protein number 4 so the fifth keeps number 5.
SHORT_PROTEOME = (
  '>sp|P11111|LONG_HUMAN Long protein OS=Homo sapiens OX=9606 GN=LNG PE=1 SV=1\n'
  'MKVLATGGWQMKRRDEYH\n'
  '>sp|P22222|FIVE_HUMAN Five-mer OS=Homo sapiens OX=9606 GN=FIV PE=1 SV=1\n'
  'RRHFD\n'
  '>sp|P33333|TWO_HUMAN Two-mer OS=Homo sapiens OX=9606 GN=TWO PE=1 SV=1\n'
  'AC\n'
  '>sp|P44444|EMPTY_HUMAN Empty OS=Homo sapiens OX=9606 GN=EMP PE=1 SV=1\n'
  '>sp|P55555|TEN_HUMAN Ten-mer OS=Homo sapiens OX=9606 GN=TEN PE=1 SV=1\n'
  'PQRSTWYVDE\n'
)


@pytest.fixture
def short_proteome(tmp_path) -> Path:
  fasta = tmp_path / 'short.fasta'
  fasta.write_text(SHORT_PROTEOME)
  for k in (2, 8):
    Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path)).preprocess(k)
  return fasta


def index_at(proteome, k):
  return str(proteome.with_name(f'short_{k}mers.pepidx'))


def test_short_proteins_numbering_matches_metadata(short_proteome):
  nums, seqs = rs_short_proteins(index_at(short_proteome, 8), 0, 100)
  assert nums == [1, 2, 3, 4, 5]
  assert seqs == ['MKVLATGGWQMKRRDEYH', 'RRHFD', 'AC', '', 'PQRSTWYVDE']
  ids = dict(zip(*rs_metadata(index_at(short_proteome, 8), nums)[:2]))
  assert [ids[n] for n in nums] == ['P11111', 'P22222', 'P33333', 'P44444', 'P55555']


def test_short_proteins_bounds_are_min_inclusive_max_exclusive(short_proteome):
  index = index_at(short_proteome, 8)
  assert rs_short_proteins(index, 5, 10) == ([2], ['RRHFD'])
  assert rs_short_proteins(index, 5, 11) == ([2, 5], ['RRHFD', 'PQRSTWYVDE'])
  assert rs_short_proteins(index, 1, 5) == ([3], ['AC'])


def test_short_proteins_include_proteins_shorter_than_k(short_proteome):
  # The 5-mer and 2-mer have no 8-mers, so they are absent from the k-mer table, but the
  # reversed search needs them precisely because they are short.
  assert rs_short_proteins(index_at(short_proteome, 8), 2, 8) == ([2, 3], ['RRHFD', 'AC'])


def test_short_proteins_do_not_depend_on_k(short_proteome):
  assert rs_short_proteins(index_at(short_proteome, 2), 0, 100) == rs_short_proteins(index_at(short_proteome, 8), 0, 100)


def test_short_lengths_count_the_proteins_short_proteins_returns(short_proteome):
  # The histogram the search picks k and warns from, without reading the sequences.
  index = index_at(short_proteome, 8)
  assert rs_short_lengths(index, 0, 100) == [(0, 1), (2, 1), (5, 1), (10, 1), (18, 1)]
  assert rs_short_lengths(index, 5, 10) == [(5, 1)]
  assert rs_short_lengths(index, 5, 11) == [(5, 1), (10, 1)]
  assert rs_short_lengths(index, 11, 11) == []
  assert rs_short_lengths(index_at(short_proteome, 2), 0, 100) == rs_short_lengths(index, 0, 100)


# ── The short-target search: proteome entries shorter than the query that lie inside it. ──
# Expected rows below are worked out by hand from the query's side, never by running the
# engine: Matched Sequence is the whole entry, Index start/end span all of it, Query
# start/end say where it sits in the query, and edit positions count along the query.

QUERY = 'MKTAYIAKQRQISFVK'   # 16 residues: M1 K2 T3 A4 Y5 I6 A7 K8 Q9 R10 Q11 I12 S13 F14 V15 K16


def write_entries(path, entries):
  path.write_text(''.join(
    f'>sp|{name}|{name} {name} protein OS=Test OX=1 GN={name} PE=1 SV=1\n{seq}\n'
    for name, seq in entries.items()
  ))
  return path


def search(tmp_path, entries, query=None, **kwargs):
  """Search `query` (default [QUERY]) against a FASTA of `entries` (name -> sequence)."""
  fasta = write_entries(tmp_path / 'db.fasta', entries)
  return Matcher(
    query=query or [QUERY], proteome_file=str(fasta), preprocessed_files_path=str(tmp_path),
    output_format='dataframe', **kwargs,
  ).match()


def forward_only(monkeypatch, tmp_path, entries, **kwargs):
  """The same search with no entry long enough to be searched in reverse."""
  with monkeypatch.context() as m:
    m.setattr('pepmatch.matcher.MIN_TARGET_LEN', 10 ** 6)
    return search(tmp_path, entries, **kwargs)


def hits(df):
  """(Protein ID, Matched, edits, positions, Index start, Index end, Query start, Query end,
  Direction)."""
  edit_col, pos_col = df.columns[8], df.columns[9]
  h = df.filter(pl.col('Matched Sequence').is_not_null())
  return sorted(zip(
    h['Protein ID'], h['Matched Sequence'], h[edit_col], h[pos_col],
    h['Index start'], h['Index end'], h['Query start'], h['Query end'], h['Direction'],
  ))


FWD = (1, len(QUERY), 'forward')   # a forward hit of QUERY covers all of it


def assert_skipped(out):
  """The reverse search did not run, and the terminal says why."""
  assert 'in reverse:' not in out
  assert re.search(r'\nReverse search skipped: (db has no entry of 5-\d+ aa \(5\+ aa, shorter than the longest query\)'
                   r'|the longest query is \d aa, and an entry must be 5\+ aa and shorter than it)\n', out)


def rev(start, end):
  """Query start, Query end and Direction of a reverse hit covering query positions start-end."""
  return (start, end, 'reverse')


@pytest.mark.parametrize('target, q_start, q_end', [
  (QUERY[0:10], 1, 10),    # prefix
  (QUERY[2:12], 3, 12),    # interior: holds only one of the query's 8-mer tiles
  (QUERY[6:16], 7, 16),    # suffix
  (QUERY[4:12], 5, 12),    # 8-mer
  (QUERY[3:8], 4, 8),      # 5-mer, the floor (MIN_TARGET_LEN)
])
def test_exact_entry_inside_query(tmp_path, target, q_start, q_end):
  df = search(tmp_path, {'T': target})
  assert hits(df) == [('T.1', target, 0, '[]', 1, len(target), *rev(q_start, q_end))]


@pytest.mark.parametrize('target', [QUERY[3:7], QUERY[6:8], QUERY[6:7]])
def test_entries_below_the_floor_are_not_searched_in_reverse(tmp_path, capsys, target):
  # 4 residues or fewer: skipped (MIN_TARGET_LEN = 5).
  df = search(tmp_path, {'T': target, 'L': 'GGGG' + QUERY + 'GGGG'})
  assert [h[0] for h in hits(df)] == ['L.1']
  assert_skipped(capsys.readouterr().out)


def test_the_progress_line_names_the_floor(tmp_path, capsys):
  search(tmp_path, {'T': QUERY[2:12]})
  assert 'Searching in reverse: 1 entry of db (5+ aa, shorter than the longest query) inside the queries (k=5, max_mismatches=0)...' \
    in capsys.readouterr().out


@pytest.mark.parametrize('target, mismatches, positions, q_start, q_end', [
  ('KTAYIAWQRQ', 1, '[8]', 2, 11),       # K8 -> W, entry starts at query position 2
  ('YIWKQRQI', 1, '[7]', 5, 12),         # A7 -> W, entry starts at query position 5
  ('WTAYIAKQRQ', 1, '[2]', 2, 11),       # mismatch on the entry's own first residue
  ('TAWIAKQWQI', 2, '[5, 10]', 3, 12),   # Y5 -> W and R10 -> W
])
def test_mismatched_entry_positions_count_along_the_query(tmp_path, target, mismatches, positions, q_start, q_end):
  df = search(tmp_path, {'T': target}, max_mismatches=mismatches)
  assert hits(df) == [('T.1', target, mismatches, positions, 1, len(target), *rev(q_start, q_end))]


@pytest.mark.parametrize('target, indels, label, q_start, q_end', [
  # The entry carries a W the query lacks: an insertion before query position 9 (Q9). Read
  # from the entry's side it would be 'd: W[8]'.
  ('KTAYIAKWQRQISFV', 1, 'i: W[9]', 2, 15),
  ('KTAYIKQRQIS', 1, 'd: A[7]', 2, 13),             # A7 missing from the entry
  ('TAYIWAKQRQWISF', 2, 'i: W[7], i: W[12]', 3, 14),
  ('KTAYAKQRISFV', 2, 'd: I[6], d: Q[11]', 2, 15),
])
def test_indel_entry_labels_count_along_the_query(tmp_path, target, indels, label, q_start, q_end):
  df = search(tmp_path, {'T': target}, max_indels=indels)
  assert hits(df) == [('T.1', target, indels, label, 1, len(target), *rev(q_start, q_end))]


def test_entry_twice_in_query_reports_both_places(tmp_path):
  df = search(tmp_path, {'T': 'AKQRQISF'}, query=['AKQRQISFAKQRQISF'])
  assert hits(df) == [
    ('T.1', 'AKQRQISF', 0, '[]', 1, 8, *rev(1, 8)),
    ('T.1', 'AKQRQISF', 0, '[]', 1, 8, *rev(9, 16)),
  ]


def test_forward_row_wins_and_other_placements_are_kept(tmp_path):
  # A9 inside A10 with one indel has six placements (indel2_brute_force agrees): the whole
  # query with one A missing from the entry, two exact 9-residue windows, and three
  # 8-residue windows the entry covers with one extra A. The whole-query one is the forward
  # search's alignment and is kept once, in its forward row; the other five are new. Every
  # valid placement is reported, as everywhere else in PEPMatch.
  df = search(tmp_path, {'T': 'A' * 9}, query=['A' * 10], max_indels=1)
  assert hits(df) == [
    ('T.1', 'A' * 9, 0, '[]', 1, 9, *rev(1, 9)),
    ('T.1', 'A' * 9, 0, '[]', 1, 9, *rev(2, 10)),
    ('T.1', 'A' * 9, 1, 'd: A[2,9]', 1, 9, 1, 10, 'forward'),
    ('T.1', 'A' * 9, 1, 'i: A[2,8]', 1, 9, *rev(1, 8)),
    ('T.1', 'A' * 9, 1, 'i: A[3,9]', 1, 9, *rev(2, 9)),
    ('T.1', 'A' * 9, 1, 'i: A[4,10]', 1, 9, *rev(3, 10)),
  ]
  # The forward row comes first, then the query's reverse rows.
  assert df['Direction'].to_list() == ['forward'] + ['reverse'] * 5


def test_entry_shorter_only_by_its_indel_stays_a_forward_row(tmp_path):
  target = QUERY[:7] + QUERY[8:]   # K8 missing: 15 residues, found by the forward search too
  df = search(tmp_path, {'T': target}, max_indels=1)
  assert hits(df) == [('T.1', target, 1, 'd: K[8]', 1, 15, *FWD)]


def test_entry_as_long_as_query_is_forward_only(tmp_path):
  assert hits(search(tmp_path, {'T': QUERY})) == [('T.1', QUERY, 0, '[]', 1, 16, *FWD)]


def test_query_inside_long_protein_is_unchanged(tmp_path):
  df = search(tmp_path, {'L': 'GGGG' + QUERY + 'GGGG'})
  assert hits(df) == [('L.1', QUERY, 0, '[]', 5, 20, *FWD)]


@pytest.mark.parametrize('target, kwargs', [
  ('WWWW' + QUERY[:6], {}),                 # overhang: neither sequence contains the other
  (QUERY[2:12] + 'W', {'max_indels': 1}),   # extra residue on the entry's end: an overhang of one
])
def test_overlap_that_is_not_containment_is_not_reported(tmp_path, target, kwargs):
  df = search(tmp_path, {'T': target}, **kwargs)
  assert df.height == 1 and df['Matched Sequence'][0] is None


def test_query_with_no_hits_keeps_one_miss_row(tmp_path):
  df = search(tmp_path, {'T': 'WWWWWWWW'})
  assert df.height == 1
  assert df.select('Query start', 'Query end', 'Direction').row(0) == (None, None, None)


def test_miss_row_replaced_by_short_target_hit(tmp_path):
  df = search(tmp_path, {'T': QUERY[2:12]})
  assert df.height == 1 and df['Matched Sequence'][0] == QUERY[2:12]


def test_duplicate_entries_each_get_a_row(tmp_path):
  df = search(tmp_path, {'T1': QUERY[2:12], 'T2': QUERY[2:12]})
  assert [h[0] for h in hits(df)] == ['T1.1', 'T2.1']


def test_duplicate_query_ids_keep_their_own_sequences(tmp_path):
  queries = tmp_path / 'queries.fasta'
  queries.write_text(f'>q\n{QUERY}\n>q\nGGGGGGGGWWWWWWWW\n')
  df = search(tmp_path, {'T': QUERY[2:12]}, query=str(queries))
  rows = df.select('Query ID', 'Query Sequence', 'Matched Sequence').rows()
  assert ('q', QUERY, QUERY[2:12]) in rows
  assert ('q', 'GGGGGGGGWWWWWWWW', None) in rows
  assert len(rows) == 2


def test_empty_and_one_residue_entries_keep_numbering(tmp_path):
  df = search(tmp_path, {'E0': '', 'E1': 'K', 'T': QUERY[2:12]})
  h = df.filter(pl.col('Matched Sequence').is_not_null())
  assert h.select('Protein ID', 'Gene', 'Protein Name').rows() == [('T.1', 'T', 'T protein')]


def test_sequence_version_off(tmp_path):
  df = search(tmp_path, {'T': QUERY[2:12]}, sequence_version=False)
  assert hits(df)[0][0] == 'T'


def test_discontinuous_epitope_hits_read_forward_with_no_query_positions(tmp_path):
  df = search(tmp_path, {'T': QUERY[2:12], 'L': 'GGGG' + QUERY + 'GGGG'}, query=[QUERY, 'K6, T7'])
  disc = df.filter(pl.col('Query Sequence') == 'K6, T7')
  assert disc.height >= 1
  assert disc.select('Query start', 'Query end', 'Direction').unique().rows() == [(None, None, 'forward')]
  assert ('T.1', QUERY[2:12]) in df.select('Protein ID', 'Matched Sequence').rows()


@pytest.mark.parametrize('fmt', ['csv', 'tsv', 'json', 'xlsx'])
def test_file_output_carries_query_start_and_end(tmp_path, fmt):
  fasta = write_entries(tmp_path / 'db.fasta', {'T': QUERY[2:12]})
  out = tmp_path / 'results'
  Matcher(query=[QUERY], proteome_file=str(fasta), preprocessed_files_path=str(tmp_path),
          output_format=fmt, output_name=str(out)).match()
  path = Path(f'{out}.{fmt}')
  assert path.exists()
  if fmt in ('csv', 'tsv', 'json'):   # no xlsx reader is installed
    df = pl.read_json(path) if fmt == 'json' else pl.read_csv(path, separator='\t' if fmt == 'tsv' else ',')
    assert df.select('Query start', 'Query end', 'Direction').row(0) == (3, 12, 'reverse')


@pytest.mark.parametrize('entries, query', [
  ({'L1': 'GGGG' + QUERY + 'GGGG', 'L2': 'WWWWWWWWWWWWWWWWWWWWWWWW'}, [QUERY]),   # every entry longer
  ({'S': QUERY[2:12]}, [QUERY[2:7], 'AKQRQ']),                                  # every query 5 aa or shorter
  ({'S': QUERY[2:12], 'T': QUERY[2:8]}, [QUERY[2:8]]),                          # no entry shorter than a query
])
def test_no_reverse_search_when_no_entry_is_short_enough(monkeypatch, tmp_path, capsys, entries, query):
  on = search(tmp_path, entries, query=query)
  assert_skipped(capsys.readouterr().out)
  plt.assert_frame_equal(on, forward_only(monkeypatch, tmp_path, entries, query=query))


def test_only_queries_longer_than_an_entry_are_indexed(monkeypatch, tmp_path):
  # A 6-residue query cannot hold a 9-residue entry, so it is left out of the queries index;
  # the hits still name the right queries around it.
  from pepmatch import matcher
  indexed = []
  real = matcher.rs_queries_index
  def spy(sequences, k, spill_path=None):
    indexed.append(list(sequences))
    return real(sequences, k, spill_path)
  monkeypatch.setattr(matcher, 'rs_queries_index', spy)
  queries = ['WWWWWW', QUERY, 'GGGGGG', 'SFVKSHFSRQLEE']
  df = search(tmp_path, {'N9': QUERY[3:12], 'X': 'CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC'}, query=queries)
  assert indexed == [[QUERY, 'SFVKSHFSRQLEE']]
  assert df['Query ID'].to_list() == ['1', '2', '3', '4']
  assert df['Matched Sequence'].to_list() == [None, QUERY[3:12], None, None]


def test_identical_neighbouring_queries_share_one_place_for_their_rows(tmp_path):
  # A FASTA can hold the same record twice in a row. Its two copies are one run: their
  # forward rows, then their reverse rows, and the next query's reverse row and a set-aside
  # query's miss row still follow in query order.
  q2 = 'GLSDGEWQQVLNVWGKVEAD'
  queries = tmp_path / 'q.fasta'
  queries.write_text(f'>q1\n{QUERY}\n>q1\n{QUERY}\n>q2\n{q2}\n>q3\nA\n>q1\n{QUERY}\n')
  df = search(tmp_path, {'L': 'WW' + QUERY + 'WW', 'S': QUERY[2:11], 'T': q2[2:11]}, query=str(queries))
  assert df.select('Query ID', 'Matched Sequence', 'Direction').rows() == [
    ('q1', QUERY, 'forward'), ('q1', QUERY, 'forward'),
    ('q1', QUERY[2:11], 'reverse'), ('q1', QUERY[2:11], 'reverse'),
    ('q2', q2[2:11], 'reverse'),
    ('q3', None, None),
    ('q1', QUERY, 'forward'), ('q1', QUERY[2:11], 'reverse'),
  ]


@pytest.mark.parametrize('kwargs', [{'max_mismatches': 2}, {'max_indels': 2}])
def test_entries_below_the_seed_guarantee_are_searched_with_a_warning(tmp_path, capsys, kwargs):
  # With two edits, 2-mer seeds guarantee recall only from 2 * (2 + 1) = 6 residues. As for
  # a short forward query, a 5-residue entry is still searched and the user warned: an exact
  # placement is always found, only some placements with edits may be missed.
  # (With two indels S6 also aligns to query 4-11 with QR missing from it, a second valid
  # placement, so only which entries are found is checked here.)
  df = search(tmp_path, {'F5': QUERY[3:8], 'S6': QUERY[3:9]}, **kwargs)
  assert {h[0] for h in hits(df)} == {'F5.1', 'S6.1'}
  out = capsys.readouterr().out
  assert 'complete recall is not guaranteed for proteome entries shorter than 6 residues (lengths: [5])' in out


def test_a_long_entry_is_searched_at_the_k_cap(tmp_path):
  # A 25-residue entry gets k_for(25, 0) = 5, the largest index k, like a 25-residue query.
  query = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV'
  target = query[5:30]
  df = search(tmp_path, {'T': target}, query=[query])
  assert hits(df) == [('T.1', target, 0, '[]', 1, 25, *rev(6, 30))]


def test_reverse_hits_land_on_the_right_queries_among_duplicates_and_set_asides(tmp_path):
  # Short queries left out of the queries index, set-aside ones, and a repeated query with a
  # repeated ID: each reverse hit still names its own query, in query order.
  queries = tmp_path / 'q.fasta'
  queries.write_text(f'>s\nWWWWWW\n>x\n\n>q\n{QUERY}\n>t\nGGGGG\n>q\n{QUERY}\n>q\nSFVKSHFSRQLEE\n')
  df = search(tmp_path, {'N9': QUERY[3:12], 'X': 'C' * 30}, query=str(queries))
  assert df.select('Query ID', 'Query Sequence', 'Matched Sequence', 'Query start', 'Query end').rows() == [
    ('s', 'WWWWWW', None, None, None), ('x', '', None, None, None), ('q', QUERY, QUERY[3:12], 4, 12),
    ('t', 'GGGGG', None, None, None), ('q', QUERY, QUERY[3:12], 4, 12), ('q', 'SFVKSHFSRQLEE', None, None, None)]


@pytest.mark.parametrize('kwargs', [{}, {'max_mismatches': 1}, {'max_indels': 1}])
@pytest.mark.parametrize('query', [
  [QUERY],                      # a reverse hit
  ['GGGGGGGGGG'],               # no hit at all
  ['K6, T7'],                   # epitopes only
  ['', 'A B'],                  # set-aside queries only
  [QUERY, 'GGGGGGGGGG', ''],    # a mix
])
def test_every_normal_search_has_query_positions_and_direction_after_index_end(tmp_path, kwargs, query):
  if 'max_indels' in kwargs and 'K6, T7' in query:
    pytest.skip('indels and epitopes are not searched together')
  df = search(tmp_path, {'T': QUERY[2:12], 'L': 'GGGG' + QUERY[:10] + 'GGGG'}, query=query, **kwargs)
  i = df.columns.index('Index end')
  assert df.columns[i + 1:i + 4] == ['Query start', 'Query end', 'Direction']
  assert [df.schema[c] for c in ('Query start', 'Query end', 'Direction')] == [pl.Int64, pl.Int64, pl.Utf8]
  hit = df['Matched Sequence'].is_not_null()
  assert set(df.filter(hit)['Direction']) <= {'forward', 'reverse'}
  rows = df.select('Query Sequence', 'Query start', 'Query end', 'Direction').rows()
  if QUERY in query:   # T lies inside it at 3 to 12
    assert (QUERY, 3, 12, 'reverse') in rows
  if 'K6, T7' in query:   # L reads K6 T7
    assert ('K6, T7', None, None, 'forward') in rows
  assert all(row == (None, None, None) for row in df.filter(~hit).select('Query start', 'Query end', 'Direction').rows())
  for q, start, end, direction in df.filter(hit).select('Query Sequence', 'Query start', 'Query end', 'Direction').rows():
    if q == 'K6, T7':   # separate positions, not a stretch of a sequence
      assert (start, end) == (None, None)
    elif direction == 'forward':   # the whole query
      assert (start, end) == (1, len(q))
    else:
      assert 1 <= start <= end <= len(q)


@pytest.mark.parametrize('kwargs', [{'best_match': True}, {'best_match': True, 'max_indels': 0},
                                    {'counts_only': True}, {'counts_only': True, 'max_indels': 1}])
def test_best_match_and_counts_have_no_direction_columns(tmp_path, kwargs):
  df = search(tmp_path, {'T': QUERY[2:12]}, query=[QUERY, 'K6, T7'], **kwargs)
  assert not {'Query start', 'Query end', 'Direction'} & set(df.columns)


def test_best_match_does_not_search_in_reverse(tmp_path, capsys):
  df = search(tmp_path, {'T': QUERY[2:12]}, best_match=True)
  assert not {'Query start', 'Query end', 'Direction'} & set(df.columns) and df['Mutation Type'].to_list() == ['no match']
  assert 'reverse' not in capsys.readouterr().out


def test_counts_count_reverse_hits(tmp_path, capsys):
  df = search(tmp_path, {'T': QUERY[2:12]}, counts_only=True)
  assert df.select('Mismatches', 'Count', 'Forward', 'Reverse').rows() == [(0, 1, 0, 1)]
  out = capsys.readouterr().out
  assert 'Counting in reverse: 1 entry of db (5+ aa, shorter than the longest query) inside the queries (k=5, max_mismatches=0)...' \
    in out
  # Its only hit is reverse: the query still counts as matched, and the hit as reverse.
  assert re.search(r'\nCount done in [\d.]+ s: 1 of 1 queries matched, 1 hit \(0 forward, 1 reverse\)\n', out)


def test_the_short_targets_option_is_gone(tmp_path):
  with pytest.raises(TypeError, match='short_targets'):
    search(tmp_path, {'T': QUERY[2:12]}, short_targets=True)


@pytest.mark.parametrize('query', [' ' + QUERY, QUERY + '\n', QUERY[:8] + ' ' + QUERY[8:]])
def test_a_query_with_whitespace_is_a_miss_and_never_indexed(tmp_path, query):
  # Queries with whitespace are set aside as misses before any search, so the queries index
  # (written through a FASTA reader that trims lines) never sees them and no span shifts.
  df = search(tmp_path, {'T': QUERY[2:12]}, query=[query, QUERY])
  miss = df.filter(pl.col('Query Sequence') == query)
  assert miss.height == 1
  assert miss['Matched Sequence'].is_null().all() and miss['Direction'].is_null().all()
  assert ('T.1', QUERY[2:12]) in [h[:2] for h in hits(df)]


INVARIANT_ENTRIES = {
  'L1': 'GGGG' + QUERY + 'GGGG',
  'L2': 'SHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ',
  'T1': QUERY[2:12],
  'T2': 'TAYIWAKQRQ',
  'T3': 'LEERLGLIEV',
  'T4': 'AKQRQ',
}
INVARIANT_QUERIES = [QUERY, 'RQLEERLGLIEVQAPI', 'GGGGGGGGGGGG', 'TAYIAKQRQISF']


@pytest.mark.parametrize('kwargs', [{}, {'max_mismatches': 1}, {'max_indels': 1}, {'max_indels': 2}])
def test_forward_rows_are_unchanged(monkeypatch, tmp_path, kwargs):
  off = forward_only(monkeypatch, tmp_path, INVARIANT_ENTRIES, query=INVARIANT_QUERIES, **kwargs)
  on = search(tmp_path, INVARIANT_ENTRIES, query=INVARIANT_QUERIES, **kwargs)
  hit = pl.col('Matched Sequence').is_not_null()

  # Forward hits are untouched.
  whole = pl.col('Direction') == 'forward'
  off_hits = off.filter(hit)
  assert off_hits.filter(~whole).height == 0
  assert (off_hits['Query start'] == 1).all()
  assert (off_hits['Query end'] == off_hits['Query Sequence'].str.len_chars()).all()
  forward = on.filter(hit & whole)
  plt.assert_frame_equal(forward.sort(forward.columns), off_hits.sort(off_hits.columns))

  # Each query's rows sit together, in query order, short-target rows after its forward rows.
  runs = on.select('Query Sequence', whole.fill_null(True).alias('whole')).rows()
  order = [q for i, (q, _) in enumerate(runs) if i == 0 or q != runs[i - 1][0]]
  assert order == [q for q in INVARIANT_QUERIES if q in order]
  for q in order:
    spans = [w for qq, w in runs if qq == q]
    assert spans == sorted(spans, reverse=True)   # whole-query (forward) rows first

  # Every added row is a whole entry, placed inside a longer query at its span.
  added = on.filter(hit & ~whole)
  assert added.height > 0
  assert (added['Direction'] == 'reverse').all()
  for q, m, start, end in added.select('Query Sequence', 'Matched Sequence', 'Query start', 'Query end').rows():
    assert 1 <= start <= end <= len(q)
    assert end - start + 1 == len(m) or kwargs.get('max_indels')   # mismatches keep the length
  assert (added['Index start'] == 1).all()
  assert (added['Index end'] == added['Matched Sequence'].str.len_chars()).all()
  assert (added['Matched Sequence'].str.len_chars() < added['Query Sequence'].str.len_chars()).all()

  # A query keeps its miss row unless the short-target search found it something.
  for qid, qseq in off.filter(~hit).select('Query ID', 'Query Sequence').rows():
    mine = on.filter((pl.col('Query ID') == qid) & (pl.col('Query Sequence') == qseq))
    assert mine.height == 1 or mine.filter(hit).height == mine.height

  # The output is the same on every run, row for row.
  plt.assert_frame_equal(search(tmp_path, INVARIANT_ENTRIES, query=INVARIANT_QUERIES, **kwargs), on)


def test_the_cli_searches_in_reverse_with_no_flag(tmp_path, monkeypatch):
  from pepmatch.shell import run_matcher
  fasta = write_entries(tmp_path / 'db.fasta', {'T': QUERY[2:12]})
  queries = tmp_path / 'queries.txt'
  queries.write_text(QUERY + '\n')
  out = tmp_path / 'cli'
  monkeypatch.setattr('sys.argv', ['pepmatch-match', '-q', str(queries), '-p', str(fasta),
                                   '-P', str(tmp_path), '-o', str(out)])
  run_matcher()
  assert pl.read_csv(f'{out}.csv').select('Query start', 'Query end', 'Direction').rows() == [(3, 12, 'reverse')]
  monkeypatch.setattr('sys.argv', ['pepmatch-match', '-q', str(queries), '-p', str(fasta), '-s'])
  with pytest.raises(SystemExit):   # -s is gone
    run_matcher()


def test_hits_too_short_to_mean_much_are_flagged(tmp_path, capsys):
  # A 5-residue entry one mismatch off shares 4 residues and sits inside many queries by
  # chance; a 9-residue one does not.
  search(tmp_path, {'M5': 'W' + QUERY[3:7], 'N9': QUERY[3:12]}, max_mismatches=1)
  out = capsys.readouterr().out
  assert '1 short-target hit(s) share fewer than 5 residues with their query (entry lengths: [5])' in out


@pytest.mark.parametrize('counts_only', [False, True])
def test_a_hit_folded_into_a_forward_row_is_not_warned_about(tmp_path, capsys, counts_only):
  # ACDEG lies in ACDEFG with F missing: that spans the whole query, so it is the forward hit.
  df = search(tmp_path, {'E': 'ACDEG'}, query=['ACDEFG'], max_indels=1, counts_only=counts_only)
  if counts_only:
    assert df.select('Count', 'Forward', 'Reverse').rows() == [(1, 1, 0)]
  else:
    assert df['Direction'].to_list() == ['forward']
  assert 'share fewer than' not in capsys.readouterr().out


@pytest.mark.parametrize('kwargs, entry, query', [
  ({'max_indels': 2}, 'ACDEFGéHIKLMN', 'ACDEFGHIKLMNPQ'),
  ({'max_mismatches': 2}, 'ACDEFé', 'ACDEFGHIKLM'),
])
def test_counts_measure_a_non_ascii_entry_in_characters_as_the_search_does(tmp_path, capsys, kwargs, entry, query):
  # Entries are picked, and queries filtered, by the entries' byte lengths (this one is a byte
  # longer than it has residues; a separate ticket): a longer query and a 5-residue entry make
  # sure both are searched. The hit itself must be measured in characters either way.
  queries, entries = [query, 'M' * 18], {'E': entry, 'F': 'YYYYY'}
  rows = search(tmp_path, entries, query=queries, **kwargs)
  search_out = capsys.readouterr().out
  counts = search(tmp_path, entries, query=queries, counts_only=True, **kwargs)
  counts_out = capsys.readouterr().out
  assert counts['Reverse'].to_list()[0] == rows.filter(pl.col('Direction') == 'reverse').height == 1
  warning = [line for line in search_out.splitlines() if 'share fewer than' in line]
  assert warning == [line for line in counts_out.splitlines() if 'share fewer than' in line]


def test_edits_count_against_the_residues_shared(tmp_path, capsys):
  # Six residues with two mismatches leave four in common: flagged. Exact, the same entry is not.
  entry = QUERY[3:9]
  mutated = 'W' + entry[1:5] + 'W'
  search(tmp_path, {'M6': mutated}, max_mismatches=2)
  assert 'entry lengths: [6]' in capsys.readouterr().out
  search(tmp_path, {'E6': entry})
  assert 'share fewer than' not in capsys.readouterr().out


@pytest.mark.parametrize('kwargs', [{'max_mismatches': 1}, {'max_indels': 1}, {'max_mismatches': 1, 'counts_only': True}])
def test_queries_indexes_built_at_once_or_in_turn_give_the_same_rows(monkeypatch, tmp_path, kwargs):
  # With 1 edit the entries below fall in four k groups (5 aa: k=2, 6-7: k=3, 8-9: k=4, 10+: k=5).
  # A small query set builds the groups' queries indexes at the same time, on pool threads; past
  # CONCURRENT_QUERY_INDEX_MAX_OCCURRENCES they are built one after another, on the calling
  # thread. Both must give the same rows.
  import threading
  from pepmatch import matcher
  built_on = []
  real = matcher.rs_queries_index
  def spy(sequences, k, spill_path=None):
    built_on.append((k, threading.current_thread() is threading.main_thread()))
    return real(sequences, k, spill_path)
  monkeypatch.setattr(matcher, 'rs_queries_index', spy)
  entries = {'A': QUERY[2:7], 'B': QUERY[3:9], 'C': QUERY[1:9], 'E': QUERY[4:14], 'L': 'WW' + QUERY + 'WW'}
  queries = [QUERY, QUERY[1:15], 'GG' + QUERY, 'GGGGGGGGGGGG']

  at_once = search(tmp_path, entries, query=queries, **kwargs)
  assert sorted(built_on) == [(2, False), (3, False), (4, False), (5, False)]
  built_on.clear()
  monkeypatch.setattr(matcher, 'CONCURRENT_QUERY_INDEX_MAX_OCCURRENCES', 0)
  in_turn = search(tmp_path, entries, query=queries, **kwargs)
  assert built_on == [(2, True), (3, True), (4, True), (5, True)]
  reverse = at_once['Reverse'].sum() if 'Reverse' in at_once.columns else (at_once['Direction'] == 'reverse').sum()
  assert reverse > 0
  plt.assert_frame_equal(at_once, in_turn)


@pytest.mark.parametrize('concurrent', [True, False])
def test_spilled_queries_indexes_give_the_same_rows_and_leave_no_files(monkeypatch, tmp_path, concurrent):
  # A queries index past the sorting build's size is written to a temporary folder and mapped
  # from there (forced here with sort_limit=0). The rows must not change, and the folder must
  # be gone once the search returns.
  import os
  from pepmatch import matcher
  entries = {'A': QUERY[2:7], 'B': QUERY[3:9], 'C': QUERY[1:9], 'E': QUERY[4:14]}
  queries = [QUERY, QUERY[1:15], 'GG' + QUERY]
  in_memory = search(tmp_path, entries, query=queries, max_mismatches=1)
  spilled = []
  real = matcher.rs_queries_index
  def spill(sequences, k, spill_path=None):
    index = real(sequences, k, spill_path, sort_limit=0)
    spilled.append((spill_path, os.path.isfile(spill_path)))
    return index
  monkeypatch.setattr(matcher, 'rs_queries_index', spill)
  if not concurrent:
    monkeypatch.setattr(matcher, 'CONCURRENT_QUERY_INDEX_MAX_OCCURRENCES', 0)
  plt.assert_frame_equal(search(tmp_path, entries, query=queries, max_mismatches=1), in_memory)
  assert len(spilled) == 4 and all(written for _, written in spilled)
  assert not any(os.path.exists(os.path.dirname(path)) for path, _ in spilled)
