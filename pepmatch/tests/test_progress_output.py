import re
import time

import pytest

import pepmatch.preprocessor as preprocessor_module
from pepmatch import Matcher, Preprocessor
from pepmatch.preprocessor import elapsed

# With no k to choose, a terminal run says what it is doing: the queries and proteome it
# read, which indexes the search needs and which it has to build, how long each build and the
# search took, and where the results went.
ALPHA = 'GGGGMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQGGGG'
BETA = 'WWWWMKTAYIAKQRQISFVKSHFWWWWW'


@pytest.fixture
def fasta(tmp_path):
  path = tmp_path / 'p.fasta'
  path.write_text(f'>sp|P1|P1 A OS=Test OX=1 GN=A PE=1 SV=1\n{ALPHA}\n'
                  f'>sp|P2|P2 B OS=Test OX=1 GN=B PE=1 SV=1\n{BETA}\n')
  return path


def search(fasta, tmp_path, query, **kwargs):
  return Matcher(query=query, proteome_file=str(fasta), preprocessed_files_path=str(tmp_path), **kwargs).match()


def test_a_first_search_reports_queries_proteome_index_builds_and_results(fasta, tmp_path, capsys):
  # An 8-mer and a 9-mer at 1 mismatch are both searched at k = 4; only the first is in the proteome.
  search(fasta, tmp_path, ['MKTAYIAK', 'CCCCCCCCC'], max_mismatches=1)
  out = capsys.readouterr().out
  assert 'Queries:  2 peptides (8-9 aa), up to 1 mismatch\n' in out
  assert f'Proteome: p ({fasta}), 2 proteins, {len(ALPHA) + len(BETA)} residues\n' in out
  assert 'Indexes:  need k=4; found none; building k=4\n' in out
  assert re.search(r'\n  k=4 \(1 of 1\): building\.\.\. done in [\d.]+ s\n', out)
  assert re.search(r'\nSearch done in [\d.]+ s: 1 of 2 queries matched, 2 hits \(2 forward, 0 reverse\)\n', out)
  # the order a reader follows
  assert out.index('Queries:') < out.index('Proteome:') < out.index('Indexes:') < out.index('Search done')


def test_a_later_search_finds_its_indexes_and_builds_none(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['MKTAYIAK'], max_mismatches=1)
  capsys.readouterr()
  search(fasta, tmp_path, ['MKTAYIAK'], max_mismatches=1)
  out = capsys.readouterr().out
  assert 'Indexes:  need k=4; found all\n' in out
  assert 'building' not in out


def test_only_the_missing_indexes_are_built(fasta, tmp_path, capsys):
  Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path)).preprocess(4)
  capsys.readouterr()
  # 8 // 2 = 4 for the 8-mer, 25 // 2 capped at 5 for the 25-mer
  search(fasta, tmp_path, ['MKTAYIAK', ALPHA[4:29]], max_mismatches=1)
  out = capsys.readouterr().out
  assert 'Queries:  2 peptides (8-25 aa), up to 1 mismatch\n' in out
  assert 'Indexes:  need k=4,5; found k=4; building k=5\n' in out
  assert '  k=5 (1 of 1): building...' in out


def test_a_changed_fasta_says_why_its_index_is_rebuilt(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['MKTAYIAKQ'])
  fasta.write_text(f'>sp|P3|P3 C OS=Test OX=1 GN=C PE=1 SV=1\n{BETA}\n')
  capsys.readouterr()
  search(fasta, tmp_path, ['MKTAYIAKQ'])
  out = capsys.readouterr().out
  assert 'Indexes:  need k=5; found none; building k=5\n' in out
  assert f'  k=5 (1 of 1): {fasta} changed since it was built, rebuilding... done in' in out


@pytest.mark.parametrize('kwargs, mode', [
  ({}, 'exact'),
  ({'max_mismatches': 2}, 'up to 2 mismatches'),
  ({'max_indels': 1}, 'up to 1 indel'),
  ({'max_indels': 2}, 'up to 2 indels'),
  ({'best_match': True}, 'best match (fewest edits: any number of mismatches or up to 2 indels)'),
  ({'best_match': True, 'max_indels': 0}, 'best match (fewest mismatches)'),
  ({'counts_only': True, 'max_mismatches': 1}, 'counts up to 1 mismatch'),
  ({'counts_only': True, 'max_indels': 2}, 'counts up to 2 indels'),
])
def test_the_queries_line_names_the_search(fasta, tmp_path, capsys, kwargs, mode):
  search(fasta, tmp_path, ['MKTAYIAKQRQI'], **kwargs)
  assert f'Queries:  1 peptide (12 aa), {mode}\n' in capsys.readouterr().out


def test_counts_report_the_hits_counted(fasta, tmp_path, capsys):
  # MKTAYIAKQRQISFVKSHF is in both proteins
  search(fasta, tmp_path, ['MKTAYIAKQRQISFVKSHF', 'CCCCCCCCCCCC'], counts_only=True)
  out = capsys.readouterr().out
  assert 'Queries:  2 peptides (12-19 aa), counts up to 0 mismatches\n' in out
  assert re.search(r'\nCount done in [\d.]+ s: 1 of 2 queries matched, 2 hits \(2 forward, 0 reverse\)\n', out)


def test_set_aside_and_discontinuous_queries_are_counted(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['MKTAYIAKQ', 'M5, K6, T7', 'AB CD'])
  out = capsys.readouterr().out
  assert 'Queries:  1 peptide (9 aa), 1 discontinuous epitope, 1 set aside, exact\n' in out
  assert re.search(r'Search done in [\d.]+ s: 2 of 3 queries matched', out)


def test_a_written_result_says_where_it_went(fasta, tmp_path, capsys):
  name = str(tmp_path / 'out')
  search(fasta, tmp_path, ['MKTAYIAKQ'], output_format='tsv', output_name=name)
  assert f'Saved to {name}.tsv\n' in capsys.readouterr().out


def test_preprocessing_reports_the_proteome_and_each_build(fasta, tmp_path, capsys):
  Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path)).preprocess(4)
  capsys.readouterr()
  Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path)).preprocess()
  out = capsys.readouterr().out
  assert f'Proteome: p ({fasta}), 2 proteins, {len(ALPHA) + len(BETA)} residues\n' in out
  assert 'Indexes:  need k=2,3,4,5; found k=4; building k=2,3,5\n' in out
  for i, k in enumerate([2, 3, 5], 1):
    assert re.search(rf'\n  k={k} \({i} of 3\): building\.\.\. done in [\d.]+ s\n', out)


def test_best_match_builds_only_what_its_first_round_needs(fasta, tmp_path, capsys):
  # A 9-mer's first budget is 0 at k = 5; it matches there, so no other index is built.
  search(fasta, tmp_path, ['MKTAYIAKQ'], best_match=True)
  out = capsys.readouterr().out
  assert 'Indexes:  round 1 needs k=5; found none; building k=5\n' in out
  assert sorted(p.name for p in tmp_path.glob('*.pepidx')) == ['p_5mers.pepidx']


def test_a_later_best_match_round_builds_its_index_when_it_gets_there(fasta, tmp_path, capsys):
  # No C in the proteome: the 9-mer goes past round 1, and each smaller k is built on the way.
  search(fasta, tmp_path, ['CCCCCCCCC'], best_match=True)
  out = capsys.readouterr().out
  assert re.search(r'\n  k=[234]: building\.\.\. done in [\d.]+ s\n', out)


def test_counts_neither_builds_for_nor_counts_epitopes(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['MKTAYIAKQ', 'M5, K6, T7'], counts_only=True)
  out = capsys.readouterr().out
  assert 'Queries:  1 peptide (9 aa), 1 discontinuous epitope (not counted), counts up to 0 mismatches\n' in out
  assert 'Indexes:  need k=5; found none; building k=5\n' in out
  assert re.search(r'\nCount done in [\d.]+ s: 1 of 1 queries matched, 2 hits \(2 forward, 0 reverse\)\n', out)


@pytest.mark.parametrize('kwargs, hits', [({}, r'4 hits \(4 forward, 0 reverse\)'), ({'best_match': True}, '2 hits'),
                                           ({'counts_only': True}, r'4 hits \(4 forward, 0 reverse\)')])
def test_repeated_queries_are_counted_once_per_position(fasta, tmp_path, capsys, kwargs, hits):
  # Two records with the same ID and sequence are two queries, as the table shows them.
  queries = tmp_path / 'q.fasta'
  queries.write_text('>a\nMKTAYIAKQ\n>a\nMKTAYIAKQ\n>b\nCCCCCCCCC\n')
  search(fasta, tmp_path, str(queries), **kwargs)
  out = capsys.readouterr().out
  assert re.search(rf' done in [\d.]+ s: 2 of 3 queries matched, {hits}\n', out)


@pytest.mark.parametrize('seconds, text', [(95.2, '1 min 35 s'), (119.6, '2 min 0 s'), (179.7, '3 min 0 s')])
def test_elapsed_rounds_to_whole_seconds_before_splitting_minutes(seconds, text):
  assert elapsed(time.perf_counter() - seconds) == text


def test_a_missing_fasta_fails_before_any_build_is_announced(tmp_path, capsys):
  with pytest.raises(FileNotFoundError):
    search(tmp_path / 'nope.fasta', tmp_path, ['MKTAYIAKQ'])
  assert 'building' not in capsys.readouterr().out


def test_no_fasta_is_read_when_no_index_is_needed(fasta, tmp_path, capsys, monkeypatch):
  def unexpected(_):
    raise AssertionError('the FASTA was read')
  monkeypatch.setattr(preprocessor_module, '_fasta_counts', unexpected)
  search(fasta, tmp_path, ['AB CD'])
  assert 'Indexes:  none needed\n' in capsys.readouterr().out


def test_search_time_leaves_out_indexes_built_between_best_match_rounds(fasta, tmp_path, capsys, monkeypatch):
  real_build = preprocessor_module.build_index
  def slow_build(fasta, k, path):
    time.sleep(0.4)
    real_build(fasta, k, path)
  monkeypatch.setattr(preprocessor_module, 'build_index', slow_build)
  search(fasta, tmp_path, ['CCCCCCCCC'], best_match=True)   # builds k = 4, 3, 2 between rounds
  out = capsys.readouterr().out
  assert len(re.findall(r'\n  k=\d: building', out)) >= 2
  assert float(re.search(r'\nSearch done in ([\d.]+) s', out).group(1)) < 0.4


def test_a_count_with_nothing_countable_says_so(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['M5, K6, T7'], counts_only=True)
  assert re.search(r'\nCount done in [\d.]+ s: no linear peptides to count\n', capsys.readouterr().out)


def test_a_second_match_on_the_same_matcher_reports_its_own_time(fasta, tmp_path, capsys, monkeypatch):
  real_build = preprocessor_module.build_index
  def slow_build(fasta, k, path):
    time.sleep(0.3)
    real_build(fasta, k, path)
  monkeypatch.setattr(preprocessor_module, 'build_index', slow_build)
  matcher = Matcher(query=['CCCCCCCCC'], proteome_file=str(fasta), preprocessed_files_path=str(tmp_path), best_match=True)
  matcher.match()
  matcher.match()   # nothing left to build: its search time must not subtract the first run's builds
  times = [float(t) for t in re.findall(r'\nSearch done in (-?[\d.]+) s', capsys.readouterr().out)]
  assert len(times) == 2 and min(times) >= 0


def test_a_one_protein_proteome_says_protein(tmp_path, capsys):
  path = tmp_path / 'one.fasta'
  path.write_text(f'>sp|P1|P1 A OS=Test OX=1 GN=A PE=1 SV=1\n{ALPHA}\n')
  search(path, tmp_path, ['MKTAYIAK'])
  assert f'Proteome: one ({path}), 1 protein, {len(ALPHA)} residues\n' in capsys.readouterr().out


# One terminal test per mode: everything a run prints after its proteome and index lines, in
# order. Two short entries (KTAYIAKQ inside the first query, SRQLEER inside the last) give the
# reverse search something to find; the third query is in no protein.
QUERIES = ['MKTAYIAKQRQISF', 'LSRVGDGTQDNLSGAEKA', 'CCCCCCCCCC', 'SRQLEERLGLIE']
SHORT = '>sp|P3|P3 C OS=Test OX=1 GN=C PE=1 SV=1\nKTAYIAKQ\n>sp|P4|P4 D OS=Test OX=1 GN=D PE=1 SV=1\nSRQLEER\n'
REVERSE = 'in reverse: 2 entries of p (5+ aa, shorter than the longest query) inside the queries'
ROUNDS = [
  'Searching 4 peptides against p (k=5, max_mismatches=0)...',
  '  -> round 1: 3 of 4 matched, 1 left',
  'Searching 1 peptide against p (k=5, max_mismatches=1)...',
  'Searching 1 peptide against p (k=5, max_indels=1)...',
  '  -> round 2: 0 of 1 matched, 1 left',
  'Searching 1 peptide against p (k=3, max_mismatches=2)...',
  'Searching 1 peptide against p (k=3, max_indels=2)...',
]


def lineup(out):
  """The lines a run prints after Proteome / Indexes and the builds, times masked."""
  lines = [line for line in out.splitlines() if not line.startswith(('Proteome:', 'Indexes:', '  k='))]
  return [re.sub(r'done in [\d.]+ s', 'done in T', line) for line in lines]


@pytest.mark.parametrize('kwargs, queries, expected', [
  ({}, QUERIES, [
    'Queries:  4 peptides (10-18 aa), exact',
    'Searching 4 peptides against p (k=5, max_mismatches=0)...',
    f'Searching {REVERSE} (k=5, max_mismatches=0)...',   # k = length // 1, capped at 5
    'Search done in T: 3 of 4 queries matched, 6 hits (4 forward, 2 reverse)',
  ]),
  ({'max_mismatches': 1}, QUERIES, [
    'Queries:  4 peptides (10-18 aa), up to 1 mismatch',
    'Searching 4 peptides against p (k=5, max_mismatches=1)...',
    f'Searching {REVERSE} (k=3,4, max_mismatches=1)...',
    'Search done in T: 3 of 4 queries matched, 6 hits (4 forward, 2 reverse)',
  ]),
  ({'max_indels': 1}, QUERIES, [
    'Queries:  4 peptides (10-18 aa), up to 1 indel',
    'Searching 4 peptides against p (k=5, max_indels=1)...',
    f'Searching {REVERSE} (k=3,4, max_indels=1)...',
    'Search done in T: 3 of 4 queries matched, 6 hits (4 forward, 2 reverse)',
  ]),
  ({'max_mismatches': 1}, QUERIES + ['M5, K6, T7', 'W99, K100'], [
    'Queries:  4 peptides (10-18 aa), 2 discontinuous epitopes, up to 1 mismatch',
    'Searching 4 peptides against p (k=5, max_mismatches=1)...',
    f'Searching {REVERSE} (k=3,4, max_mismatches=1)...',
    'Searching 2 discontinuous epitopes against p (max_mismatches=1)...',
    'Search done in T: 4 of 6 queries matched, 8 hits (6 forward, 2 reverse)',
  ]),
  ({'counts_only': True, 'max_mismatches': 1}, QUERIES, [
    'Queries:  4 peptides (10-18 aa), counts up to 1 mismatch',
    'Counting 4 peptides against p (k=5, max_mismatches=1)...',
    f'Counting {REVERSE} (k=3,4, max_mismatches=1)...',
    'Count done in T: 3 of 4 queries matched, 6 hits (4 forward, 2 reverse)',
  ]),
  ({'counts_only': True, 'max_indels': 1}, QUERIES, [
    'Queries:  4 peptides (10-18 aa), counts up to 1 indel',
    'Counting 4 peptides against p (k=5, max_indels=1)...',
    f'Counting {REVERSE} (k=3,4, max_indels=1)...',
    'Count done in T: 3 of 4 queries matched, 6 hits (4 forward, 2 reverse)',
  ]),
  ({'best_match': True, 'max_mismatches': 2}, QUERIES + ['M5, K6, A7'], [
    'Queries:  4 peptides (10-18 aa), 1 discontinuous epitope, best match (fewest edits: up to 2 mismatches or up to 2 indels)',
    *ROUNDS,
    '  -> round 3: 0 of 1 matched, 1 ended with no match, 0 left',
    '1 query had no match within 2 mismatches / 2 indels: 3',   # the peptides' line before the epitopes'
    'Searching 1 discontinuous epitope against p (fewest mismatches, up to 2)...',
    'Search done in T: 4 of 5 queries matched, 4 hits',
  ]),
], ids=['exact', 'mismatches', 'indels', 'epitopes', 'counts', 'counts-indels', 'best-match'])
def test_each_mode_prints_its_lineup(tmp_path, capsys, kwargs, queries, expected):
  fasta = tmp_path / 'p.fasta'
  fasta.write_text(f'>sp|P1|P1 A OS=Test OX=1 GN=A PE=1 SV=1\n{ALPHA}\n>sp|P2|P2 B OS=Test OX=1 GN=B PE=1 SV=1\n{BETA}\n'
                   + SHORT)
  search(fasta, tmp_path, queries, **kwargs)
  assert lineup(capsys.readouterr().out) == expected


def test_a_reverse_search_with_nothing_to_search_says_so(fasta, tmp_path, capsys):
  # No entry of 5+ aa is shorter than the 18-mer: the reverse search is skipped, out loud.
  search(fasta, tmp_path, QUERIES)
  assert lineup(capsys.readouterr().out) == [
    'Queries:  4 peptides (10-18 aa), exact',
    'Searching 4 peptides against p (k=5, max_mismatches=0)...',
    'Reverse search skipped: p has no entry of 5-17 aa (5+ aa, shorter than the longest query)',
    'Search done in T: 3 of 4 queries matched, 4 hits (4 forward, 0 reverse)',
  ]


def test_uncapped_best_match_says_how_its_epitopes_are_searched(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['M5, K6, T7', 'W99, K100'], best_match=True)
  assert lineup(capsys.readouterr().out) == [
    'Queries:  2 discontinuous epitopes, best match (fewest mismatches)',
    'Searching 2 discontinuous epitopes against p (fewest mismatches)...',
    '1 discontinuous epitope had no match (no protein reaches all its positions): 2',   # IDs are positions
    'Search done in T: 1 of 2 queries matched, 1 hit',
  ]
  search(fasta, tmp_path, ['M5, K6, T7'], best_match=True, max_mismatches=0)
  assert 'Searching 1 discontinuous epitope against p (exact only)...' in capsys.readouterr().out


def test_each_round_counts_only_the_peptides_whose_rounds_end_there(tmp_path, capsys):
  # The 15-mer's ceiling ends its rounds at round 2, the 6-mer's at round 5: each round says
  # only its own.
  fasta = tmp_path / 'p.fasta'
  fasta.write_text(f'>sp|P1|P1 A OS=Test OX=1 GN=A PE=1 SV=1\n{ALPHA}\n>sp|P2|P2 B OS=Test OX=1 GN=B PE=1 SV=1\n{BETA}\n')
  search(fasta, tmp_path, ['CCCCCC', 'CCCCCCCCCCCCCCC', 'MKTAYIAKQ'], best_match=True, max_mismatches=4, max_indels=0)
  rounds = [line for line in lineup(capsys.readouterr().out) if line.startswith('  -> ')]
  assert rounds == [
    '  -> round 1: 1 of 3 matched, 2 left',
    '  -> round 2: 0 of 2 matched, 1 ended with no match, 1 left',
    '  -> round 3: 0 of 1 matched, 1 left',
    '  -> round 4: 0 of 1 matched, 1 left',
    '  -> round 5: 0 of 1 matched, 1 ended with no match, 0 left',
  ]


def test_queries_too_short_to_hold_an_entry_say_so(fasta, tmp_path, capsys):
  search(fasta, tmp_path, ['MKTAY', 'KTAYI'])
  assert 'Reverse search skipped: the longest query is 5 aa, and an entry must be 5+ aa and shorter than it\n' \
    in capsys.readouterr().out


def test_no_forward_reverse_split_without_linear_queries(fasta, tmp_path, capsys):
  # Nothing was searched in reverse, so the done line does not split the hits.
  search(fasta, tmp_path, ['M5, K6, T7', 'W99, K100'])
  assert re.search(r'\nSearch done in [\d.]+ s: 1 of 2 queries matched, 2 hits\n', capsys.readouterr().out)


def test_a_count_of_set_aside_epitopes_only_has_nothing_to_count(fasta, tmp_path, capsys):
  # An epitope with a bad position is set aside, and counts never count epitopes either way.
  search(fasta, tmp_path, ['M0, K1'], counts_only=True)
  assert re.search(r'\nCount done in [\d.]+ s: no linear peptides to count\n', capsys.readouterr().out)
