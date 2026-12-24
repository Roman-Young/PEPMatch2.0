"""Every query is searched at its own k, the largest its length allows for the edit budget,
whatever else is in the batch. These tests pin the rule, that a mixed batch returns exactly
what its queries return alone and in the order given, and that best match's budgets keep
the recall guarantee."""
import itertools
import random

import polars as pl
import polars.testing as plt
import pytest
from pepmatch import Matcher
from pepmatch.benchmarker import Benchmarker
from pepmatch.best_match import best_match_budgets
from pepmatch.preprocessor import k_for

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'


def test_k_is_the_largest_that_keeps_edits_plus_one_disjoint_seeds():
  assert [k_for(9, e) for e in range(5)] == [5, 4, 3, 2, 2]
  assert [k_for(15, e) for e in range(5)] == [5, 5, 5, 3, 3]
  assert k_for(40, 0) == k_for(40, 1) == k_for(40, 7) == 5     # capped at the largest search index
  assert k_for(3, 2) == 2                        # floored at the smallest index
  for length in range(2, 60):
    for edits in range(6):
      k = k_for(length, edits)
      assert 2 <= k <= 5
      if length >= 2 * (edits + 1):
        assert length // k >= edits + 1          # the pigeonhole guarantee


def test_best_match_budgets_cover_every_budget_under_the_guarantee():
  for length in range(2, 40):
    budgets = best_match_budgets(length)
    assert budgets == sorted(set(budgets)) and budgets[-1] == length
    guaranteed = [m for m in budgets if length >= 2 * (m + 1)]
    previous = -1
    for m in guaranteed:
      # one k serves every budget skipped since the last round, so none is searched worse
      assert {k_for(length, skipped) for skipped in range(previous + 1, m + 1)} == {k_for(length, m)}
      previous = m
    # past the guarantee nothing is skipped
    assert budgets[len(guaranteed):] == list(range(previous + 1, length + 1))


def test_a_best_match_round_adds_at_most_three_mismatch_levels():
  # A long peptide's seeds guarantee many mismatches at once; searching them all in the
  # first round is far more work than finding the closest match needs.
  assert best_match_budgets(40)[:4] == [2, 5, 7, 9]       # 5-mers to 7, then 4-mers
  assert best_match_budgets(15)[:3] == [2, 4, 6]          # 5-mers, 3-mers, 2-mers: one round each
  assert best_match_budgets(9)[:4] == [0, 1, 2, 3]
  for length in range(2, 80):
    budgets = [-1] + best_match_budgets(length)
    assert all(later - earlier <= 3 for earlier, later in zip(budgets, budgets[1:]))
    assert 0 <= budgets[1] <= 2


def corpus(seed):
  rng = random.Random(seed)
  proteins = [''.join(rng.choice(AMINO_ACIDS) for _ in range(rng.randint(40, 90))) for _ in range(12)]
  queries = []
  for _ in range(30):
    length = rng.randint(6, 24)
    source = rng.choice(proteins)
    start = rng.randrange(len(source) - length + 1)
    window = list(source[start:start + length])
    for position in rng.sample(range(length), rng.randint(0, 2)):
      window[position] = rng.choice(AMINO_ACIDS)
    queries.append(''.join(window))
  queries += [''.join(rng.choice(AMINO_ACIDS) for _ in range(rng.randint(6, 24))) for _ in range(4)]
  return proteins, queries


def write_proteome(tmp_path, proteins):
  path = tmp_path / 'proteome.fasta'
  path.write_text(''.join(f'>p{i + 1}\n{seq}\n' for i, seq in enumerate(proteins)))
  return path


def search(fasta, tmp_path, queries, **mode):
  return Matcher(query=queries, proteome_file=str(fasta), preprocessed_files_path=str(tmp_path), **mode).match()


MODES = [dict(), dict(max_mismatches=1), dict(max_mismatches=2), dict(max_indels=1), dict(max_indels=2)]


@pytest.mark.parametrize('mode', MODES)
def test_a_mixed_batch_returns_what_each_query_returns_alone(tmp_path, mode):
  # Each query's rows, and their order, depend only on that query; the batch is those
  # rows in the order the queries were given.
  proteins, queries = corpus(1)
  fasta = write_proteome(tmp_path, proteins)
  batch = search(fasta, tmp_path, queries, **mode)
  alone = []
  for i, query in enumerate(queries):
    frame = search(fasta, tmp_path, [query], **mode)
    alone.append(frame.with_columns(pl.lit(str(i + 1)).alias('Query ID')))
  expected = pl.concat(alone, how='vertical_relaxed')
  text = ['Matched Sequence', 'Indel Positions'] if 'max_indels' in mode else []
  plt.assert_frame_equal(batch, expected.with_columns(pl.col(text).cast(pl.Utf8)) if text else expected)
  assert batch['Matched Sequence'].is_not_null().sum() > 10


@pytest.mark.parametrize('mode', [dict(), dict(max_mismatches=2)])
def test_counts_of_a_mixed_batch_are_each_query_counted_alone(tmp_path, mode):
  proteins, queries = corpus(2)
  fasta = write_proteome(tmp_path, proteins)
  batch = search(fasta, tmp_path, queries, counts_only=True, **mode)
  alone = [search(fasta, tmp_path, [q], counts_only=True, **mode).with_columns(pl.lit(str(i + 1)).alias('Query ID'))
           for i, q in enumerate(queries)]
  plt.assert_frame_equal(batch, pl.concat(alone))
  assert batch.height >= 8


def test_each_length_is_searched_at_its_own_k(tmp_path, capsys):
  proteins, _ = corpus(3)
  fasta = write_proteome(tmp_path, proteins)
  queries = [proteins[0][:8], proteins[1][:15], proteins[2][:8], proteins[3][:24]]
  capsys.readouterr()
  df = search(fasta, tmp_path, queries, max_mismatches=1)
  out = capsys.readouterr().out
  assert 'Searching 2 peptides against proteome (k=4,' in out     # the two 8-mers: 8 // 2
  assert 'Searching 2 peptides against proteome (k=5,' in out     # the 15-mer and the 24-mer, capped
  assert sorted(p.name for p in tmp_path.glob('*.pepidx')) == ['proteome_4mers.pepidx', 'proteome_5mers.pepidx']
  assert df.filter(pl.col('Mismatches') == 0)['Query Sequence'].unique(maintain_order=True).to_list() == queries


def test_a_short_query_does_not_change_how_a_long_one_is_searched(tmp_path, capsys):
  proteins, _ = corpus(4)
  fasta = write_proteome(tmp_path, proteins)
  long_query = proteins[0][5:25]
  search(fasta, tmp_path, [long_query], max_mismatches=1)
  capsys.readouterr()
  search(fasta, tmp_path, [long_query, 'ACDE'], max_mismatches=1)
  out = capsys.readouterr().out
  assert '(k=5,' in out and '(k=2,' in out


def test_only_queries_too_short_for_two_mer_seeds_lose_the_guarantee(tmp_path, capsys):
  proteins, _ = corpus(5)
  fasta = write_proteome(tmp_path, proteins)
  search(fasta, tmp_path, [proteins[0][:6], proteins[0][:20]], max_mismatches=2)
  assert 'not guaranteed' not in capsys.readouterr().out      # 6 = 2 * (2 + 1)
  search(fasta, tmp_path, [proteins[0][:5], proteins[0][:20]], max_mismatches=2)
  assert 'shorter than 6 residues (lengths: [5])' in capsys.readouterr().out


def test_best_match_of_mixed_lengths_finds_each_peptides_fewest_mismatches(tmp_path):
  proteins, queries = corpus(6)
  fasta = write_proteome(tmp_path, proteins)
  df = search(fasta, tmp_path, queries, best_match=True)
  assert df['Query Sequence'].to_list() == queries     # one row each, in the order given
  for query, found in zip(queries, df['Mutations']):
    fewest = min(
      sum(a != b for a, b in zip(query, protein[i:i + len(query)]))
      for protein in proteins for i in range(len(protein) - len(query) + 1)
    )
    if len(query) >= 2 * (fewest + 1):     # within the recall guarantee the best is always found
      assert found == fewest, query
    else:
      assert found is None or found >= fewest, query


@pytest.mark.parametrize('max_mismatches', [0, 2, -1])   # -1 is the benchmark parameters' best match
def test_the_benchmark_hook_builds_every_index_its_search_reads(tmp_path, monkeypatch, capsys, max_mismatches):
  # Index builds are timed apart from the search, so none may be left for the search to do,
  # including for lengths the benchmark parameters do not list.
  proteins, queries = corpus(7)
  fasta = write_proteome(tmp_path, proteins)
  query_file = tmp_path / 'queries.txt'
  query_file.write_text('\n'.join(queries) + '\n')
  monkeypatch.chdir(tmp_path)
  bench = Benchmarker('test', query_file, fasta, lengths=[9], max_mismatches=max_mismatches, method_parameters={})
  bench.preprocess_proteome()
  capsys.readouterr()
  assert len(bench.search()) >= len(queries)
  assert 'building...' not in capsys.readouterr().out


# ---------------------------------------------------------------------------
# One engine call for every k: each peptide goes to the index of its own k
# ---------------------------------------------------------------------------

def test_the_engine_searches_each_peptide_against_its_slots_index_and_keeps_query_order(tmp_path):
  from pepmatch import Preprocessor
  from pepmatch._rs import rs_match, rs_match_counts, rs_indel_match
  proteins, _ = corpus(4)
  fasta = write_proteome(tmp_path, proteins)
  pre = Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path))
  paths = [pre.index_path(k) for k in (2, 5)]
  for k in (2, 5):
    pre.preprocess(k)
  peptides = [('a', proteins[0][:12]), ('b', proteins[1][:3]), ('a', proteins[2][5:17]), ('c', 'WWWWWWWWWWWW')]
  slots = [1, 0, 1, 1]
  cols, row_slots = rs_match(paths, peptides, 0, slots)
  # rows come back peptide by peptide, in the order given, duplicate IDs and all
  assert [q for q, _ in itertools.groupby(zip(cols[0], cols[1]))] == peptides
  assert [s for s, _ in itertools.groupby(row_slots)] == [1, 0, 1]
  # each slot's rows are exactly what that index alone returns for that peptide
  for slot, path in enumerate(paths):
    mine = [p for p, s in zip(peptides, slots) if s == slot]
    alone = rs_match([path], mine, 0)[0]
    assert [tuple(c[i] for c in cols) for i, s in enumerate(row_slots) if s == slot] == list(zip(*alone))
  assert list(rs_match([paths[1]], peptides[:1], 0)[1]) == [0]   # no slots: every peptide to the first index
  qid, qseq, mm, count = rs_match_counts(paths, peptides, 1, slots)
  # one row per mismatch level with a hit, peptide by peptide in the order given; c hits
  # nothing, so its one row has no level and Count 0
  assert [q for q, _ in itertools.groupby(zip(qid, qseq))] == peptides
  assert (mm[-1], count[-1]) == (None, 0) and None not in mm[:-1]
  assert len(rs_indel_match(paths, peptides, 1, slots)) == 2


@pytest.mark.parametrize('slots, problem', [([0, 1], '2 slots for 1 peptides'), ([2], 'slot 2 but only 2 index')])
def test_the_engine_refuses_slots_that_name_no_index(tmp_path, slots, problem):
  from pepmatch import Preprocessor
  from pepmatch._rs import rs_match
  proteins, _ = corpus(5)
  fasta = write_proteome(tmp_path, proteins)
  pre = Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path))
  for k in (2, 3):
    pre.preprocess(k)
  with pytest.raises(ValueError, match=problem):
    rs_match([pre.index_path(2), pre.index_path(3)], [('a', proteins[0][:8])], 0, slots)
  with pytest.raises(ValueError, match='no index'):
    rs_match([], [('a', proteins[0][:8])], 0)


def test_a_mixed_batch_labels_each_row_from_the_index_that_found_it(tmp_path):
  # Protein numbers are each index's own FASTA ordinals. The k=4 index is built while Alpha is
  # protein 1, then the FASTA is reordered and the k=5 index built with Beta first. The 8-mer
  # (k=4) and the 15-mer (k=5) both lie only in Alpha, so neither may be labeled Beta.
  alpha, beta = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ', 'WWDDWWDDWWDDHHCCHHCCHHCCMMNNMMNN'
  fasta = tmp_path / 'proteome.fasta'
  records = {'alpha': f'>sp|PA0001|A_HUMAN Alpha OS=Homo sapiens OX=9606 GN=AAA PE=1 SV=1\n{alpha}\n',
             'beta': f'>sp|PB0001|B_HUMAN Beta OS=Homo sapiens OX=9606 GN=BBB PE=1 SV=1\n{beta}\n'}
  from pepmatch import Preprocessor
  fasta.write_text(records['alpha'] + records['beta'])
  Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path)).preprocess(4)
  fasta.write_text(records['beta'] + records['alpha'])
  # Without its source record the stale k=4 index is kept: same protein count and length.
  (tmp_path / 'proteome_4mers.pepidx.source').unlink()
  df = search(fasta, tmp_path, [alpha[:8], alpha[10:25]], max_mismatches=1)
  hits = df.filter(pl.col('Mismatches') == 0)
  assert hits['Query Sequence'].to_list() == [alpha[:8], alpha[10:25]]
  assert set(hits['Protein ID']) == {'PA0001.1'} and set(hits['Gene']) == {'AAA'}


@pytest.mark.parametrize('max_mismatches', [1, 2])
def test_mismatch_rows_follow_the_full_seeding_not_the_seeds_looked_up(tmp_path, max_mismatches):
  # Each peptide's rows are ordered by the first seed of the full seeding the hit holds
  # exactly, then by position, so they do not depend on which (rarest) seeds were looked up.
  proteins, queries = corpus(6)
  # Copies with substitutions every few residues, so a query hits several proteins, each
  # through a different seed.
  rng = random.Random(6)
  copies = []
  for protein in proteins * 2:
    residues = list(protein)
    for i in range(rng.randrange(4), len(residues), 5):
      residues[i] = rng.choice(AMINO_ACIDS)
    copies.append(''.join(residues))
  fasta = write_proteome(tmp_path, copies + proteins)
  df = search(fasta, tmp_path, queries, max_mismatches=max_mismatches).filter(pl.col('Matched Sequence').is_not_null())
  protein_number = {f'p{i + 1}': i + 1 for i in range(len(copies) + len(proteins))}
  checked = 0
  for (query,), rows in df.group_by('Query Sequence', maintain_order=True):
    k = k_for(len(query), max_mismatches)
    step = k if len(query) % k == 0 else 1
    seeds = range(0, len(query) - k + 1, step)
    def key(row):
      matched = row['Matched Sequence']
      first = 0 if matched == query else next(i for i in seeds if matched[i:i + k] == query[i:i + k])
      return (first, protein_number[row['Protein ID'].split('.')[0]], row['Index start'])
    listed = list(rows.iter_rows(named=True))
    assert listed == sorted(listed, key=key)
    checked += len(listed) > 1
  assert checked > 3


def test_best_match_checks_each_index_once(tmp_path, monkeypatch):
  import pepmatch.preprocessor as preprocessor_module
  proteins, queries = corpus(7)
  fasta = write_proteome(tmp_path, proteins)
  calls = []
  # Every check goes through index_state: up front for the first round's indexes
  # (prepare_indexes), and through ready_index for a later round's.
  real_state = preprocessor_module.index_state
  monkeypatch.setattr(preprocessor_module, 'index_state', lambda fasta, path, k: calls.append(k) or real_state(fasta, path, k))
  search(fasta, tmp_path, queries, best_match=True)
  assert sorted(calls) == sorted(set(calls)) and len(calls) > 1


def test_counts_say_where_an_unsearchable_query_went(tmp_path, capsys):
  proteins, _ = corpus(8)
  fasta = write_proteome(tmp_path, proteins)
  df = search(fasta, tmp_path, [proteins[0][:9], 'AB CD'], counts_only=True)
  assert 'cannot be searched and are counted as 0' in capsys.readouterr().out
  assert df.filter(pl.col('Query Sequence') == 'AB CD').select('Mismatches', 'Count').rows() == [(None, 0)]


def test_a_search_creates_a_missing_index_folder(tmp_path):
  proteins, _ = corpus(9)
  fasta = write_proteome(tmp_path, proteins)
  df = Matcher(query=[proteins[0][:9]], proteome_file=str(fasta),
               preprocessed_files_path=str(tmp_path / 'new' / 'indexes')).match()
  assert df['Matched Sequence'].is_not_null().any()
