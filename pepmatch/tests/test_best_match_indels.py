import random

import polars as pl
import pytest

from pepmatch import Matcher
from pepmatch.matcher import best_match_budgets, best_match_rounds, check_search_options, index_ks, _indel_placements

# Best match counts an indel the same as a mismatch and reports the fewest edits of either
# kind: exact, then 1 edit (a mismatch search and an indel search), then 2 edits (both), then
# 3, 4, ... mismatches only. -m and -i are ceilings, "uncapped until capped":
#
#   call            mismatches   indels
#   -b              no cap       up to 2
#   -b -m 2         up to 2      up to 2
#   -b -i 1         no cap       up to 1
#   -b -m 0         off          up to 2
#   -b -i 0         no cap       off
#   -b -m 0 -i 0    off          off (exact only)
#
# No match mixes the two kinds. A tie between a mismatch row and an indel row goes through the
# same tie-breakers, then to the mismatch.

BASE = 'MKTAYIAKQRQISF'
TARGET = 'GGGG' + BASE + 'VKSHFGGGG'
DELETION = 'MKTAYIWAKQRQISF'      # the protein lacks the W: 1 deletion
INSERTION = 'MKTAYAKQRQISF'       # the protein has an extra I: 1 insertion
TWO_DELETIONS = 'MKTAYIWWAKQRQISF'


def header(i, gene, db='sp', pe=1):
  return f'>{db}|P{i:05d}|X_HUMAN Protein {i} OS=Homo sapiens OX=9606 GN={gene} PE={pe} SV=1'


@pytest.fixture
def fasta(tmp_path):
  path = tmp_path / 'p.fasta'
  path.write_text(f'{header(1, "A")}\n{TARGET}\n{header(2, "B")}\nWWWWWWWWWWWWWWWWWWWWWWWW\n')
  return path


def best(fasta, tmp_path, query, **kwargs):
  return Matcher(query=query, proteome_file=str(fasta), preprocessed_files_path=str(tmp_path),
                 best_match=True, **kwargs).match()


@pytest.mark.parametrize('mismatch_cap, indel_cap, expected', [
  (None, None, [(0, None), (1, 1), (2, 2), *[(b, None) for b in best_match_budgets(15) if b > 2]]),
  (2, None, [(0, None), (1, 1), (2, 2)]),
  (None, 1, [(0, None), (1, 1), (2, None), *[(b, None) for b in best_match_budgets(15) if b > 2]]),
  (0, None, [(0, None), (None, 1), (None, 2)]),
  (None, 0, [(b, None) for b in best_match_budgets(15)]),      # the mismatch ladder alone
  (0, 0, [(0, None)]),                                          # exact only
  (1, 5, [(0, None), (1, 1), (None, 2)]),                       # indels stop at 2
])
def test_the_rounds_follow_the_ceiling_table(mismatch_cap, indel_cap, expected):
  assert best_match_rounds(15, mismatch_cap, indel_cap) == expected


def test_a_short_peptide_never_gets_more_mismatches_than_residues():
  assert best_match_rounds(1) == [(0, None), (1, 1), (None, 2)]


def test_the_indexes_follow_the_rounds():
  assert index_ks([15], best_match=True, mismatch_cap=0) == [5]       # 15 // 3 = 5 at 2 indels
  assert index_ks([9], best_match=True, mismatch_cap=0) == [3, 4, 5]  # 9 // 2 = 4, 9 // 3 = 3
  assert index_ks([9], best_match=True, mismatch_cap=0, indel_cap=0) == [5]


def test_check_search_options_takes_both_ceilings_with_best_match():
  check_search_options(2, 1, best_match=True)
  with pytest.raises(ValueError, match='mutually exclusive'):
    check_search_options(2, 1)


def test_a_deletion_beats_mismatches(fasta, tmp_path):
  row = best(fasta, tmp_path, [DELETION]).row(0, named=True)
  assert (row['Matched Sequence'], row['Mutations'], row['Mutation Type'], row['Mutated Positions']) == \
    (BASE, 1, 'deletion', 'd: W[7]')
  assert (row['Index start'], row['Index end']) == (5, 18)


def test_an_insertion_is_reported_as_one(fasta, tmp_path):
  row = best(fasta, tmp_path, [INSERTION]).row(0, named=True)
  assert (row['Matched Sequence'], row['Mutations'], row['Mutation Type'], row['Mutated Positions']) == \
    (BASE, 1, 'insertion', 'i: I[6]')


def test_two_deletions(fasta, tmp_path):
  row = best(fasta, tmp_path, [TWO_DELETIONS]).row(0, named=True)
  assert (row['Mutations'], row['Mutation Type'], row['Matched Sequence']) == (2, 'deletion', BASE)


def test_indels_off_falls_back_to_mismatches(fasta, tmp_path):
  row = best(fasta, tmp_path, [DELETION], max_indels=0).row(0, named=True)
  assert row['Mutation Type'] == 'mismatch' and row['Mutations'] > 1


def test_an_indel_ceiling_below_the_indels_needed(fasta, tmp_path):
  assert best(fasta, tmp_path, [TWO_DELETIONS], max_indels=1, max_mismatches=2)['Mutation Type'].to_list() == ['no match']
  row = best(fasta, tmp_path, [TWO_DELETIONS], max_indels=1).row(0, named=True)
  assert row['Mutation Type'] == 'mismatch'   # mismatches uncapped


def test_mismatches_off_is_exact_or_indels(fasta, tmp_path):
  df = best(fasta, tmp_path, [BASE, DELETION, 'MKTAYIAKQRQISW'], max_mismatches=0)
  assert df['Mutation Type'].to_list() == ['exact', 'deletion', 'no match']


def test_both_off_is_exact_only(fasta, tmp_path):
  df = best(fasta, tmp_path, [BASE, DELETION], max_mismatches=0, max_indels=0)
  assert df['Mutation Type'].to_list() == ['exact', 'no match']


def test_a_mismatch_and_an_indel_tied_on_everything_go_to_the_mismatch(tmp_path):
  # BASE is one mismatch from protein 1 and one deletion from protein 2; both are reviewed,
  # canonical, first for their gene, PE 1, not fragments.
  path = tmp_path / 'tie.fasta'
  path.write_text(f'{header(1, "A")}\nGGGGMKTAYIAKQRQIWFGGGG\n{header(2, "B")}\nGGGGMKTAYIKQRQISFGGGG\n')
  row = best(path, tmp_path, [BASE]).row(0, named=True)
  assert (row['Protein ID'], row['Mutation Type'], row['Mutated Positions']) == ('P00001.1', 'mismatch', '[13]')


def test_the_tie_breakers_apply_across_kinds(tmp_path):
  # The same tie, but the mismatch is in an unreviewed entry: gene priority and SwissProt
  # favour the deletion.
  path = tmp_path / 'tie.fasta'
  path.write_text(f'{header(1, "A", db="tr")}\nGGGGMKTAYIAKQRQIWFGGGG\n{header(2, "B")}\nGGGGMKTAYIKQRQISFGGGG\n')
  row = best(path, tmp_path, [BASE]).row(0, named=True)
  assert (row['Protein ID'], row['Mutation Type'], row['Mutated Positions']) == ('P00002.1', 'deletion', 'd: A[7]')


def test_fewer_mismatches_beat_more_indels(tmp_path):
  # One mismatch in protein 1, two deletions in protein 2 (reviewed, so it would win a tie).
  path = tmp_path / 'p.fasta'
  path.write_text(f'{header(1, "A", db="tr")}\nGGGGMKTAYIAKQRQIWFGGGG\n{header(2, "B")}\nGGGGMKTAYKQRQISFGGGG\n')
  row = best(path, tmp_path, [BASE]).row(0, named=True)
  assert (row['Protein ID'], row['Mutations'], row['Mutation Type']) == ('P00001.1', 1, 'mismatch')


@pytest.mark.parametrize('kwargs, line', [
  ({'max_mismatches': 1}, '1 query had no match within 1 mismatch / 2 indels: 1\n'),
  ({'max_mismatches': 0}, '1 query had no match within 2 indels: 1\n'),
  ({'max_mismatches': 0, 'max_indels': 1}, '1 query had no match within 1 indel: 1\n'),
  ({'max_mismatches': 2, 'max_indels': 1}, '1 query had no match within 2 mismatches / 1 indel: 1\n'),
  ({'max_mismatches': 0, 'max_indels': 0}, '1 query had no exact match: 1\n'),
])
def test_the_no_match_line_names_both_ceilings(fasta, tmp_path, capsys, kwargs, line):
  best(fasta, tmp_path, ['MKTEYIEKQRWISF'], **kwargs)   # 3 mismatches from BASE, no indel
  assert line in capsys.readouterr().out


def test_the_uncapped_no_match_line(fasta, tmp_path, capsys):
  best(fasta, tmp_path, ['M' * 40])
  assert "1 query had no match (searched up to the query's length in mismatches / 2 indels): 1\n" in capsys.readouterr().out


@pytest.mark.parametrize('kwargs, mode', [
  ({}, 'best match (fewest edits: any number of mismatches or up to 2 indels)'),
  ({'max_mismatches': 2}, 'best match (fewest edits: up to 2 mismatches or up to 2 indels)'),
  ({'max_indels': 1}, 'best match (fewest edits: any number of mismatches or up to 1 indel)'),
  ({'max_mismatches': 0}, 'best match (fewest edits: up to 2 indels)'),
  ({'max_mismatches': 1, 'max_indels': 1}, 'best match (fewest edits: up to 1 mismatch or up to 1 indel)'),
  ({'max_indels': 0}, 'best match (fewest mismatches)'),
  ({'max_mismatches': 0, 'max_indels': 0}, 'best match (exact only)'),
])
def test_the_queries_line_names_both_ceilings(fasta, tmp_path, capsys, kwargs, mode):
  best(fasta, tmp_path, [BASE], **kwargs)
  assert f'Queries:  1 peptide (14 aa), {mode}\n' in capsys.readouterr().out


def test_each_search_line_says_which_kind_it_is(fasta, tmp_path, capsys):
  best(fasta, tmp_path, [DELETION])
  out = capsys.readouterr().out
  assert 'Searching 1 peptides against p (k=5, max_mismatches=1)...' in out
  assert 'Searching 1 peptides against p (k=5, max_indels=1)...' in out


def test_epitopes_and_set_aside_queries_with_an_indel_ceiling(fasta, tmp_path):
  # Epitopes are searched at -m as before (here exact), not on the ladder, so -i does not
  # stop them; a set-aside query is a no-match row.
  df = best(fasta, tmp_path, [DELETION, 'M5, K6, T7', 'AB CD'], max_indels=1)
  by_query = {r['Query Sequence']: r for r in df.iter_rows(named=True)}
  assert by_query[DELETION]['Mutation Type'] == 'deletion'
  assert by_query['M5, K6, T7']['Mutation Type'] == 'exact'
  assert by_query['AB CD']['Mutation Type'] == 'no match'


def test_a_written_file_holds_indel_rows(fasta, tmp_path):
  name = str(tmp_path / 'out')
  best(fasta, tmp_path, [BASE, DELETION, INSERTION], output_format='csv', output_name=name)
  written = pl.read_csv(f'{name}.csv')
  assert written['Mutation Type'].to_list() == ['exact', 'deletion', 'insertion']
  assert written['Mutated Positions'].to_list() == ['[]', 'd: W[7]', 'i: I[6]']


# --- against brute force --------------------------------------------------------------------

AA = 'ACDEFGHIKLMNPQRSTVWY'


def fewest_mismatches(query, proteins):
  L = len(query)
  return min(sum(a != b for a, b in zip(query, p[i:i + L]))
             for p in proteins for i in range(len(p) - L + 1))


def fewest_indels(query, proteins):
  """1 or 2 if some window is that many deletions or insertions (never mixed) away, else None.
  The search bars terminal deletions and boundary insertions, so a window starts and ends
  with the query's own end residues."""
  L = len(query)
  for e in (1, 2):
    for p in proteins:
      for width in (L - e, L + e):
        for i in range(len(p) - width + 1):
          w = p[i:i + width]
          if w[0] == query[0] and w[-1] == query[-1] and _indel_placements(query, w):
            return e
  return None


def make_query(rng, proteins):
  p = rng.choice(proteins)
  L = rng.randint(10, 18)
  s = rng.randrange(1, len(p) - L - 3)
  q = list(p[s:s + L])
  kind = rng.choice(['subs', 'subs', 'deletions', 'insertions', 'mixed'])
  if kind in ('subs', 'mixed'):
    for i in rng.sample(range(L), rng.randint(0, 3)):
      q[i] = rng.choice(AA)
  if kind in ('deletions', 'mixed'):    # extra residues in the query: deletions from it
    for _ in range(rng.randint(1, 2)):
      q.insert(rng.randint(2, len(q) - 2), rng.choice(AA))
  if kind == 'insertions':              # residues missing from the query: insertions
    for _ in range(rng.randint(1, 2)):
      del q[rng.randint(2, len(q) - 3)]
  return ''.join(q)


@pytest.mark.parametrize('seed', range(3))
def test_best_match_finds_the_fewest_edits_of_either_kind(tmp_path, seed):
  rng = random.Random(seed)
  proteins = [''.join(rng.choice(AA) for _ in range(rng.randint(60, 150))) for _ in range(40)]
  path = tmp_path / 'r.fasta'
  path.write_text(''.join(f'{header(i, f"G{i}")}\n{p}\n' for i, p in enumerate(proteins)))
  queries = [make_query(rng, proteins) for _ in range(120)]
  truth = [(fewest_mismatches(q, proteins), fewest_indels(q, proteins)) for q in queries]
  for mismatch_cap, indel_cap in [(None, None), (2, None), (None, 1), (0, None), (None, 0), (1, 1), (0, 0)]:
    df = best(path, tmp_path, queries, max_mismatches=mismatch_cap, max_indels=indel_cap)
    assert df['Query Sequence'].to_list() == queries
    indel_ceiling = 2 if indel_cap is None else indel_cap
    for (mm, indels), row in zip(truth, df.iter_rows(named=True)):
      q = row['Query Sequence']
      if mismatch_cap is None and mm > len(q) // 2 - 1 and (indels is None or indels > indel_ceiling):
        continue   # past the recall guarantee: a mismatch match may be missed by design
      candidates = [mm] if mismatch_cap is None or mm <= mismatch_cap else []
      if indels is not None and indels <= indel_ceiling:
        candidates.append(indels)
      expected = min(candidates) if candidates else None
      assert row['Mutations'] == expected, (q, mismatch_cap, indel_cap, mm, indels, row)
      m = row['Matched Sequence']
      if row['Mutation Type'] == 'mismatch':
        assert len(m) == len(q) and sum(a != b for a, b in zip(q, m)) == expected
      elif row['Mutation Type'] in ('insertion', 'deletion'):
        assert abs(len(m) - len(q)) == expected and _indel_placements(q, m)
        assert (row['Mutation Type'] == 'deletion') == (len(m) < len(q))
      else:
        assert row['Mutation Type'] == ('exact' if expected == 0 else 'no match')
