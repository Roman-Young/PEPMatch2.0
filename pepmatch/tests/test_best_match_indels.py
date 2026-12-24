import random
from itertools import combinations

import polars as pl
import pytest

from pepmatch import Matcher
from indel_reference import _indel_placements
from pepmatch.best_match import best_match_budgets, best_match_rounds
from pepmatch.matcher import check_search_options, index_ks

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


def test_the_full_tie_goes_to_the_mismatch_even_when_the_indel_comes_first(tmp_path):
  # The mirror of the test above: the deletion is in protein 1, so protein order alone would
  # pick it.
  path = tmp_path / 'tie.fasta'
  path.write_text(f'{header(1, "B")}\nGGGGMKTAYIKQRQISFGGGG\n{header(2, "A")}\nGGGGMKTAYIAKQRQIWFGGGG\n')
  row = best(path, tmp_path, [BASE]).row(0, named=True)
  assert (row['Protein ID'], row['Mutation Type'], row['Mutated Positions']) == ('P00002.1', 'mismatch', '[13]')


def test_a_full_tie_between_indel_rows_does_not_depend_on_unrelated_proteins(tmp_path):
  # A deletion in protein 1 and an insertion in protein 2 tie on everything. Indel rows came
  # out in seed order, and the seeds are the rarest tiles, so proteins that never match the
  # query could change which row won. Now the first protein wins either way.
  query = 'MKTAYIWAKQRQISF'
  pair = f'{header(1, "A")}\nGGGGMKTAYIAKQRQISFGGGG\n{header(2, "B")}\nCCCCMKTAYIWAKQRQIGSFCCCC\n'
  rows = []
  for extra in (0, 4):
    path = tmp_path / f'p{extra}.fasta'
    path.write_text(pair + ''.join(f'{header(3 + i, f"H{i}")}\nHHHHIWAKQHHHH\n' for i in range(extra)))
    row = best(path, tmp_path / f'idx{extra}', [query]).row(0, named=True)
    rows.append((row['Protein ID'], row['Mutation Type'], row['Mutated Positions']))
  assert rows == [('P00001.1', 'deletion', 'd: W[7]')] * 2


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
  assert 'Searching 1 peptide against p (k=5, max_mismatches=1)...' in out
  assert 'Searching 1 peptide against p (k=5, max_indels=1)...' in out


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


# An oracle that shares no code with the search: it enumerates every window of every protein,
# with its own interior-indel check, over short and long queries and proteins whose headers
# vary on every tie-breaker, and checks the reported row against the fewest edits and the
# whole tie chain. A full tie between indel rows goes to the first protein, then the leftmost
# window; which of fully tied mismatch rows wins is not checked here (see test_per_length_k).

def random_proteome(rng, alphabet, n=25):
  proteins, genes_seen = [], set()
  for i in range(n):
    db, isoform = rng.choice(['sp', 'sp', 'tr']), rng.random() < 0.2
    pid = f'P{i:05d}' + ('-2' if isoform else '')
    gene, pe, fragment = rng.choice([f'G{g}' for g in range(10)] + ['']), rng.randint(1, 5), rng.random() < 0.2
    name = f'Protein {i}' + (' (Fragment)' if fragment else '')
    priority = db == 'sp' and not isoform and gene != '' and gene not in genes_seen
    if priority:
      genes_seen.add(gene)
    proteins.append(dict(
      seq=''.join(rng.choice(alphabet) for _ in range(rng.randint(25, 80))), pid=pid,
      header=f'>{db}|{pid}|X{i}_HUMAN {name} OS=Homo sapiens OX=9606{f" GN={gene}" if gene else ""} PE={pe} SV=1',
      chain=(-priority, -(not isoform), -(db == 'sp'), pe, -(not fragment))))
  return proteins


def interior_edit(longer, shorter):
  """True if removing len(longer) - len(shorter) interior residues of `longer` gives `shorter`."""
  return any(''.join(c for i, c in enumerate(longer) if i not in drop) == shorter
             for drop in map(set, combinations(range(1, len(longer) - 1), len(longer) - len(shorter))))


def every_hit(query, proteins):
  """(edits, kind, protein, start, window), kind 0 for mismatches (any count), 1 for indels (1-2)."""
  L, hits = len(query), []
  for n, protein in enumerate(proteins):
    seq = protein['seq']
    hits += [(sum(a != b for a, b in zip(query, seq[i:i + L])), 0, n, i, seq[i:i + L]) for i in range(len(seq) - L + 1)]
    for e in (1, 2):
      for width in (L - e, L + e):
        for i in range(len(seq) - width + 1) if width > 1 else ():
          window = seq[i:i + width]
          if window[0] == query[0] and window[-1] == query[-1] and (
              interior_edit(query, window) if width < L else interior_edit(window, query)):
            hits.append((e, 1, n, i, window))
  return hits


def oracle_queries(rng, proteins, alphabet, n=80):
  queries = []
  for _ in range(n):
    if rng.random() < 0.25:
      queries.append(''.join(rng.choice(alphabet) for _ in range(rng.randint(2, 8))))
      continue
    seq = rng.choice(proteins)['seq']
    L = rng.randint(6, 16)
    s = rng.randrange(len(seq) - L)
    q = list(seq[s:s + L])
    kind = rng.choice(['subs', 'deletions', 'insertions', 'mixed', 'none'])
    if kind in ('subs', 'mixed'):
      for i in rng.sample(range(L), rng.randint(1, 3)):
        q[i] = rng.choice(alphabet)
    if kind in ('deletions', 'mixed'):
      for _ in range(rng.randint(1, 2)):
        q.insert(rng.randint(1, len(q) - 1), rng.choice(alphabet))
    if kind == 'insertions':
      for _ in range(rng.randint(1, 2)):
        del q[rng.randint(1, len(q) - 2)]
    queries.append(''.join(q))
  return queries + queries[:3]   # repeats


# The 4-letter alphabet is what makes fully tied indel rows; seeds 1 and 7 each give several.
@pytest.mark.parametrize('seed, alphabet', [(0, 'ACDEFGHIKLMNPQRSTVWY'), (1, 'ACDG'), (2, 'ACDEFGHIKLMNPQRSTVWY'),
                                            (7, 'ACDG')])
def test_best_match_against_an_independent_oracle(tmp_path, seed, alphabet):
  rng = random.Random(seed)
  proteins = random_proteome(rng, alphabet)
  path = tmp_path / 'r.fasta'
  path.write_text(''.join(f"{p['header']}\n{p['seq']}\n" for p in proteins))
  queries = oracle_queries(rng, proteins, alphabet)
  hits = {q: every_hit(q, proteins) for q in set(queries)}
  pid_number = {p['pid']: n for n, p in enumerate(proteins)}

  def rank(hit):   # edits, the chain, mismatch first
    return (hit[0], *proteins[hit[2]]['chain'], hit[1])

  for mismatch_cap, indel_cap in [(None, None), (0, None), (None, 0), (1, 1), (0, 1), (2, 2)]:
    df = best(path, tmp_path, queries, max_mismatches=mismatch_cap, max_indels=indel_cap, sequence_version=False)
    assert df['Query Sequence'].to_list() == queries
    indel_ceiling = 2 if indel_cap is None else indel_cap
    for q, row in zip(queries, df.iter_rows(named=True)):
      allowed = sorted((h for h in hits[q] if (h[1] == 0 and (mismatch_cap is None or h[0] <= mismatch_cap))
                        or (h[1] == 1 and h[0] <= indel_ceiling)), key=rank)
      context = (q, mismatch_cap, indel_cap, row)
      if row['Mutation Type'] == 'no match':
        assert not allowed or allowed[0][0] > len(q) // 2 - 1, context   # missed only past the guarantee
        continue
      kind = int(row['Mutation Type'] in ('insertion', 'deletion'))
      got = (row['Mutations'], kind, pid_number[row['Protein ID']], row['Index start'] - 1, row['Matched Sequence'])
      assert got in allowed, context   # a real hit, within the ceilings
      if allowed[0][0] > len(q) // 2 - 1:
        continue   # past the guarantee a closer match may be missed by design
      assert rank(got) == rank(allowed[0]), (context, allowed[0])
      if kind:   # a full tie between indel rows: the first protein, then the leftmost window
        assert got == min(h for h in allowed if rank(h) == rank(got)), context
        assert row['Mutation Type'] == ('deletion' if len(got[4]) < len(q) else 'insertion'), context
      else:
        assert row['Mutation Type'] == ('exact' if got[0] == 0 else 'mismatch'), context


@pytest.mark.parametrize('max_indels', [1, 2])
def test_plain_indel_rows_are_listed_by_protein_then_position(tmp_path, max_indels):
  # Not by seed: the seeds are the rarest tiles, so their order follows the proteome's counts.
  # Protein IDs here are P00000.. in FASTA order, so sorting by ID is sorting by protein.
  rng = random.Random(5)
  proteins = random_proteome(rng, 'ACDG')
  path = tmp_path / 'r.fasta'
  path.write_text(''.join(f"{p['header']}\n{p['seq']}\n" for p in proteins))
  queries = oracle_queries(rng, proteins, 'ACDG')
  df = Matcher(query=queries, proteome_file=str(path), preprocessed_files_path=str(tmp_path),
               max_indels=max_indels, sequence_version=False).match().filter(pl.col('Matched Sequence').is_not_null())
  assert df.height > len(queries)   # several hits per query to order
  keys = df.select('Query ID', pl.col('Protein ID').str.slice(0, 6), 'Index start', 'Index end')
  assert keys.equals(keys.sort(pl.col('Query ID').cast(pl.Int64), 'Protein ID', 'Index start', 'Index end', maintain_order=True))
