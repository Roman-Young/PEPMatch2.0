import random

import pytest

from pepmatch import Matcher

# Discontinuous epitopes in best match follow the same rules as linear queries, with
# mismatches only (their positions are fixed, so indels never apply): one row each, the fewest
# mismatches up to -m (uncapped: up to every residue), the usual tie-breakers, a no-match row
# when nothing is in range, named in the same no-match line as the linear queries.

# Positions 5-7 read MKT in protein 1, MKA in protein 2, MKT in protein 3 (unreviewed).
P1 = 'GGGGMKTAYIAKQRQISFGGGG'
P2 = 'GGGGMKAAYIAKQRQISFGGGG'
P3 = 'GGGGMKTAYIAKQRQISFGGGG'


def header(i, gene, db='sp', pe=1):
  return f'>{db}|P{i:05d}|X_HUMAN Protein {i} OS=Homo sapiens OX=9606 GN={gene} PE={pe} SV=1'


@pytest.fixture
def fasta(tmp_path):
  path = tmp_path / 'p.fasta'
  path.write_text(f'{header(1, "A", db="tr")}\n{P1}\n{header(2, "B")}\n{P2}\n{header(3, "C")}\n{P3}\n')
  return path


def best(fasta, tmp_path, query, **kwargs):
  return Matcher(query=query, proteome_file=str(fasta), preprocessed_files_path=str(tmp_path),
                 best_match=True, **kwargs).match()


def test_an_epitope_gets_one_row_the_best_by_the_tie_breakers(fasta, tmp_path):
  # Exact in proteins 1 and 3; protein 3 is reviewed, so it wins the tie.
  df = best(fasta, tmp_path, ['M5, K6, T7'])
  assert df.height == 1
  row = df.row(0, named=True)
  assert (row['Protein ID'], row['Mutations'], row['Mutation Type'], row['Mutated Positions']) == \
    ('P00003.1', 0, 'exact', '[]')


def test_fewest_mismatches_win_over_the_tie_breakers(fasta, tmp_path):
  # One mismatch in proteins 1 and 3, none in protein 2.
  row = best(fasta, tmp_path, ['M5, K6, A7']).row(0, named=True)
  assert (row['Protein ID'], row['Mutations'], row['Mutation Type']) == ('P00002.1', 0, 'exact')


def test_uncapped_an_epitope_climbs_to_its_fewest_mismatches(fasta, tmp_path):
  # Two of three residues off everywhere: plain -b used to search epitopes exact only.
  row = best(fasta, tmp_path, ['W5, W6, T7']).row(0, named=True)
  assert (row['Protein ID'], row['Mutations'], row['Mutation Type'], row['Mutated Positions']) == \
    ('P00003.1', 2, 'mismatch', '[5, 6]')


def test_an_epitope_past_the_ceiling_is_a_no_match_row_with_its_own_line(fasta, tmp_path, capsys):
  # Epitopes take mismatches only, so their line never mentions indels.
  df = best(fasta, tmp_path, ['WWWWWWWW', 'W5, W6, T7', 'M5, K6, T7'], max_mismatches=1)
  assert df['Query Sequence'].to_list() == ['WWWWWWWW', 'W5, W6, T7', 'M5, K6, T7']
  assert df['Mutation Type'].to_list() == ['no match', 'no match', 'exact']
  out = capsys.readouterr().out
  assert '1 query had no match within 1 mismatch / 2 indels: 1\n' in out
  assert '1 discontinuous epitope had no match within 1 mismatch: 2\n' in out


@pytest.mark.parametrize('kwargs, text', [
  ({}, 'no match (no protein reaches all its positions)'),
  ({'max_mismatches': 0, 'max_indels': 1}, 'no exact match'),
  ({'max_mismatches': 2}, 'no match within 2 mismatches'),
])
def test_the_epitope_no_match_line_follows_the_mismatch_ceiling_only(fasta, tmp_path, capsys, kwargs, text):
  best(fasta, tmp_path, ['W5, W6, W7, C99'], **kwargs)
  out = capsys.readouterr().out
  assert f'1 discontinuous epitope had {text}: 1\n' in out
  assert 'query had' not in out   # no linear line when no linear query missed


def test_the_epitope_no_match_line_names_ten_and_counts_the_rest(fasta, tmp_path, capsys):
  best(fasta, tmp_path, [f'W5, C{90 + i}' for i in range(12)])
  assert ('12 discontinuous epitopes had no match (no protein reaches all its positions): '
          '1, 2, 3, 4, 5, 6, 7, 8, 9, 10 ... and 2 more\n') in capsys.readouterr().out


def test_a_position_past_every_protein_is_a_no_match_row(fasta, tmp_path, capsys):
  row = best(fasta, tmp_path, ['M5, K99']).row(0, named=True)
  assert (row['Matched Sequence'], row['Mutation Type']) == (None, 'no match')
  assert 'had no match' in capsys.readouterr().out


def test_mismatches_off_is_exact_only_for_epitopes_too(fasta, tmp_path):
  df = best(fasta, tmp_path, ['M5, K6, T7', 'M5, K6, W7'], max_mismatches=0)
  assert df['Mutation Type'].to_list() == ['exact', 'no match']


def test_linear_queries_come_first_then_epitopes_each_in_query_order(fasta, tmp_path):
  # As in every other mode.
  df = best(fasta, tmp_path, ['K6, T7', 'MKTAYIAKQRQ', 'M5, K6, A7', 'WWWWWWWW', 'M5'])
  assert df['Query Sequence'].to_list() == ['MKTAYIAKQRQ', 'WWWWWWWW', 'K6, T7', 'M5, K6, A7', 'M5']
  assert df['Query ID'].to_list() == ['2', '4', '1', '3', '5']


# An oracle over a random proteome: for every epitope, the fewest mismatches over all proteins
# long enough, then the tie chain, then the first protein. More epitopes than one search chunk.

def random_proteome(rng, n=30):
  proteins, genes_seen = [], set()
  for i in range(n):
    db, isoform = rng.choice(['sp', 'sp', 'tr']), rng.random() < 0.2
    pid = f'P{i:05d}' + ('-2' if isoform else '')
    gene, pe, fragment = rng.choice([f'G{g}' for g in range(10)] + ['']), rng.randint(1, 5), rng.random() < 0.2
    priority = db == 'sp' and not isoform and gene != '' and gene not in genes_seen
    if priority:
      genes_seen.add(gene)
    name = f'Protein {i}' + (' (Fragment)' if fragment else '')
    proteins.append(dict(
      seq=''.join(rng.choice('ACDG') for _ in range(rng.randint(10, 40))), pid=pid,
      header=f'>{db}|{pid}|X{i}_HUMAN {name} OS=Homo sapiens OX=9606{f" GN={gene}" if gene else ""} PE={pe} SV=1',
      chain=(-priority, -(not isoform), -(db == 'sp'), pe, -(not fragment))))
  return proteins


@pytest.mark.parametrize('mismatch_cap', [None, 0, 1, 2])
def test_epitopes_against_an_oracle(tmp_path, mismatch_cap):
  rng = random.Random(3)
  proteins = random_proteome(rng)
  path = tmp_path / 'r.fasta'
  path.write_text(''.join(f"{p['header']}\n{p['seq']}\n" for p in proteins))
  epitopes = []
  for _ in range(300):
    positions = sorted(rng.sample(range(1, 45), rng.randint(1, 5)))
    epitopes.append([(rng.choice('ACDG'), pos) for pos in positions])
  query = [', '.join(f'{r}{p}' for r, p in e) for e in epitopes]
  df = best(path, tmp_path, query, max_mismatches=mismatch_cap, sequence_version=False)
  assert df['Query Sequence'].to_list() == query
  for epitope, row in zip(epitopes, df.iter_rows(named=True)):
    candidates = []
    for n, p in enumerate(proteins):
      if epitope[-1][1] <= len(p['seq']):
        mismatches = sum(p['seq'][pos - 1] != r for r, pos in epitope)
        if mismatch_cap is None or mismatches <= mismatch_cap:
          candidates.append((mismatches, *p['chain'], n))
    if not candidates:
      assert row['Mutation Type'] == 'no match', (epitope, row)
      continue
    want = min(candidates)
    assert (row['Mutations'], row['Protein ID']) == (want[0], proteins[want[-1]]['pid']), (epitope, row, want)
    assert row['Mutation Type'] == ('exact' if want[0] == 0 else 'mismatch')


def test_the_engine_returns_only_each_epitopes_fewest_mismatch_proteins(fasta, tmp_path):
  # The tie list is what bounds memory: one epitope matched with 0 mismatches in proteins 1
  # and 3 (and 1 in protein 2) must come back as just those two; one that fits nowhere, not at all.
  from pepmatch import Preprocessor
  from pepmatch._rs import rs_discontinuous_fewest
  pre = Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path))
  pre.preprocess(2)
  ep, prot, mm = rs_discontinuous_fewest(pre.index_path(2), [[('M', 5), ('K', 6), ('T', 7)], [('W', 99)],
                                                             [('W', 5), ('W', 6), ('A', 7)]], 3)
  assert list(zip(ep, prot, mm)) == [(0, 1, 0), (0, 3, 0), (2, 2, 2)]


def test_every_epitope_missing_keeps_the_text_columns_typed(fasta, tmp_path):
  # With no winner the engine's rows hold no matched sequence at all; the frame must still
  # type it (and every other text column) as text, as when something matched.
  df = best(fasta, tmp_path, ['W5, W6', 'K500'], max_mismatches=0)
  assert df['Mutation Type'].to_list() == ['no match', 'no match']
  hit = best(fasta, tmp_path, ['M5, K6, T7'])
  assert df.schema == hit.schema


def test_the_row_builder_refuses_picks_the_search_cannot_make(fasta, tmp_path):
  # run_discontinuous_rows builds the rows from the picks it is handed; a bad pick raises a
  # ValueError instead of panicking or being dropped.
  from pepmatch import Preprocessor
  from pepmatch._rs import rs_discontinuous_rows
  pre = Preprocessor(str(fasta), preprocessed_files_path=str(tmp_path))
  pre.preprocess(2)
  epitopes = [('e1', [('M', 5), ('K', 6), ('T', 7)]), ('e2', [('W', 99)])]
  rows = rs_discontinuous_rows(pre.index_path(2), epitopes, [0], [3])
  assert rows[0] == ['e1', 'e2'] and rows[2] == ['M5, K6, T7', None]
  for winners, proteins in ([2], [1]), ([0], []), ([0, 0], [1, 3]), ([0], [0]), ([0], [4]), ([1], [1]):
    with pytest.raises(ValueError):
      rs_discontinuous_rows(pre.index_path(2), epitopes, winners, proteins)
