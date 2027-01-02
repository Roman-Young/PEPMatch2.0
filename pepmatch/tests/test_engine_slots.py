"""The engine searches several indexes in one call: `slots[i]` names the index peptide i is
searched against. Rows must come back in the order the peptides were given, each with the
slot that found it, and be exactly what a separate call on that index alone returns."""
import itertools
import random

import pytest
from pepmatch import Preprocessor
from pepmatch._rs import rs_indel_match, rs_match, rs_match_counts

KS = (2, 3, 5)
PEPTIDES = 60


@pytest.fixture(scope='module')
def indexes(tmp_path_factory):
  """(paths, peptides, slots): one index per k, proteome windows of mixed length with up to
  one substitution and some duplicate IDs, and each peptide's index."""
  rng = random.Random(20270101)
  folder = tmp_path_factory.mktemp('slots')
  # Six letters, so short peptides hit many times and the row order has something to keep.
  proteins = [''.join(rng.choice('ACDEFG') for _ in range(rng.randint(30, 90))) for _ in range(25)]
  fasta = folder / 'proteome.fasta'
  fasta.write_text(''.join(f'>p{i}\n{seq}\n' for i, seq in enumerate(proteins, 1)))
  for k in KS:
    Preprocessor(str(fasta), preprocessed_files_path=str(folder)).preprocess(k)
  peptides = []
  for i in range(PEPTIDES):
    source = rng.choice(proteins)
    length = rng.randint(4, 14)
    start = rng.randrange(len(source) - length + 1)
    window = list(source[start:start + length])
    window[rng.randrange(length)] = rng.choice('ACDEFGW')
    peptides.append((f'q{i // 2}', ''.join(window)))
  slots = [rng.randrange(len(KS)) for _ in peptides]
  return [str(folder / f'proteome_{k}mers.pepidx') for k in KS], peptides, slots


@pytest.mark.parametrize('search, edits', [(rs_match, 0), (rs_match, 1), (rs_match, 2), (rs_indel_match, 1), (rs_indel_match, 2)])
def test_one_call_equals_a_separate_call_per_peptide(indexes, search, edits):
  paths, peptides, slots = indexes
  columns, row_slots = search(paths, peptides, edits, slots)
  expected, expected_slots = [], []
  for peptide, slot in zip(peptides, slots):
    rows = list(zip(*search([paths[slot]], [peptide], edits)[0]))
    expected += rows
    expected_slots += [slot] * len(rows)
  assert list(zip(*columns)) == expected
  assert list(row_slots) == expected_slots
  assert len(set(slots)) == len(KS) and len(expected) > len(peptides)   # every index, and several hits a peptide


def test_counts_equal_a_separate_call_per_peptide(indexes):
  paths, peptides, slots = indexes
  expected = list(itertools.chain.from_iterable(
    zip(*rs_match_counts([paths[slot]], [peptide], 2)) for peptide, slot in zip(peptides, slots)
  ))
  assert list(zip(*rs_match_counts(paths, peptides, 2, slots))) == expected


def test_without_slots_every_peptide_uses_the_first_index(indexes):
  paths, peptides, _ = indexes
  columns, row_slots = rs_match(paths, peptides, 1)
  assert columns == rs_match(paths[:1], peptides, 1, [0] * len(peptides))[0]
  assert set(row_slots) == {0}


@pytest.mark.parametrize('search', [rs_match, rs_match_counts, rs_indel_match])
@pytest.mark.parametrize('paths, slots, problem', [
  ([0, 1], [0, 1], '2 slots for 1 peptides'),
  ([0, 1], [2], 'slot 2 but only 2 index'),
  ([], None, 'no index to search'),
])
def test_slots_that_name_no_index_are_refused(indexes, search, paths, slots, problem):
  with pytest.raises(ValueError, match=problem):
    search([indexes[0][i] for i in paths], [('a', 'ACDEFG')], 1, slots)
