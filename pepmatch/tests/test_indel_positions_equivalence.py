import itertools
import random

import pytest

import indel_reference
from indel_reference import _indel_placements, format_indel_positions
from pepmatch import Matcher

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'


def _reference_placements(query, matched):
  """The original implementation, kept as the reference: try every combination of edit
  positions, rebuild the string, compare. Slow (L^n per call) but obviously correct, so
  the fast version must agree with it exactly -- placements, and their order."""
  L, M = len(query), len(matched)
  n = abs(M - L)
  if n == 0:
    return []
  out = []
  if M < L:
    for combo in itertools.combinations(range(1, L - 1), n):
      if ''.join(query[i] for i in range(L) if i not in combo) == matched:
        out.append(tuple((i + 1, query[i]) for i in combo))
  else:
    for combo in itertools.combinations(range(M), n):
      if ''.join(matched[i] for i in range(M) if i not in combo) != query:
        continue
      placement = []
      for k in combo:
        p = sum(1 for x in range(k) if x not in combo) + 1
        if p == 1 or p == L + 1:
          placement = None
          break
        placement.append((p, matched[k]))
      if placement:
        out.append(tuple(placement))
  return out


def _edited_pairs(query, alphabet):
  """Every (query, matched) pair one or two deletions or insertions away from `query`,
  including terminal edits, which the annotation must reject identically."""
  L = len(query)
  for n in (1, 2):
    for pos in itertools.combinations(range(L), n):
      yield query, ''.join(c for i, c in enumerate(query) if i not in pos)
    for pos in itertools.combinations(range(L + n), n):
      for residues in itertools.product(alphabet, repeat=n):
        it, extra = iter(query), iter(residues)
        yield query, ''.join(next(extra) if i in pos else next(it) for i in range(L + n))


def _assert_same(query, matched, monkeypatch):
  assert _indel_placements(query, matched) == _reference_placements(query, matched), \
    (query, matched)
  fast = format_indel_positions(query, matched)
  monkeypatch.setattr(indel_reference, '_indel_placements', _reference_placements)
  slow = format_indel_positions(query, matched)
  monkeypatch.undo()
  assert fast == slow, (query, matched)


@pytest.mark.parametrize('alphabet,max_len', [('AB', 8), ('ABC', 6)])
def test_exhaustive_small_alphabet(alphabet, max_len, monkeypatch):
  """A two- or three-letter alphabet makes every query a homopolymer or periodic repeat
  somewhere, which is where placements are ambiguous and ranges/chunks get reported."""
  pairs = set()
  for L in range(3, max_len + 1):
    for query in map(''.join, itertools.product(alphabet, repeat=L)):
      pairs.update(_edited_pairs(query, alphabet))
  for query, matched in pairs:
    _assert_same(query, matched, monkeypatch)


@pytest.mark.parametrize('seed', range(5))
def test_random_peptides(seed, monkeypatch):
  """Realistic lengths (6-25) with a share of low-complexity queries."""
  rng = random.Random(seed)
  for _ in range(400):
    L = rng.randint(6, 25)
    pool = 'AAKKL' if rng.random() < 0.3 else AMINO_ACIDS
    query = ''.join(rng.choice(pool) for _ in range(L))
    n = rng.choice((1, 2))
    if rng.random() < 0.5:
      pos = rng.sample(range(L), n)
      matched = ''.join(c for i, c in enumerate(query) if i not in pos)
    else:
      chars = list(query)
      for _ in range(n):
        chars.insert(rng.randint(0, len(chars)), rng.choice(AMINO_ACIDS))
      matched = ''.join(chars)
    _assert_same(query, matched, monkeypatch)


def test_unrelated_and_short_pairs(monkeypatch):
  """Every pair over {A, B} one or two residues apart in length, related by indels or not,
  down to the empty string: both versions must agree on which have no valid placement."""
  for q_len in range(0, 7):
    for m_len in {q_len - 2, q_len - 1, q_len + 1, q_len + 2} - {-2, -1}:
      for query in map(''.join, itertools.product('AB', repeat=q_len)):
        for matched in map(''.join, itertools.product('AB', repeat=m_len)):
          _assert_same(query, matched, monkeypatch)


@pytest.mark.parametrize('query,matched,expected', [
  ('ABCDEF', 'ABCDEF', '[]'),            # exact match
  ('CAAAD', 'CAAD', 'd: A[2,4]'),        # homopolymer: the range of valid positions
  ('ABABAB', 'ABAB', 'd: BA[2], d: AB[3], d: BA[4]'),   # periodic: residues change along the range
])
def test_documented_examples(query, matched, expected):
  assert format_indel_positions(query, matched) == expected


def test_annotation_follows_the_query_not_just_the_matched_peptide(tmp_path):
  """The engine annotates each hit from its own (query, matched) pair. Rows sharing a pair
  (the same peptide in two proteins) must share the annotation, two queries matching the
  same peptide must not, and a query with no hit stays null."""
  fasta = tmp_path / 'p.fasta'
  fasta.write_text(
    '>sp|P1|A_X OS=Homo sapiens OX=9606 GN=A PE=1 SV=1\nMKLAAAGHTWCDEFPQRSTVYN\n'
    '>sp|P2|B_X OS=Homo sapiens OX=9606 GN=B PE=1 SV=1\nGGAAAGHTWCDEFPQRSAAMKL\n')
  df = Matcher(query=['AAAAGHTWCDEFPQ', 'AAAGGHTWCDEFPQ', 'WWWWWWWWWWWW'], proteome_file=fasta,
               max_indels=1, preprocessed_files_path=tmp_path).match()
  rows = {(q, p): pos for q, p, pos in
          df.select('Query Sequence', 'Protein ID', 'Indel Positions').iter_rows()}
  assert rows == {
    ('AAAAGHTWCDEFPQ', 'P1.1'): 'd: A[2,4]',
    ('AAAAGHTWCDEFPQ', 'P2.1'): 'd: A[2,4]',
    ('AAAGGHTWCDEFPQ', 'P1.1'): 'd: G[4,5]',
    ('AAAGGHTWCDEFPQ', 'P2.1'): 'd: G[4,5]',
    ('WWWWWWWWWWWW', None): None,
  }


# The indel search now writes Indel Positions itself (rs_indel_positions is the same Rust
# function it calls per hit). format_indel_positions stays as the reference it must equal.
from pepmatch._rs import rs_indel_positions  # noqa: E402


def _assert_engine_agrees(pairs):
  pairs = sorted(pairs)
  engine = rs_indel_positions(pairs)
  wrong = [(q, m, e, format_indel_positions(q, m)) for (q, m), e in zip(pairs, engine)
           if e != format_indel_positions(q, m)]
  assert not wrong, wrong[:5]


@pytest.mark.parametrize('alphabet,max_len', [('AB', 9), ('ABC', 7)])
def test_engine_positions_exhaustive_small_alphabet(alphabet, max_len):
  pairs = set()
  for L in range(1, max_len + 1):
    for query in map(''.join, itertools.product(alphabet, repeat=L)):
      pairs.update(_edited_pairs(query, alphabet))
  _assert_engine_agrees(pairs)


@pytest.mark.parametrize('seed', range(5))
def test_engine_positions_random_peptides(seed):
  rng = random.Random(seed)
  pairs = set()
  for _ in range(3000):
    L = rng.randint(6, 30)
    pool = rng.choice(['AAKKL', 'AK', 'GGGGS', AMINO_ACIDS, AMINO_ACIDS])
    query = ''.join(rng.choice(pool) for _ in range(L))
    n = rng.choice((1, 2))
    if rng.random() < 0.5:
      pos = rng.sample(range(L), n)
      matched = ''.join(c for i, c in enumerate(query) if i not in pos)
    else:
      chars = list(query)
      for _ in range(n):
        chars.insert(rng.randint(0, len(chars)), rng.choice(pool))
      matched = ''.join(chars)
    pairs.add((query, matched))
  _assert_engine_agrees(pairs)


def test_engine_positions_unrelated_short_and_exact_pairs():
  pairs = set()
  for q_len in range(0, 8):
    for m_len in {q_len - 2, q_len - 1, q_len, q_len + 1, q_len + 2} - {-2, -1}:
      for query in map(''.join, itertools.product('AB', repeat=q_len)):
        for matched in map(''.join, itertools.product('AB', repeat=m_len)):
          pairs.add((query, matched))
  _assert_engine_agrees(pairs)


@pytest.mark.parametrize('query,matched,expected', [
  ('ABCDEF', 'ABCDEF', '[]'),
  ('CAAAD', 'CAAD', 'd: A[2,4]'),
  ('ABABAB', 'ABAB', 'd: BA[2], d: AB[3], d: BA[4]'),
])
def test_engine_documented_examples(query, matched, expected):
  assert rs_indel_positions([(query, matched)]) == [expected]


@pytest.mark.parametrize('n', [3, 4, 5, 12])
def test_more_than_two_edits_is_empty_and_quick(n):
  # The search never allows more than two indels; the formatter must not list C(L, n)
  # placements (a homopolymer made this take seconds and gigabytes) or write a partial note.
  query = 'A' * 40
  assert rs_indel_positions([(query, query[:-n]), (query[:-n], query), ('ACDEFGHIKL', 'ACGHIKL')]) \
    == ['[]', '[]', '[]']


# The short-target search writes its reverse rows' positions in the engine too
# (rs_reverse_positions is the function it calls per hit), numbered along the query from the
# window's start. These are the Python formulas it replaced.
from pepmatch._rs import rs_reverse_positions  # noqa: E402


def _reverse_reference(window, entry, start, indels):
  if indels:
    return format_indel_positions(window, entry, start - 1)
  return '[' + ', '.join(str(start + i) for i, (a, b) in enumerate(zip(window, entry)) if a != b) + ']'


@pytest.mark.parametrize('indels', [False, True])
@pytest.mark.parametrize('seed', range(3))
def test_reverse_positions_equal_the_python_they_replaced(seed, indels):
  rng = random.Random(seed)
  hits = []
  for _ in range(3000):
    L = rng.randint(5, 25)
    # A non-ASCII residue now and then: the reference counts characters, not bytes.
    pool = rng.choice(['AAKKL', 'AK', 'GGGGS', AMINO_ACIDS, AMINO_ACIDS + 'é'])
    window = ''.join(rng.choice(pool) for _ in range(L))
    chars = list(window)
    n = rng.choice((0, 1, 2))
    if not indels:
      for i in rng.sample(range(L), n):
        chars[i] = rng.choice(pool)
    elif rng.random() < 0.5:
      for i in sorted(rng.sample(range(L), n), reverse=True):
        del chars[i]
    else:
      for _ in range(n):
        chars.insert(rng.randint(0, len(chars)), rng.choice(pool))
    hits.append((window, ''.join(chars), rng.randint(1, 40)))
  engine = rs_reverse_positions(hits, indels)
  wrong = [(w, e, s, got, _reverse_reference(w, e, s, indels))
           for (w, e, s), got in zip(hits, engine) if got != _reverse_reference(w, e, s, indels)]
  assert not wrong, wrong[:5]


@pytest.mark.parametrize('window,entry,start,indels,expected', [
  ('ACDEFG', 'ACDEFG', 4, False, '[]'),
  ('ACDEFG', 'AWDEFW', 4, False, '[5, 9]'),
  ('NALVEATRFC', 'NALVETRFC', 3, True, 'd: A[8]'),
  ('CAAAD', 'CAAD', 10, True, 'd: A[11,13]'),
  ('ACDéFG', 'ACDFG', 1, True, 'd: é[4]'),
])
def test_reverse_positions_examples(window, entry, start, indels, expected):
  assert rs_reverse_positions([(window, entry, start)], indels) == [expected]
