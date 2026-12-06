"""rs_short_target_match against the composite it replaced: read the entries out with
rs_short_proteins, search them through rs_match / rs_indel_match against a queries index built
on disk from a FASTA, and drop the misses. The fused search runs on the queries index built in
memory (rs_queries_index), so this also checks that index against the file one. Same entries,
same per-peptide search, so the hits must be the same rows; only where the entries, the misses
and the queries index live differs. Exact search emits an entry's hits in hash order, so rows
are compared as sorted lists."""
import random
import pytest
from pepmatch._rs import (rs_preprocess, rs_short_proteins, rs_short_lengths, rs_short_target_match,
                          rs_short_target_counts, rs_match, rs_indel_match, rs_queries_index)
from pepmatch.matcher import format_indel_positions

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'
REPEATS = ['AAAAAA', 'EKEKEK', 'QQQQ', 'LSLSLS', 'GGGGG']
MODES = {'exact': (False, 0), 'mm1': (False, 1), 'mm2': (False, 2), 'indel1': (True, 1), 'indel2': (True, 2)}


def _seq(rng, n):
  return ''.join(rng.choice(AMINO_ACIDS) for _ in range(n))


def _mutate(rng, s, indels, n):
  s = list(s)
  for _ in range(n):
    i = rng.randrange(len(s))
    if not indels:
      s[i] = rng.choice(AMINO_ACIDS)
    elif rng.random() < 0.5 and len(s) > 2:
      del s[i]
    else:
      s.insert(i, rng.choice(AMINO_ACIDS))
  return ''.join(s)


def _corpus(rng, indels, edits):
  """Queries of 6-18 aa (a quarter from repeat tracts) and entries of 1-20 aa: random ones,
  windows cut from queries, the same windows with up to `edits` edits, and repeats of both."""
  queries = []
  for _ in range(40):
    n = rng.randint(6, 18)
    if rng.random() < 0.25:
      tract = ''.join(rng.sample(REPEATS, len(REPEATS)))
      start = rng.randrange(len(tract) - n + 1)
      queries.append(tract[start:start + n])
    else:
      queries.append(_seq(rng, n))
  entries = [_seq(rng, rng.randint(1, 20)) for _ in range(60)]
  for _ in range(120):
    q = rng.choice(queries)
    n = rng.randint(2, len(q))
    start = rng.randrange(len(q) - n + 1)
    window = q[start:start + n]
    entries.append(window if rng.random() < 0.4 else _mutate(rng, window, indels, rng.randint(1, max(1, edits))))
  entries += rng.sample(entries, 20)   # duplicate entries: one row set per protein number
  return queries, [e for e in entries if e]


def _write(path, seqs):
  with open(path, 'w') as f:
    for i, s in enumerate(seqs):
      f.write(f'>sp|E{i:05d}|E{i:05d} entry OS=Test OX=1 GN=E{i} PE=1 SV=1\n{s}\n')


def _reference(proteome_idx, queries_idx, lo, hi, k, edits, indels):
  nums, seqs = rs_short_proteins(proteome_idx, lo, hi)
  entries = [(str(n), s) for n, s in zip(nums, seqs)]
  # The engine searches at the queries index's own k, which the caller built at `k`.
  if indels:
    cols, _ = rs_indel_match([queries_idx], entries, edits)
  else:
    cols, _ = rs_match([queries_idx], entries, edits)
  ids, seq, win, qnum, n, _, qs, qe = cols
  return sorted((int(i), s, w, q, e, a, b) for i, s, w, q, e, a, b in zip(ids, seq, win, qnum, n, qs, qe) if w is not None)


def _positions(window, entry, start, indels):
  if indels:
    return format_indel_positions(window, entry, start - 1)
  return '[' + ', '.join(str(start + i) for i, (a, b) in enumerate(zip(window, entry)) if a != b) + ']'


@pytest.mark.parametrize('mode', MODES)
@pytest.mark.parametrize('seed', range(4))
def test_fused_search_returns_the_composite_hits(tmp_path, mode, seed):
  indels, edits = MODES[mode]
  rng = random.Random(f'{mode}-{seed}')
  queries, entries = _corpus(rng, indels, edits)
  longest = max(map(len, queries))
  proteome, queries_fa = tmp_path / 'proteome.fasta', tmp_path / 'queries.fasta'
  _write(proteome, entries)
  _write(queries_fa, queries)
  proteome_idx = str(tmp_path / 'proteome_2mers.pepidx')
  rs_preprocess(str(proteome), 2, proteome_idx)

  split = 3 * (edits + 1)
  # The search's own ranges (whole span; indel short / rest split) plus ranges that cut through
  # it, an empty one, and floors above the entries' minimum.
  ranges = [(2, longest), (2, min(split, longest)), (split, longest), (5, 9), (1, 3), (10, 10), (8, longest)]
  total = 0
  for k in (2, 3, 4, 5):
    queries_idx = str(tmp_path / f'queries_{k}mers.pepidx')
    rs_preprocess(str(queries_fa), k, queries_idx)
    in_memory = rs_queries_index(queries, k)
    for lo, hi in ranges:
      fused = rs_short_target_match(proteome_idx, in_memory, lo, hi, edits, indels)
      got = sorted(zip(*fused[:7]))
      assert got == _reference(proteome_idx, queries_idx, lo, hi, k, edits, indels), (k, lo, hi)
      # The positions column: numbered along the query, as the Python it replaced wrote it.
      for _, entry, window, _, _, start, _, positions in zip(*fused):
        assert positions == _positions(window, entry, start, indels), (window, entry, start)
      total += len(got)
  assert total > 0   # the corpus plants windows of the queries, so a mode that finds nothing is broken


def test_fused_search_reports_rows_in_entry_order(tmp_path):
  # Python sorts the hits anyway, but the contract is protein order, as rs_short_proteins gives.
  queries = ['MKVLATGGWQMK', 'RRHFDPQRST']
  entries = ['WQMK', 'XXXX', 'RRHF', 'LATG', 'PQRS']
  _write(tmp_path / 'p.fasta', entries)
  _write(tmp_path / 'q.fasta', queries)
  rs_preprocess(str(tmp_path / 'p.fasta'), 2, str(tmp_path / 'p.pepidx'))
  nums, seqs, wins, qnums, n, qs, qe, _ = rs_short_target_match(
    str(tmp_path / 'p.pepidx'), rs_queries_index(queries, 2), 2, 12, 0, False)
  assert nums == [1, 3, 4, 5]
  assert seqs == wins == ['WQMK', 'RRHF', 'LATG', 'PQRS']
  assert qnums == [1, 2, 1, 2]
  assert list(zip(qs, qe)) == [(9, 12), (1, 4), (4, 7), (6, 9)]
  assert n == [0, 0, 0, 0]


def test_lengths_and_fused_search_select_the_same_entries(tmp_path):
  rng = random.Random(5)
  entries = [_seq(rng, rng.randint(1, 20)) for _ in range(200)]
  _write(tmp_path / 'p.fasta', entries)
  rs_preprocess(str(tmp_path / 'p.fasta'), 2, str(tmp_path / 'p.pepidx'))
  for lo, hi in [(2, 21), (5, 9), (9, 9), (0, 100)]:
    expected = {}
    for s in entries:
      if lo <= len(s) < hi:
        expected[len(s)] = expected.get(len(s), 0) + 1
    assert rs_short_lengths(str(tmp_path / 'p.pepidx'), lo, hi) == sorted(expected.items())


@pytest.mark.parametrize('mode', MODES)
@pytest.mark.parametrize('seed', range(4))
def test_the_tally_counts_the_hits_the_search_reports_as_reverse(tmp_path, mode, seed):
  # rs_short_target_counts keeps no hit; it must equal a tally of rs_short_target_match's hits
  # whose entry is shorter than the query and which do not span the whole query, per (query,
  # edits), and its chance count must cover the same hits.
  indels, edits = MODES[mode]
  rng = random.Random(f'tally-{mode}-{seed}')
  queries, entries = _corpus(rng, indels, edits)
  proteome = tmp_path / 'proteome.fasta'
  _write(proteome, entries)
  proteome_idx = str(tmp_path / 'proteome_2mers.pepidx')
  rs_preprocess(str(proteome), 2, proteome_idx)
  longest = max(map(len, queries))
  total = 0
  for k in (2, 3):
    queries_idx = rs_queries_index(queries, k)
    for lo, hi in [(5, longest), (2, longest), (6, 9)]:
      want, chance, chance_lens = {}, 0, set()
      for _, t, _, q, n, qs, qe, _ in zip(*rs_short_target_match(proteome_idx, queries_idx, lo, hi, edits, indels)):
        length = len(queries[q - 1])
        if len(t) < length and (qs, qe) != (1, length):
          want[(q, n)] = want.get((q, n), 0) + 1
          if len(t) - n < 5:
            chance += 1
            chance_lens.add(len(t))
      qnums, ns, counts, got_chance, got_lens = rs_short_target_counts(proteome_idx, queries_idx, lo, hi, edits, indels, 5)
      assert dict(zip(zip(qnums, ns), counts)) == want, (k, lo, hi)
      assert list(zip(qnums, ns)) == sorted(want)   # query, then edits
      assert (got_chance, set(got_lens)) == (chance, chance_lens)
      total += sum(counts)
  assert total > 0



def _hits(proteome_idx, queries_index, longest, edits, indels):
  return sorted(zip(*rs_short_target_match(proteome_idx, queries_index, 2, longest, edits, indels)))


@pytest.mark.parametrize('mode', MODES)
def test_the_queries_index_cleans_sequences_as_a_fasta_would(tmp_path, mode):
  # Written as a FASTA, a sequence line is trimmed and uppercased (parse_fasta); the in-memory
  # index treats each sequence the same way, so lower case and padding find the same hits.
  indels, edits = MODES[mode]
  queries, entries = _corpus(random.Random(f'clean-{mode}'), indels, edits)
  _write(tmp_path / 'p.fasta', entries)
  rs_preprocess(str(tmp_path / 'p.fasta'), 2, str(tmp_path / 'p.pepidx'))
  raw = [q.lower() if i % 3 == 0 else f' {q}\t' if i % 3 == 1 else q for i, q in enumerate(queries)]
  longest = max(map(len, queries))
  for k in (2, 3):
    clean = _hits(str(tmp_path / 'p.pepidx'), rs_queries_index(queries, k), longest, edits, indels)
    assert clean and _hits(str(tmp_path / 'p.pepidx'), rs_queries_index(raw, k), longest, edits, indels) == clean


@pytest.mark.parametrize('bad', ['MK>VL', 'MKV\nLAT', 'MKVLAT\r'])
def test_the_queries_index_refuses_what_would_split_a_record(bad):
  with pytest.raises(ValueError, match="query 2 contains '>' or a line break"):
    rs_queries_index(['MKVLAT', bad], 3)


@pytest.mark.parametrize('mode', MODES)
def test_a_queries_index_too_big_to_sort_in_memory_is_spilled_and_finds_the_same(tmp_path, mode):
  # Past the sorting build's size (forced here with sort_limit=0) the index goes to the spill
  # path through the batched build, as preprocessing a proteome that size would.
  indels, edits = MODES[mode]
  queries, entries = _corpus(random.Random(f'spill-{mode}'), indels, edits)
  _write(tmp_path / 'p.fasta', entries)
  rs_preprocess(str(tmp_path / 'p.fasta'), 2, str(tmp_path / 'p.pepidx'))
  longest = max(map(len, queries))
  for k in (2, 3, 4):
    spill = tmp_path / f'q_{k}.pepidx'
    spilled = rs_queries_index(queries, k, str(spill), sort_limit=0)
    assert spill.is_file()
    in_memory = rs_queries_index(queries, k, str(tmp_path / f'unused_{k}.pepidx'))
    assert not (tmp_path / f'unused_{k}.pepidx').exists()
    want = _hits(str(tmp_path / 'p.pepidx'), in_memory, longest, edits, indels)
    assert want and _hits(str(tmp_path / 'p.pepidx'), spilled, longest, edits, indels) == want
