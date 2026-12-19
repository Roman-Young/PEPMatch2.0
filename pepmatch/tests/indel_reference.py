"""Python reference for the Indel Positions column. The engine writes the column in Rust
(match.rs: indel_placements, indel_edits, indel_positions); these functions are the
readable version the tests check the engine against. Nothing in the package imports them."""


def _indel_placements(query, matched):
  """Every valid placement of the edits between `query` and `matched`, each a tuple of
  (1-based query position, residue) per edit; a repeat makes placements equivalent.
  Query-terminal deletions and boundary insertions are barred, and an inserted
  residue's position counts the query residues preceding it.

  Removing n positions from the longer string splits it into n + 1 stretches, and
  stretch t must equal the shorter string shifted by t residues. Placements are read
  off precomputed agreement runs for each shift, left to right so they come out in
  lexicographic order (_indel_edits reads placements[0]), instead of rebuilding the
  string for every combination of positions. With one edit that reduces to two numbers:
  position c is valid when the strings agree before it (common prefix) and after it
  (common suffix), so the valid positions are one run, read off those two lengths."""
  L, M = len(query), len(matched)
  n = abs(M - L)
  if n == 0:
    return []
  longer, shorter = (query, matched) if M < L else (matched, query)
  N = len(longer)
  if n == 1:
    prefix = 0
    while prefix < N - 1 and longer[prefix] == shorter[prefix]:
      prefix += 1
    suffix = 0
    while suffix < N - 1 and longer[N - 1 - suffix] == shorter[N - 2 - suffix]:
      suffix += 1
    combos = [(c,) for c in range(max(1, N - 1 - suffix), min(prefix, N - 2) + 1)]
  else:
    # runs[s][x]: consecutive positions from x where longer[y + s] == shorter[y].
    runs = []
    for s in range(n + 1):
      run = [0] * (N + 1)
      for x in range(len(shorter) - 1, -1, -1):
        if x + s < N and longer[x + s] == shorter[x]:
          run[x] = run[x + 1] + 1
      runs.append(run)

    combos = []

    def place(t, start, combo):
      if t == n:
        if runs[n][start - n] >= N - start:
          combos.append(combo)
        return
      for c in range(max(start, 1), N - 1):   # never an end residue: the terminal rule
        if c - start > runs[t][start - t]:
          break
        place(t + 1, c + 1, combo + (c,))

    place(0, 0, ())
  if M < L:
    return [tuple((i + 1, query[i]) for i in combo) for combo in combos]
  return [tuple((k - u + 1, matched[k]) for u, k in enumerate(combo)) for combo in combos]


def _indel_edits(query, matched):
  """Entries for the Indel Positions column as (kind, residues, low, high).

  One edit gives one position range. Two edits at the same site collapse to a chunk,
  ranged only across starts that remove identical residues (in a periodic repeat the
  missing pair changes along the range); independent edits each get their own range."""
  placements = _indel_placements(query, matched)
  if not placements:
    return []
  kind = 'd' if len(matched) < len(query) else 'i'

  if len(placements[0]) == 1:
    positions = sorted(p for ((p, _),) in placements)
    residue = placements[0][0][1]
    return [(kind, residue, positions[0], positions[-1])]

  chunks = sorted({
    (p1, r1 + r2) for (p1, r1), (p2, r2) in placements
    if (p2 == p1 + 1 if kind == 'd' else p2 == p1)
  })
  if chunks:
    entries = []
    for start, residues in chunks:
      if entries and entries[-1][1] == residues and entries[-1][3] + 1 == start:
        k, r, low, _ = entries[-1]
        entries[-1] = (k, r, low, start)
      else:
        entries.append((kind, residues, start, start))
    return entries

  entries = []
  for slot in (0, 1):
    positions = sorted({pl[slot][0] for pl in placements})
    entries.append((kind, placements[0][slot][1], positions[0], positions[-1]))
  return entries


def format_indel_positions(query, matched, offset=0):
  """Render the Indel Positions column, e.g. 'd: A[6]', 'd: AA[2,4]', 'd: C[3], d: E[5]',
  or '[]' for an exact match. A 1-based range collapses when the placement is unambiguous.
  `offset` shifts every position, for when `query` is a window starting `offset` residues
  into the full query."""
  edits = _indel_edits(query, matched)
  if not edits:
    return '[]'
  return ', '.join(
    f'{kind}: {residues}[{low + offset}]' if low == high
    else f'{kind}: {residues}[{low + offset},{high + offset}]'
    for kind, residues, low, high in edits
  )
