"""Best match: the rounds of budgets it searches in, how it picks one hit per query, and the
columns it reports. Matcher.best_match_search runs them."""
import polars as pl
from .preprocessor import k_for

# The most mismatch levels one best-match round adds. A round must find every match up to
# its budget, so a wide one checks and collects far more than the best match needs; a narrow
# one costs another round for a peptide without a close match. Three was fastest on human.
BEST_MATCH_STEP = 3


def best_match_budgets(length, cap=None):
  """The mismatch budgets best match tries for a peptide of `length`, in order. While the
  recall guarantee holds, a round goes as far as its k guarantees, but adds at most
  BEST_MATCH_STEP levels: a 15-mer's three 5-mers guarantee 2 mismatches and are searched
  once at 2, while a 40-mer's eight guarantee 7 and are searched at 2, 5 and 7. Every
  budget is one its k guarantees, so the first round with a hit holds the closest match.
  Past the guarantee, one more mismatch at a time. A ceiling `cap` (-m with best match)
  ends the list there: the budgets below it, then the cap itself, so 0 is exact only."""
  budgets = []
  m = 0
  while length >= 2 * (m + 1):
    m = min(length // k_for(length, m) - 1, m + BEST_MATCH_STEP - 1)
    budgets.append(m)
    m += 1
  budgets += range(m, length + 1)
  if cap is None or cap >= budgets[-1]:
    return budgets
  return [b for b in budgets if b < cap] + [cap]


# Best match searches indels up to 2, the most the indel search supports (check_search_options).
BEST_MATCH_MAX_INDELS = 2


def best_match_rounds(length, mismatch_cap=None, indel_cap=None):
  """The rounds best match searches a peptide of `length` in, in order, each a (mismatch
  budget, indel budget) pair where None means that search does not run. The ceilings are -m
  and -i: None leaves mismatches uncapped and indels at BEST_MATCH_MAX_INDELS, 0 turns that
  kind off. An indel counts the same as a mismatch, so with indels on the first rounds go
  one edit at a time -- exact, then 1 edit and 2 edits in both searches -- and the first
  round with a hit holds the fewest edits of either kind; past 2 edits only mismatches are
  left, and the mismatch ladder (best_match_budgets) carries on. With indels off this is the
  mismatch ladder alone."""
  ladder = best_match_budgets(length, mismatch_cap)
  indels = best_match_indel_ceiling(indel_cap)
  if indels == 0:
    return [(budget, None) for budget in ladder]
  rounds = []
  for edits in range(BEST_MATCH_MAX_INDELS + 1):
    mismatches = edits if edits <= ladder[-1] else None   # the ladder ends at the cap (or the length)
    indel = edits if 1 <= edits <= indels else None
    if (mismatches, indel) != (None, None):
      rounds.append((mismatches, indel))
  return rounds + [(budget, None) for budget in ladder if budget > BEST_MATCH_MAX_INDELS]


def best_match_indel_ceiling(indel_cap):
  """How many indels best match searches up to: -i, or BEST_MATCH_MAX_INDELS when not given."""
  return BEST_MATCH_MAX_INDELS if indel_cap is None else min(indel_cap, BEST_MATCH_MAX_INDELS)


# The tie-breakers after the edit count, in order, as (expression, descending): gene priority,
# canonical (unhyphenated) Protein ID, SwissProt reviewed, protein existence level and
# non-fragment. A hit with no Protein Name ties with a Fragment.
TIE_BREAKERS = [
  (pl.col('Gene Priority'), True),
  (~pl.col('Protein ID').str.contains('-', literal=True), True),
  (pl.col('SwissProt Reviewed'), True),
  (pl.col('Protein Existence Level'), False),
  ((~pl.col('Protein Name').str.contains('Fragment', literal=True)).fill_null(False), True),
]


def first_per_query(df, keys, descending):
  """Each Query ID's first row after one stable sort by Query ID then `keys`, missing values
  last (so missing metadata loses a tie but never drops a query). Rows come out by Query ID."""
  df = df.sort([pl.col('Query ID'), *keys], descending=[False, *descending], nulls_last=True, maintain_order=True)
  return df.filter(pl.col('Query ID').ne_missing(pl.col('Query ID').shift(1)))


def pick_best_rows(df, edit_col):
  """One row per Query ID, the best: fewest edits (`edit_col`), then TIE_BREAKERS, then the
  first row in engine order (indel rows: by protein, then position; mismatch rows: by the
  first full-seeding tile they hold, then position). Rows come out ordered by Query ID."""
  return first_per_query(df, [pl.col(edit_col), *(e for e, _ in TIE_BREAKERS)], [False, *(d for _, d in TIE_BREAKERS)])


# Best match reports its edits as Mutations / Mutation Type / Mutated Positions: it is the one
# search that can mix kinds of edit, so the count and its kind are separate columns.
BEST_MATCH_COLUMNS = [
  'Query ID', 'Query Sequence', 'Matched Sequence', 'Protein ID', 'Protein Name', 'Species',
  'Taxon ID', 'Gene', 'Mutations', 'Mutation Type', 'Mutated Positions', 'Index start', 'Index end',
  'Protein Existence Level', 'Gene Priority', 'SwissProt Reviewed',
]


def best_match_layout(df):
  """A mismatch or indel results frame in the best-match columns: its edit count becomes
  Mutations and its positions Mutated Positions ('[2, 8]' for mismatches, 'd: A[6]' for
  indels), and Mutation Type says exact, mismatch, insertion, deletion, or no match, where the
  edit cells are empty. A shorter match is a deletion from the query, a longer one an
  insertion, as in the positions text ('d:' / 'i:')."""
  indels = 'Indels' in df.columns
  edits, positions = (pl.col('Indels'), 'Indel Positions') if indels else (pl.col('Mismatches'), 'Mutated Positions')
  df = df.with_columns(pl.col('Matched Sequence').cast(pl.Utf8))   # Null-typed when every row missed
  matched = pl.col('Matched Sequence')
  kind = (pl.when(matched.str.len_bytes() < pl.col('Query Sequence').str.len_bytes()).then(pl.lit('deletion'))
            .otherwise(pl.lit('insertion'))) if indels else pl.lit('mismatch')
  return df.with_columns(
    pl.when(matched.is_not_null()).then(edits).alias('Mutations'),
    pl.when(matched.is_null()).then(pl.lit('no match')).when(edits == 0).then(pl.lit('exact'))
      .otherwise(kind).alias('Mutation Type'),
    pl.when(matched.is_not_null()).then(pl.col(positions)).alias('Mutated Positions'),
  ).select(BEST_MATCH_COLUMNS)
