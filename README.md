<p align="center">
  <img src="docs/logo.png" alt="PEPMatch Logo">
</p>

--------------------------------------------------------------------

[![Unit Tests](https://github.com/IEDB/PEPMatch/actions/workflows/tests.yml/badge.svg)](https://github.com/IEDB/PEPMatch/actions/workflows/tests.yml)

**Author:** Daniel Marrama

`PEPMatch` is a high-performance peptide search tool for finding short peptide sequences within a reference proteome. It handles three kinds of search out of the box: **exact matches**, **mismatch (substitution)** searches, and **indel (insertion or deletion)** matching. Powered by a Rust engine with Python bindings, it delivers sub-second search times across entire proteomes while maintaining a simple Python API.

### Key Features

* **Blazing Fast**: Rust-powered search engine with automatic multi-core parallelization via Rayon. Search thousands of peptides against the entire human proteome in seconds.
* **Unified Index Format**: Single `.pepidx` binary format stores sequences, metadata, and k-mer index in one memory-mapped file. Preprocess once, search repeatedly.
* **Versatile Searching**: Exact matches, mismatch (substitution) searches, indel (insertion/deletion) matching, best match mode, and discontinuous epitope support.
* **Short Targets**: Exact, mismatch and indel searches automatically find proteome entries of 5 residues or more that are shorter than the query, such as the epitopes of an epitope database, inside it.
* **Counts-Only Mode**: Get aggregate hit counts per peptide with `O(queries)` memory instead of `O(hits)` — built for massive query sets and dense reference matching.
* **Simple API**: Two classes — `Preprocessor` and `Matcher` — handle everything.
* **Flexible I/O**: Accepts queries from FASTA files, text files, or Python lists. Outputs to CSV, TSV, XLSX, JSON, or Polars DataFrame.

### Requirements

* Python 3.10+
* [Polars](https://pola.rs/)
* [Biopython](https://biopython.org/)
* [XlsxWriter](https://xlsxwriter.readthedocs.io/)

### Installation
```bash
pip install pepmatch
```

### Quick Start
```python
from pepmatch import Matcher

# Search for exact matches
df = Matcher(
  query=['YLLDLHSYL', 'GLCTLVAML', 'FAKEPEPTIDE'],
  proteome_file='human.fasta',
  max_mismatches=0
).match()

print(df)
```

### K-mer size

There is no k to choose. Each query peptide is searched at its own k: `length // (edits + 1)`, where edits is the mismatch or indel budget, kept between 2 and 5. That is the largest seed that still guarantees complete recall for its length and edit budget, capped at 5 so a proteome needs only four indexes: a longer seed saves little (about 0.15 s on an exact search of 100,000 human peptides at k = 8) for another index of about 0.5 GB. A peptide shorter than 2 × (edits + 1) is still searched, at k = 2, but without that guarantee, and a warning says so. A batch of mixed lengths is split by k, so a short peptide never slows down a long one, and the peptides come back in the order they were given (discontinuous epitopes follow them; see Mixed Queries).

A proteome therefore needs at most four `.pepidx` indexes (k = 2, 3, 4 and 5), about 1.1 GB for the human proteome. `Matcher` builds the ones a search needs the first time and reuses them afterwards.

### Preprocessing

Preprocessing is optional: `Matcher` builds any index it is missing on first use. To prepare a proteome ahead of time (a cluster job, a shared proteome), build its four indexes once; every later search finds what it needs. Indexes that are already there and match the FASTA are kept.
```python
from pepmatch import Preprocessor

Preprocessor('human.fasta').preprocess()
```

**CLI:**
```bash
pepmatch-preprocess -p human.fasta
```

#### Flags

* `-p`, `--proteome` (Required): Path to the proteome FASTA file.
* `-n`, `--proteome_name`: Custom name for the proteome (default: the file name without its extension).
* `-P`, `--preprocessed_files_path`: Directory to save preprocessed files (default: the current directory).

### Matching

#### Exact Matching
```python
from pepmatch import Matcher

df = Matcher(
  query='peptides.fasta',
  proteome_file='human.fasta',
  max_mismatches=0
).match()
```

#### Mismatch Searching
```python
df = Matcher(
  query='neoepitopes.fasta',
  proteome_file='human.fasta',
  max_mismatches=3
).match()
```

#### Indel Searching

Search allowing insertions and deletions (indels) instead of substitution mismatches.
```python
df = Matcher(
  query='neoepitopes.fasta',
  proteome_file='human.fasta',
  max_indels=1
).match()
```
Each indel hit is annotated in an **`Indel Positions`** column with the edit type, residue, and 1-based query position — e.g. `d: A[6]` (deletion of `A` at query position 6) or `i: X[6]` (insertion of `X` before query position 6); an exact match reports `[]`. In a repeat the exact position is ambiguous, so the inclusive range of all valid positions is reported, e.g. `d: A[2,4]`. When two edits fall at one site they are reported as a single chunk (`d: YA[2]`); when they fall apart they are reported separately (`d: C[3], d: E[5]`).

Supports `max_indels=1` and `max_indels=2`; mutually exclusive with `max_mismatches` (except in best match, where both are ceilings). At `max_indels=2` the search is **homogeneous** — a match may use two insertions or two deletions, but never one of each (an insertion next to a deletion is a substitution, which mismatch search covers; an insertion and a deletion farther apart are found by neither search). The two edits need not be adjacent. Each query's hits are listed by protein, in FASTA order, then position.

#### Best Match

Finds the closest match for each peptide: the one with the fewest edits, where a mismatch and an indel count the same. It searches in rounds of growing edit budgets (exact, then 1 edit, then 2, by mismatch and by indel search, then more mismatches) and stops, peptide by peptide, at the first round with a hit, so every peptide gets exactly one row. No manual preprocessing required.
```python
df = Matcher(
  query='peptides.fasta',
  proteome_file='human.fasta',
  best_match=True
).match()
```
`max_mismatches` and `max_indels` (`-m` and `-i`) are ceilings here, not budgets: best match is uncapped until you cap it. Indels go up to 2 at most.

| Call | Mismatches | Indels |
|---|---|---|
| `best_match=True` (`-b`) | no limit | up to 2 |
| `-b -m 2` | up to 2 | up to 2 |
| `-b -i 1` | no limit | up to 1 |
| `-b -m 0` | none | up to 2 |
| `-b -i 0` | no limit | none |
| `-b -m 0 -i 0` | none | none (exact only) |

A best-match row has three columns where a mismatch search has `Mismatches` / `Mutated Positions` (an indel search `Indels` / `Indel Positions`): `Mutations` (the number of edits), `Mutation Type` (`exact`, `mismatch`, `insertion`, `deletion` or `no match`) and `Mutated Positions` (`[5, 7, 8]` for mismatches, `d: I[6]` for indels, as in Indel Searching). A peptide with nothing within the ceilings gets one row with empty match columns and `Mutation Type` `no match`, and the terminal names it, with `-m 2` for example: `1 query had no match within 2 mismatches / 2 indels: 7` (the first 10 IDs, then how many more). With no mismatch ceiling a peptide is searched up to its own length in mismatches, and the line reads `no match (searched up to the query's length in mismatches / 2 indels)`. Past `length // 2 - 1` edits the search no longer guarantees it finds every match, so a closer match, or any match at all, can be missed there; a warning says how many peptides were searched that far.

When several proteins hold a peptide's best match, the row comes from the one with the highest gene priority, then a canonical ID (no isoform suffix), a reviewed SwissProt entry, the lowest protein existence level, and not a fragment. A tie left after that goes to the row the search returns first (a mismatch hit before an equally close indel hit).

Discontinuous epitopes get one row each too, by fewest mismatches only (their positions are fixed, so indels never apply), up to every residue unless `-m` caps it, with the same tie-breakers and their own no-match line.

#### Discontinuous Epitope Searching

Search for non-contiguous residues defined by their positions (1-based). Epitopes take mismatches only: `max_indels` cannot be combined with them, except in best match, which searches them by mismatches alone, and in counts, which leave them out.
```python
df = Matcher(
  query=[
    "R377, Q408, Q432, H433, F436",
    "S2760, V2763, E2773, D2805, T2819"
  ],
  proteome_file='sars-cov-2.fasta',
  max_mismatches=1
).match()
```

#### Mixed Queries

Linear peptides and discontinuous epitopes can be searched together. The peptides come back first, in the order given, then the epitopes in theirs.
```python
df = Matcher(
  query=[
    'YLLDLHSYL',
    'R377, Q408, Q432, H433, F436',
    'GLCTLVAML',
  ],
  proteome_file='sars-cov-2.fasta',
  max_mismatches=0
).match()
```

#### Counts-Only Mode

For large query sets where you only need *how many* times each peptide matches — not the full per-hit table — set `counts_only=True`. PEPMatch tallies hits per `(peptide, mismatch or indel level)` directly, without reconstructing matched sequences, pulling metadata, or building per-hit rows. Memory scales with the number of *queries*, not the number of hits, so it stays bounded even when matching is extremely dense (e.g. searching a proteome against itself).
```python
df = Matcher(
  query='peptides.fasta',
  proteome_file='human.fasta',
  max_mismatches=2,
  counts_only=True
).match()
```
Returns columns `Query ID`, `Query Sequence`, `Mismatches` (`Indels` with `max_indels`), `Count`, `Forward`, and `Reverse`: one row per peptide per level that has at least one hit, where `Forward` counts hits that hold the whole peptide, `Reverse` counts proteome entries found inside it (see Short Targets), and `Count = Forward + Reverse`. These equal the rows the matching search returns per level and `Direction`. A peptide with no hit, or one set aside as unsearchable, gets one row with an empty level and all counts 0. Discontinuous epitopes are not counted. Honors `output_format`; not supported with `best_match`.

#### Short Targets

A proteome entry shorter than the query, such as an epitope in an epitope database, can never contain the whole query, so a plain forward search never finds it. Exact, mismatch and indel searches therefore also report every entry of 5 residues or more that lies inside a query within the same mismatch or indel budget. There is no option for it: the entry lengths are checked first, and this reverse search runs only when some entry of 5 or more residues is shorter than the longest query. **Entries of 4 residues or fewer are skipped.**
```python
df = Matcher(
  query='peptides.fasta',
  proteome_file='epitopes.fasta',
  max_mismatches=1
).match()
```
Every exact, mismatch and indel search has three columns after `Index end`. `Query start` and `Query end` are the 1-based positions of the query that matched, as `Index start` and `Index end` are the positions in the protein. `Direction` is `forward` for a hit that holds the whole query (what PEPMatch has always reported, discontinuous epitope hits included) and `reverse` for an entry found inside the query. A forward hit covers the whole query, so a 15-residue peptide reads 1 and 15; a reverse hit covers the part the entry matched, such as 3 and 12. `Query start` and `Query end` are empty for discontinuous epitopes, and a query that found nothing has none of the three. The forward rows are unchanged, and each query's reverse rows follow its own forward rows. As for a short query, an entry shorter than 2 × (edits + 1) residues (a 5-residue entry with 2 mismatches) is searched with a recall warning: an exact placement is always found, some with edits may be missed. A warning also flags hits that share fewer than 5 residues with their query, since sequences that short often occur in a query by chance.

Counts (`counts_only`) have none of these three columns; they count the reverse hits in `Reverse`. The reverse search is not yet done in `best_match`, whose output has none of them either, or for discontinuous epitopes (searched forward only).

#### Query Input Formats

* **Python list**: `['YLLDLHSYL', 'GLCTLVAML']`
* **FASTA file**: `.fasta`, `.fas`, `.fa`, `.fna`, `.ffn`, `.faa`, `.mpfa`, `.frn`
* **Text file**: `.txt` with one peptide per line

A query that cannot be searched is set aside, not dropped: it is empty or contains whitespace, contains `>` (a FASTA header in a `.txt` file), contains a non-ASCII character (in a list or a UTF-8 text file), or is an epitope with a position below 1. The terminal lists the first 10 with the reason, and each still gets its row: a no-match row in a search, a count of 0 in counts (an epitope is not counted either way). Files differ in two ways. A blank line in a `.txt` file is skipped and not numbered, and FASTA reading removes spaces inside a sequence, so in a FASTA file only an empty record is set aside for whitespace. A FASTA query file with a non-ASCII character, or a text file that is not UTF-8, fails to load with a `UnicodeDecodeError`.

**CLI:**
```bash
pepmatch-match -q peptides.fasta -p human.fasta -m 0
```

#### Flags

* `-q`, `--query` (Required): Path to the query file.
* `-p`, `--proteome_file` (Required): Path to the proteome FASTA file.
* `-m`, `--max_mismatches`: Maximum mismatches allowed (default: 0). With `-b`, the most mismatches best match may use (default: no limit).
* `-i`, `--max_indels`: Maximum indels allowed (default: 0). Supports 1 or 2, and mutually exclusive with `-m` except with `-b`. At 2, a match uses two insertions or two deletions, never one of each. With `-b`, the most indels best match may use (default: 2).
* `-P`, `--preprocessed_files_path`: Directory holding the indexes; any that are missing are built there (default: the current directory).
* `-b`, `--best_match`: Enable best match mode. Exact only is `-b -m 0 -i 0`.
* `-f`, `--output_format`: Output format — `csv`, `tsv`, `xlsx`, `json` (default: `csv`).
* `-o`, `--output_name`: Output file name (without extension).
* `-v`, `--sequence_version`: Disable sequence versioning on protein IDs.
* `-n`, `--proteome_name`: Name of the preprocessed index, if it was built with a custom `--proteome_name` (default: the proteome file's name without its extension).

### Terminal Output

A search says what it is doing as it goes. The Quick Start queries with `max_mismatches=1`:
```
Queries:  3 peptides (9-11 aa), up to 1 mismatch
Proteome: human (human.fasta), 81,837 proteins, 29,703,862 residues
Indexes:  need k=4,5; found all
Searching 2 peptides against human (k=4, max_mismatches=1)...
Searching 1 peptide against human (k=5, max_mismatches=1)...
Searching in reverse: 171 entries of human (5+ aa, shorter than the longest query) inside the queries (k=2,3,4,5, max_mismatches=1)...
Search done in 0.0 s: 1 of 3 queries matched, 2 hits (2 forward, 0 reverse)
```
The `Indexes:` line names the k-mer indexes the search needs and builds any that are missing, each with its time. `Searching in reverse` is the Short Targets search; when no entry qualifies, a `Reverse search skipped:` line says why. The last line splits the hits by `Direction`. Counts print the same lines with `Counting` and `Count done`. Best match names round 1's indexes (`Indexes:  round 1 needs k=...`) and builds a later round's when it reaches it, and prints one line per round, such as `  -> round 2: 0 of 2 matched, 2 left`, adding how many peptides ended with no match when a round is their last.

### Output Formats

* **`dataframe`** / **`polars`** (default for API): Returns a Polars DataFrame. `dataframe` is kept as a backward-compatible alias for `polars`.
* **`pandas`**: Returns a pandas DataFrame (converts the Polars result via `.to_pandas()`). Requires the optional extra: `pip install 'pepmatch[pandas]'`.
* **`csv`** (default for CLI): CSV file.
* **`tsv`**: Tab-separated file.
* **`xlsx`**: Excel file.
* **`json`**: JSON file.

```python
# Polars (default) — same as output_format='dataframe'
df = Matcher(query='peptides.fasta', proteome_file='human.fasta', output_format='polars').match()

# pandas
df = Matcher(query='peptides.fasta', proteome_file='human.fasta', output_format='pandas').match()
```

### Performance

Searching 2,000 peptides (8-20 aa) against the human proteome (81,837 proteins), indexes already built, on a 4-core server with 8 GB of memory. The times include the Short Targets search.

| Mode | Time |
|------|------|
| Exact match | ~0.1 s |
| 1 mismatch | ~0.1 s |
| 2 mismatches | ~1.2 s |
| 3 mismatches | ~5.0 s |
| 1 indel | ~0.1 s |
| 2 indels | ~2.2 s |
| Best match | ~0.1 s |

100,000 peptides take about 1.3 s for exact matches and 2.4 s for best match.

### Changes From Earlier Versions

Scripts written for an earlier PEPMatch may need these changes:

* **No `k` option.** `k` is gone from `Matcher`, and `-k` from both commands; each peptide is searched at its own k (see K-mer size). `Preprocessor(...).preprocess()` with no argument builds all four indexes. A script that passed a larger `k` than its peptides' lengths guarantee may now get more hits.
* **Short targets are always searched, from 5 residues.** Exact, mismatch and indel searches now also report proteome entries shorter than the query that lie inside it. The `short_targets` / `-s` switch of earlier development builds is gone (passing it is an error). **Entries of 4 residues or fewer are skipped.**
* **Three new columns** after `Index end` in exact, mismatch and indel searches: `Query start`, `Query end` and `Direction`. Code that reads columns by position needs updating.
* **Best match searches indels and takes ceilings.** `-b` now also tries up to 2 indels. `-m` and `-i` cap it (`-m` used to be ignored with `-b`, and `-i` refused). `-b -m 0` therefore means no mismatches, indels only, which is much slower: about 29 s for 100k human peptides, against 2.4 s for plain `-b` and 1.3 s for an exact search. The same holds in Python for `best_match=True, max_mismatches=0`, which scripts often passed because 0 was the default. Exact only is `-b -m 0 -i 0`.
* **Best match has new columns**: `Mutations`, `Mutation Type` and `Mutated Positions` replace `Mismatches` / `Mutated Positions`. A peptide with no match, whose row used to have empty match columns and `[]`, now reads `no match` in `Mutation Type`, with `Mutated Positions` empty. Rows come in query order, where matched peptides used to come first. CSV parsers expecting the old header need updating.
* **Best match on discontinuous epitopes** gives each epitope one row, its fewest mismatches with no ceiling unless `-m` sets one, or a `no match` row. It used to return every hit within `-m`, one row each.
* **Indel search order**: queries come back in the order given, each with its forward hits listed by protein, in FASTA order, then position. Reverse rows are new (see Short Targets).
* **Counts** take `max_indels` (level column `Indels`), give a peptide with no hit a row with Count 0, and include the reverse hits in `Count`, which is split into `Forward` and `Reverse`.
* **Unsearchable queries** (empty, whitespace, `>` in a text file, non-ASCII in a list or text file, an epitope position below 1) are set aside with a warning and reported as misses.
* **Terminal lines changed** (see Terminal Output); a script that parses them needs updating.

### Citation

If you use PEPMatch in your research, please cite:

Marrama D, Chronister WD, Westernberg L, et al. PEPMatch: a tool to identify short peptide sequence matches in large sets of proteins. *BMC Bioinformatics*. 2023;24(1):485. Published 2023 Dec 18. doi:10.1186/s12859-023-05606-4
