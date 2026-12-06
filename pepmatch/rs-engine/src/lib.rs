//! PyO3 boundary: thin wrappers over `preprocess` (build a .pepidx) and `matching` (query
//! one). Results are returned as tuples of parallel Vecs so matcher.py can feed each one
//! straight into a polars Series instead of building per-row objects.

use pyo3::prelude::*;

mod preprocess;
// `match` is a Rust keyword, so the file cannot be a module name; import it under an alias.
#[path = "match.rs"]
mod matching;

#[pyfunction]
fn rs_version() -> &'static str {
    "0.1.0"
}

#[pyfunction]
fn rs_preprocess(fasta_path: &str, k: usize, output_path: &str) {
    preprocess::run(fasta_path, k, output_path);
}

fn value_error(e: String) -> PyErr {
    pyo3::exceptions::PyValueError::new_err(e)
}

/// Search `peptides` against the indexes at `pepidx_paths`: peptide i against
/// `pepidx_paths[slots[i]]`, or all against the first when `slots` is omitted. Returns the
/// result columns, rows in query order, and the slot of the index that found each row.
#[pyfunction]
#[pyo3(signature = (pepidx_paths, peptides, max_mismatches, slots=None))]
fn rs_match(pepidx_paths: Vec<String>, peptides: Vec<(String, String)>, max_mismatches: usize, slots: Option<Vec<u8>>) -> PyResult<matching::SlotColumns> {
    matching::run(pepidx_paths, peptides, max_mismatches, slots).map_err(value_error)
}

/// Every protein each epitope matches within `max_mismatches`.
#[pyfunction]
fn rs_discontinuous(pepidx_path: &str, epitopes: Vec<(String, Vec<(char, usize)>)>, max_mismatches: usize) -> matching::Columns {
    matching::run_discontinuous(pepidx_path, epitopes, max_mismatches)
}

/// Best match: each epitope's fewest-mismatch proteins, as (epitope number, protein number, mismatches).
#[pyfunction]
fn rs_discontinuous_fewest(pepidx_path: &str, epitopes: Vec<Vec<(char, usize)>>, max_mismatches: usize) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
    matching::run_discontinuous_fewest(pepidx_path, epitopes, max_mismatches)
}

/// Best match: one row per (Query ID, epitope), in order; epitope `winners[i]` matched in
/// protein `proteins[i]`, the rest miss rows (see matching::run_discontinuous_rows).
#[pyfunction]
fn rs_discontinuous_rows(
    pepidx_path: &str, epitopes: Vec<(String, Vec<(char, usize)>)>, winners: Vec<u32>, proteins: Vec<u32>,
) -> PyResult<matching::Columns> {
    matching::run_discontinuous_rows(pepidx_path, epitopes, winners, proteins).map_err(value_error)
}

/// Metadata for `protein_nums` (1-based FASTA ordinals in this index), or for every protein
/// when it is omitted. A number outside the index raises `ValueError`.
#[pyfunction]
#[pyo3(signature = (pepidx_path, protein_nums=None))]
fn rs_metadata(pepidx_path: &str, protein_nums: Option<Vec<u32>>) -> PyResult<matching::MetaColumns> {
    matching::run_metadata(pepidx_path, protein_nums).map_err(value_error)
}

/// Proteins with `min_len <= length < max_len` in this index, as (protein numbers, sequences).
#[pyfunction]
fn rs_short_proteins(pepidx_path: &str, min_len: usize, max_len: usize) -> (Vec<u32>, Vec<String>) {
    matching::run_short_proteins(pepidx_path, min_len, max_len)
}

/// (length, count) for proteins with `min_len <= length < max_len` in this index, ascending.
#[pyfunction]
fn rs_short_lengths(pepidx_path: &str, min_len: usize, max_len: usize) -> Vec<(usize, u64)> {
    matching::run_short_lengths(pepidx_path, min_len, max_len)
}

/// The reverse search's index of the queries at one k, dropped with this object: protein n + 1
/// is sequences[n]. Built in memory; past `sort_limit` k-mer occurrences (default: where
/// preprocessing turns to its batched build) it is written to `spill_path` instead, when one
/// is given, and mapped from there -- the caller removes that file once this object is gone.
#[pyclass(frozen)]
struct QueriesIndex {
    index: matching::PepIndex,
}

#[pyfunction]
#[pyo3(signature = (sequences, k, spill_path=None, sort_limit=None))]
fn rs_queries_index(
    py: Python<'_>, sequences: Vec<String>, k: usize, spill_path: Option<String>, sort_limit: Option<usize>,
) -> PyResult<QueriesIndex> {
    let index = py.allow_threads(|| matching::PepIndex::for_queries(&sequences, k, spill_path.as_deref(), sort_limit));
    Ok(QueriesIndex { index: index.map_err(value_error)? })
}

/// Searches the proteins of `proteome_path` with `min_len <= length < max_len` against the
/// queries index and returns only the hits (see matching::run_short_target_match).
#[pyfunction]
fn rs_short_target_match(
    proteome_path: &str, queries: &QueriesIndex, min_len: usize, max_len: usize, edits: usize, indels: bool,
) -> matching::ShortHitColumns {
    matching::run_short_target_match(proteome_path, &queries.index, min_len, max_len, edits, indels)
}

/// Reverse hits tallied per (query, edits), without keeping any (see
/// matching::run_short_target_counts).
#[pyfunction]
fn rs_short_target_counts(
    proteome_path: &str, queries: &QueriesIndex, min_len: usize, max_len: usize, edits: usize, indels: bool,
    chance_residues: usize,
) -> matching::ShortCountColumns {
    matching::run_short_target_counts(proteome_path, &queries.index, min_len, max_len, edits, indels, chance_residues)
}

/// Hits per (peptide, mismatch or indel level), rows in query order, one row with no level and
/// Count 0 for a peptide with no hits; indexes chosen as in rs_match (rs_indel_match with `indels`).
#[pyfunction]
#[pyo3(signature = (pepidx_paths, peptides, edits, slots=None, indels=false))]
fn rs_match_counts(
    pepidx_paths: Vec<String>,
    peptides: Vec<(String, String)>,
    edits: usize,
    slots: Option<Vec<u8>>,
    indels: bool,
) -> PyResult<matching::CountColumns> {
    matching::run_counts(pepidx_paths, peptides, edits, indels, slots).map_err(value_error)
}

/// Indel search; indexes chosen and results returned as in rs_match.
#[pyfunction]
#[pyo3(signature = (pepidx_paths, peptides, indels_allowed, slots=None))]
fn rs_indel_match(pepidx_paths: Vec<String>, peptides: Vec<(String, String)>, indels_allowed: usize, slots: Option<Vec<u8>>) -> PyResult<matching::SlotColumns> {
    matching::run_indel(pepidx_paths, peptides, indels_allowed, slots).map_err(value_error)
}

/// The Indel Positions text for each (query, matched) pair, as the indel search reports it.
#[pyfunction]
fn rs_indel_positions(pairs: Vec<(String, String)>) -> Vec<String> {
    pairs.iter().map(|(q, m)| matching::indel_positions(q.as_bytes(), m.as_bytes())).collect()
}

/// A reverse hit's edit positions for each (query window, entry, window start), numbered along
/// the query as the short-target search reports them (matching::reverse_positions).
#[pyfunction]
fn rs_reverse_positions(hits: Vec<(String, String, usize)>, indels: bool) -> Vec<String> {
    hits.iter().map(|(window, entry, start)| matching::reverse_positions(window, entry, *start, indels)).collect()
}

#[pymodule]
fn _rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(rs_version, m)?)?;
    m.add_function(wrap_pyfunction!(rs_preprocess, m)?)?;
    m.add_function(wrap_pyfunction!(rs_match, m)?)?;
    m.add_function(wrap_pyfunction!(rs_discontinuous, m)?)?;
    m.add_function(wrap_pyfunction!(rs_discontinuous_fewest, m)?)?;
    m.add_function(wrap_pyfunction!(rs_discontinuous_rows, m)?)?;
    m.add_function(wrap_pyfunction!(rs_metadata, m)?)?;
    m.add_function(wrap_pyfunction!(rs_short_proteins, m)?)?;
    m.add_function(wrap_pyfunction!(rs_short_lengths, m)?)?;
    m.add_class::<QueriesIndex>()?;
    m.add_function(wrap_pyfunction!(rs_queries_index, m)?)?;
    m.add_function(wrap_pyfunction!(rs_short_target_match, m)?)?;
    m.add_function(wrap_pyfunction!(rs_short_target_counts, m)?)?;
    m.add_function(wrap_pyfunction!(rs_match_counts, m)?)?;
    m.add_function(wrap_pyfunction!(rs_indel_match, m)?)?;
    m.add_function(wrap_pyfunction!(rs_indel_positions, m)?)?;
    m.add_function(wrap_pyfunction!(rs_reverse_positions, m)?)?;
    Ok(())
}
