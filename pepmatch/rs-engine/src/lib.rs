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
#[pyo3(signature = (fasta_path, k, output_path, max_slice_occurrences=None))]
fn rs_preprocess(fasta_path: &str, k: usize, output_path: &str, max_slice_occurrences: Option<usize>) {
    preprocess::run(fasta_path, k, output_path, max_slice_occurrences);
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

#[pyfunction]
fn rs_discontinuous(pepidx_path: &str, epitopes: Vec<(String, Vec<(char, usize)>)>, max_mismatches: usize) -> matching::Columns {
    matching::run_discontinuous(pepidx_path, epitopes, max_mismatches)
}

/// Metadata for `protein_nums` (1-based FASTA ordinals in this index), or for every protein
/// when it is omitted. A number outside the index raises `ValueError`.
#[pyfunction]
#[pyo3(signature = (pepidx_path, protein_nums=None))]
fn rs_metadata(pepidx_path: &str, protein_nums: Option<Vec<u32>>) -> PyResult<matching::MetaColumns> {
    matching::run_metadata(pepidx_path, protein_nums).map_err(value_error)
}

/// Hits per (peptide, mismatch level), rows in query order; indexes chosen as in rs_match.
#[pyfunction]
#[pyo3(signature = (pepidx_paths, peptides, max_mismatches, slots=None))]
fn rs_match_counts(pepidx_paths: Vec<String>, peptides: Vec<(String, String)>, max_mismatches: usize, slots: Option<Vec<u8>>) -> PyResult<matching::CountColumns> {
    matching::run_counts(pepidx_paths, peptides, max_mismatches, slots).map_err(value_error)
}

/// Indel search; indexes chosen and results returned as in rs_match.
#[pyfunction]
#[pyo3(signature = (pepidx_paths, peptides, indels_allowed, slots=None))]
fn rs_indel_match(pepidx_paths: Vec<String>, peptides: Vec<(String, String)>, indels_allowed: usize, slots: Option<Vec<u8>>) -> PyResult<matching::SlotColumns> {
    matching::run_indel(pepidx_paths, peptides, indels_allowed, slots).map_err(value_error)
}

#[pymodule]
fn _rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(rs_version, m)?)?;
    m.add_function(wrap_pyfunction!(rs_preprocess, m)?)?;
    m.add_function(wrap_pyfunction!(rs_match, m)?)?;
    m.add_function(wrap_pyfunction!(rs_discontinuous, m)?)?;
    m.add_function(wrap_pyfunction!(rs_metadata, m)?)?;
    m.add_function(wrap_pyfunction!(rs_match_counts, m)?)?;
    m.add_function(wrap_pyfunction!(rs_indel_match, m)?)?;
    Ok(())
}
