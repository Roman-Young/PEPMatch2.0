//! Query side: reads a `.pepidx` and reports where peptides occur. The index is mmapped and
//! never copied, so searching is slicing into that mapping. Search modes: exact, mismatch
//! (Hamming), indel, discontinuous, counts-only variants of the mismatch and indel paths, and
//! the reverse (short-target) search of proteome entries against an index of the queries.

use memmap2::Mmap;
use rayon::prelude::*;
use std::collections::HashSet;
use std::fs::File;

// Both must match preprocess.rs. HEADER_SIZE is the byte width of the header fields:
// magic, k, protein count, sequence length, k-mer count, positions, metadata length.
const PROTEIN_INDEX_MULTIPLIER: u64 = 100_000_000;
const HEADER_SIZE: usize = 8 + 1 + 4 + 8 + 8 + 8 + 8;

/// An index's bytes: a file mapped into memory, or (the reverse search's index of the queries)
/// a buffer built in memory. Either reads as one byte slice.
enum IndexBytes {
    Mapped(Mmap),
    Owned(Vec<u8>),
}

impl std::ops::Deref for IndexBytes {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match self {
            IndexBytes::Mapped(m) => m,
            IndexBytes::Owned(v) => v,
        }
    }
}

pub(crate) struct PepIndex {
    mmap: IndexBytes,
    k: usize,
    num_proteins: usize,
    seq_offset: usize,
    seq_len: usize,
    protein_offsets_offset: usize,
    metadata_offsets_offset: usize,
    metadata_offset: usize,
    kmer_offsets_offset: usize,
    kmer_data_offset: usize,
    num_kmers: usize,
}

// Sound because the bytes (a read-only mapping, or a buffer built once) are never mutated;
// the rayon workers in `run*` only read them.
unsafe impl Sync for PepIndex {}

impl PepIndex {
    fn open(path: &str) -> Self {
        let file = File::open(path).expect("Cannot open .pepidx file");
        let mmap = unsafe { Mmap::map(&file).expect("Cannot mmap file") };
        Self::from_bytes(IndexBytes::Mapped(mmap))
    }

    /// The reverse search's index of `sequences` at k-mer size `k` (preprocess::queries_index):
    /// protein n + 1 is sequences[n]. Held in memory, or, past the occurrence limit, written to
    /// `spill_path` by the batched build and mapped from there.
    pub(crate) fn for_queries(
        sequences: &[String], k: usize, spill_path: Option<&str>, limit: Option<usize>,
    ) -> Result<Self, String> {
        Ok(match crate::preprocess::queries_index(sequences, k, spill_path, limit)? {
            Some(bytes) => Self::from_bytes(IndexBytes::Owned(bytes)),
            None => Self::open(spill_path.expect("an index is spilled only to a given path")),
        })
    }

    fn from_bytes(mmap: IndexBytes) -> Self {
        let mut pos = 8;
        let k = mmap[pos] as usize;
        pos += 1;
        let num_proteins = u32::from_le_bytes(mmap[pos..pos + 4].try_into().unwrap()) as usize;
        pos += 4;
        let seq_len = u64::from_le_bytes(mmap[pos..pos + 8].try_into().unwrap()) as usize;
        pos += 8;
        let num_kmers = u64::from_le_bytes(mmap[pos..pos + 8].try_into().unwrap()) as usize;
        pos += 8;
        let _total_positions = u64::from_le_bytes(mmap[pos..pos + 8].try_into().unwrap());
        pos += 8;
        let metadata_buf_len = u64::from_le_bytes(mmap[pos..pos + 8].try_into().unwrap()) as usize;

        let seq_offset = HEADER_SIZE;
        let protein_offsets_offset = seq_offset + seq_len;
        let metadata_offsets_offset = protein_offsets_offset + num_proteins * 8;
        let metadata_offset = metadata_offsets_offset + num_proteins * 8;
        let kmer_offsets_offset = metadata_offset + metadata_buf_len;
        let kmer_data_offset = kmer_offsets_offset + num_kmers * 8;

        PepIndex {
            mmap, k, num_proteins, seq_offset, seq_len,
            protein_offsets_offset, metadata_offsets_offset,
            metadata_offset, kmer_offsets_offset, kmer_data_offset, num_kmers,
        }
    }

    fn protein_offset(&self, protein_number: usize) -> u64 {
        let pos = self.protein_offsets_offset + (protein_number - 1) * 8;
        u64::from_le_bytes(self.mmap[pos..pos + 8].try_into().unwrap())
    }

    /// (start, end) of a protein within the concatenated sequences.
    fn protein_bounds(&self, protein_number: usize) -> (usize, usize) {
        let base = self.protein_offset(protein_number) as usize;
        let end = if protein_number < self.num_proteins {
            self.protein_offset(protein_number + 1) as usize
        } else {
            self.seq_len
        };
        (base, end)
    }

    /// The `len` residues of a protein from `position`, or None unless they all lie inside
    /// THIS protein: proteins are stored end to end, so a window past this one's last residue
    /// would silently read the next protein's sequence and report it as a hit here.
    fn window(&self, protein_number: usize, position: usize, len: usize) -> Option<&[u8]> {
        if protein_number == 0 || protein_number > self.num_proteins {
            return None;
        }
        let (base, end) = self.protein_bounds(protein_number);
        if position + len > end - base {
            return None;
        }
        let start = self.seq_offset + base + position;
        Some(&self.mmap[start..start + len])
    }

    /// The offset table entry for k-mer `i` points at
    /// `[k bytes of k-mer][u32 count][count * u64 encoded position]` in the k-mer data.
    fn kmer_offset(&self, kmer_index: usize) -> usize {
        let pos = self.kmer_offsets_offset + kmer_index * 8;
        u64::from_le_bytes(self.mmap[pos..pos + 8].try_into().unwrap()) as usize
    }

    fn kmer_at(&self, kmer_index: usize) -> &[u8] {
        let offset = self.kmer_data_offset + self.kmer_offset(kmer_index);
        &self.mmap[offset..offset + self.k]
    }

    fn positions_at(&self, kmer_index: usize) -> &[u8] {
        let offset = self.kmer_data_offset + self.kmer_offset(kmer_index) + self.k;
        let count = u32::from_le_bytes(self.mmap[offset..offset + 4].try_into().unwrap()) as usize;
        let data_start = offset + 4;
        &self.mmap[data_start..data_start + count * 8]
    }

    /// Binary search on raw bytes, which works because preprocess wrote the k-mers sorted and
    /// all exactly k long.
    fn lookup(&self, kmer: &[u8]) -> Option<Vec<u64>> {
        let mut lo = 0usize;
        let mut hi = self.num_kmers;

        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let mid_kmer = self.kmer_at(mid);
            match mid_kmer.cmp(kmer) {
                std::cmp::Ordering::Equal => {
                    let pos_bytes = self.positions_at(mid);
                    let count = pos_bytes.len() / 8;
                    let mut positions = Vec::with_capacity(count);
                    for i in 0..count {
                        let idx = u64::from_le_bytes(
                            pos_bytes[i * 8..(i + 1) * 8].try_into().unwrap(),
                        );
                        positions.push(idx);
                    }
                    return Some(positions);
                }
                std::cmp::Ordering::Less => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
            }
        }
        None
    }

    /// Position count for a k-mer without materializing the positions -- used by the
    /// seed picker to compare tile selectivity cheaply. Same binary search as
    /// lookup; reads only the u32 count. Absent k-mer -> 0 (a tile occurring nowhere is the
    /// most selective seed possible: it anchors no candidates).
    fn seed_count(&self, kmer: &[u8]) -> usize {
        let mut lo = 0usize;
        let mut hi = self.num_kmers;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            match self.kmer_at(mid).cmp(kmer) {
                std::cmp::Ordering::Equal => return self.positions_at(mid).len() / 8,
                std::cmp::Ordering::Less => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
            }
        }
        0
    }

    fn read_metadata_str(&self, pos: usize) -> (&str, usize) {
        let len = u16::from_le_bytes(self.mmap[pos..pos + 2].try_into().unwrap()) as usize;
        let s = std::str::from_utf8(&self.mmap[pos + 2..pos + 2 + len]).unwrap_or("");
        (s, pos + 2 + len)
    }

    /// In preprocess's write order: id, name, species, taxon, gene, PE level, sequence
    /// version, gene priority, swissprot.
    fn get_metadata(&self, protein_number: usize) -> [String; 9] {
        let offset_pos = self.metadata_offsets_offset + (protein_number - 1) * 8;
        let meta_rel = u64::from_le_bytes(
            self.mmap[offset_pos..offset_pos + 8].try_into().unwrap(),
        ) as usize;
        let mut pos = self.metadata_offset + meta_rel;

        let mut fields: [String; 9] = Default::default();
        for field in fields.iter_mut() {
            let (s, next) = self.read_metadata_str(pos);
            *field = s.to_string();
            pos = next;
        }
        fields
    }
}

/// The seed offsets of the full seeding: disjoint tiles when k divides the length, every
/// offset otherwise.
fn full_seed_offsets(len: usize, k: usize) -> impl Iterator<Item = usize> {
    let step = if len % k == 0 { k } else { 1 };
    (0..=len - k).step_by(step)
}

/// Search core for exact and mismatch search, shared by the row and counts-only paths: calls
/// `found(encoded start, mismatches, protein window)` once per distinct proteome window within
/// `max_mismatches` of the peptide (0 for exact search).
///
/// Seeding relies on the pigeonhole principle: a peptide holding max_mismatches + 1 disjoint
/// k-mers has at least one of them untouched in any match, so those seeds find every match
/// (see pigeonhole_seeds). A shorter peptide has no such guarantee and is seeded at every
/// tile, or every offset when k does not divide its length. A candidate is verified with one
/// bounds lookup for its whole window and a plain comparison that stops once the budget is
/// blown; a window that would run off its protein is rejected. When the one seed is the whole
/// peptide (exact search at k = its length), every occurrence of it is a match as it stands.
fn for_each_mismatch_hit<'a>(
    pep_bytes: &'a [u8],
    k: usize,
    max_mismatches: usize,
    index: &'a PepIndex,
    mut found: impl FnMut(u64, usize, &'a [u8]),
) {
    let peptide_len = pep_bytes.len();
    if peptide_len < k {
        return;
    }
    if peptide_len == k {
        // k-mers never span two proteins, so each occurrence lies inside its protein.
        for start in index.lookup(pep_bytes).unwrap_or_default() {
            found(start, 0, pep_bytes);
        }
        return;
    }
    let seeds: Vec<usize> = if peptide_len >= k * (max_mismatches + 1) {
        pigeonhole_seeds(pep_bytes, k, max_mismatches, index).into_iter().map(|(_, idx)| idx).collect()
    } else {
        full_seed_offsets(peptide_len, k).collect()
    };
    let mut seen: HashSet<u64> = HashSet::new();

    for idx in seeds {
        let Some(positions) = index.lookup(&pep_bytes[idx..idx + k]) else { continue };
        for kmer_hit in positions {
            let position = (kmer_hit % PROTEIN_INDEX_MULTIPLIER) as usize;
            if position < idx {
                continue;
            }
            let protein_number = (kmer_hit / PROTEIN_INDEX_MULTIPLIER) as usize;
            let Some(window) = index.window(protein_number, position - idx, peptide_len) else { continue };
            let mut mismatches = 0;
            for (a, b) in window.iter().zip(pep_bytes) {
                if a != b {
                    mismatches += 1;
                    if mismatches > max_mismatches {
                        break;
                    }
                }
            }
            if mismatches > max_mismatches {
                continue;
            }
            // Several seeds in one peptide imply the same start; report it once.
            let start = kmer_hit - idx as u64;
            if seen.insert(start) {
                found(start, mismatches, window);
            }
        }
    }
}

/// Exact or mismatch search -> (matched sequence, mismatch count, encoded start) per hit.
///
/// Rows keep the order of the full seeding: by the first of its seeds a hit contains exactly,
/// then by position. That order does not depend on which seeds were actually looked up (the
/// rarest ones), so the rows, and best match's pick among full ties, are the same whatever
/// the proteome's k-mer counts. An exact hit contains every seed, so exact rows are in
/// position order, as one seed's positions already are.
fn mismatch_match<'a>(peptide: &'a str, k: usize, max_mismatches: usize, index: &'a PepIndex) -> Vec<(&'a [u8], usize, u64)> {
    let pep_bytes = peptide.as_bytes();
    let mut hits: Vec<(usize, u64, usize, &[u8])> = Vec::new();
    for_each_mismatch_hit(pep_bytes, k, max_mismatches, index, |start, mismatches, window| {
        let first_seed = if mismatches == 0 {
            0
        } else {
            full_seed_offsets(pep_bytes.len(), k)
                .find(|&idx| window[idx..idx + k] == pep_bytes[idx..idx + k])
                .expect("a hit contains at least one seed of the full seeding")
        };
        hits.push((first_seed, start, mismatches, window));
    });
    if max_mismatches > 0 {
        hits.sort_unstable_by_key(|&(first_seed, start, _, _)| (first_seed, start));
    }
    hits.into_iter().map(|(_, start, mismatches, window)| (window, mismatches, start)).collect()
}

struct HitRecord {
    query_id: String,
    query_seq: String,
    matched: Option<String>,
    protein_num: Option<u32>,
    mismatches: Option<i64>,
    mutated: String,
    idx_start: Option<i64>,
    idx_end: Option<i64>,
}

fn mutated_positions(peptide: &str, matched: &str) -> String {
    let v: Vec<String> = peptide.as_bytes().iter()
        .zip(matched.as_bytes())
        .enumerate()
        .filter(|(_, (a, b))| a != b)
        .map(|(i, _)| (i + 1).to_string())
        .collect();
    format!("[{}]", v.join(", "))
}

/// Every valid placement of the edits that turn `query` into `matched` (deletions when
/// `matched` is shorter, insertions when it is longer), each a list of (1-based query
/// position, residue) per edit, in lexicographic order. A port of tests/indel_reference._indel_placements,
/// which stays in Python as the reference the tests hold this to: query-terminal deletions
/// and boundary insertions are barred, and an inserted residue's position counts the query
/// residues before it. See there for how the agreement runs replace trying every combination.
fn indel_placements<T: Copy + PartialEq>(query: &[T], matched: &[T]) -> Vec<Vec<(usize, T)>> {
    let n = query.len().abs_diff(matched.len());
    if n == 0 {
        return Vec::new();
    }
    let (longer, shorter) = if matched.len() < query.len() { (query, matched) } else { (matched, query) };
    let mut combos: Vec<Vec<usize>> = Vec::new();
    if n == 1 {
        // Signed: a 1-residue `longer` makes the upper end -1, an empty range, as in Python.
        let big = longer.len() as isize;
        let mut prefix: isize = 0;
        while prefix < big - 1 && longer[prefix as usize] == shorter[prefix as usize] {
            prefix += 1;
        }
        let mut suffix: isize = 0;
        while suffix < big - 1 && longer[(big - 1 - suffix) as usize] == shorter[(big - 2 - suffix) as usize] {
            suffix += 1;
        }
        for c in (big - 1 - suffix).max(1)..=prefix.min(big - 2) {
            combos.push(vec![c as usize]);
        }
    } else {
        // runs[s][x]: consecutive positions from x where longer[y + s] == shorter[y].
        let big = longer.len();
        let runs: Vec<Vec<usize>> = (0..=n)
            .map(|s| {
                let mut run = vec![0usize; big + 1];
                for x in (0..shorter.len()).rev() {
                    if x + s < big && longer[x + s] == shorter[x] {
                        run[x] = run[x + 1] + 1;
                    }
                }
                run
            })
            .collect();
        place_edits(0, 0, n, big, &runs, &mut Vec::with_capacity(n), &mut combos);
    }
    if matched.len() < query.len() {
        combos.into_iter().map(|combo| combo.into_iter().map(|i| (i + 1, query[i])).collect()).collect()
    } else {
        combos
            .into_iter()
            .map(|combo| combo.into_iter().enumerate().map(|(u, k)| (k - u + 1, matched[k])).collect())
            .collect()
    }
}

/// The recursion of tests/indel_reference._indel_placements: edit `t` goes at some c from `start`, never an
/// end residue (the terminal rule), while stretch t still agrees; the last stretch must reach
/// the end. Each edit lands at least one past the last, so `start - t` never underflows.
fn place_edits(
    t: usize, start: usize, n: usize, big: usize, runs: &[Vec<usize>],
    combo: &mut Vec<usize>, combos: &mut Vec<Vec<usize>>,
) {
    if t == n {
        if runs[n][start - n] >= big - start {
            combos.push(combo.clone());
        }
        return;
    }
    for c in start.max(1)..big.saturating_sub(1) {
        if c - start > runs[t][start - t] {
            break;
        }
        combo.push(c);
        place_edits(t + 1, c + 1, n, big, runs, combo, combos);
        combo.pop();
    }
}

/// Entries of the Indel Positions column as (kind, residues, low, high), a port of
/// tests/indel_reference._indel_edits: one edit is one position range; two edits at one site are one chunk,
/// ranged across the starts that remove the same residues; two apart each get their own range.
/// The search allows at most two indels. Generic over the residue type: bytes for the forward
/// search, characters where reverse_positions needs them.
fn indel_edits<T: Copy + Ord>(query: &[T], matched: &[T]) -> Vec<(u8, Vec<T>, usize, usize)> {
    let placements = indel_placements(query, matched);
    if placements.is_empty() {
        return Vec::new();
    }
    let kind = if matched.len() < query.len() { b'd' } else { b'i' };
    let range = |slot: usize| {
        let positions = placements.iter().map(|p| p[slot].0);
        (positions.clone().min().unwrap(), positions.max().unwrap())
    };
    if placements[0].len() == 1 {
        let (low, high) = range(0);
        return vec![(kind, vec![placements[0][0].1], low, high)];
    }
    let mut chunks: Vec<(usize, Vec<T>)> = placements
        .iter()
        .filter(|p| if kind == b'd' { p[1].0 == p[0].0 + 1 } else { p[1].0 == p[0].0 })
        .map(|p| (p[0].0, vec![p[0].1, p[1].1]))
        .collect();
    chunks.sort();
    chunks.dedup();
    if !chunks.is_empty() {
        let mut entries: Vec<(u8, Vec<T>, usize, usize)> = Vec::new();
        for (start, residues) in chunks {
            match entries.last_mut() {
                Some(last) if last.1 == residues && last.3 + 1 == start => last.3 = start,
                _ => entries.push((kind, residues, start, start)),
            }
        }
        return entries;
    }
    (0..2)
        .map(|slot| {
            let (low, high) = range(slot);
            (kind, vec![placements[0][slot].1], low, high)
        })
        .collect()
}

/// The Indel Positions text for a hit, e.g. `d: A[6]`, `d: AA[2,4]`, `d: C[3], d: E[5]`, or `[]`
/// for an exact match; a port of tests/indel_reference.format_indel_positions (without its offset). More than
/// two edits is `[]`: the search never allows it, the format only describes one or two, and
/// listing the placements grows as C(L, n).
pub(crate) fn indel_positions(query: &[u8], matched: &[u8]) -> String {
    indel_positions_at(query, matched, 0, |residues| String::from_utf8_lossy(residues).into_owned())
}

/// indel_positions with every position shifted by `offset`, as format_indel_positions(query,
/// matched, offset), for residues of any type that `text` can write.
fn indel_positions_at<T: Copy + Ord>(query: &[T], matched: &[T], offset: usize, text: impl Fn(&[T]) -> String) -> String {
    if query.len().abs_diff(matched.len()) > 2 {
        return String::from("[]");
    }
    let edits = indel_edits(query, matched);
    if edits.is_empty() {
        return String::from("[]");
    }
    edits
        .iter()
        .map(|(kind, residues, low, high)| {
            let residues = text(residues);
            if low == high {
                format!("{}: {}[{}]", *kind as char, residues, low + offset)
            } else {
                format!("{}: {}[{},{}]", *kind as char, residues, low + offset, high + offset)
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// A reverse hit's edit positions, numbered along the whole query: `window` is the stretch of
/// the query the entry aligned to, starting at 1-based `start`. Mismatches list the places that
/// differ, e.g. `[7, 9]`. Indels are labelled on the window, so an ambiguous repeat range stays
/// inside it, then shifted to count from the query's first residue. Residues compare as
/// characters, as in the Python this replaces (bytes when both are ASCII, which is the same).
/// `start` is 1-based, so at least 1 for any hit; 0 is read as 1 rather than wrapping.
pub(crate) fn reverse_positions(window: &str, entry: &str, start: usize, indels: bool) -> String {
    if !indels {
        let v: Vec<String> = window
            .chars()
            .zip(entry.chars())
            .enumerate()
            .filter(|(_, (a, b))| a != b)
            .map(|(i, _)| (start + i).to_string())
            .collect();
        return format!("[{}]", v.join(", "));
    }
    if window.is_ascii() && entry.is_ascii() {
        indel_positions_at(window.as_bytes(), entry.as_bytes(), start.saturating_sub(1), |r| String::from_utf8_lossy(r).into_owned())
    } else {
        let (window, entry): (Vec<char>, Vec<char>) = (window.chars().collect(), entry.chars().collect());
        indel_positions_at(&window, &entry, start.saturating_sub(1), |r| r.iter().collect())
    }
}

/// Reported coordinates are 1-based and inclusive.
fn hit_record(query_id: &str, peptide: &str, matched_seq: &str, mismatches: usize, encoded_start: u64) -> HitRecord {
    let protein_number = (encoded_start / PROTEIN_INDEX_MULTIPLIER) as u32;
    let position = (encoded_start % PROTEIN_INDEX_MULTIPLIER) as usize;
    HitRecord {
        query_id: query_id.to_string(),
        query_seq: peptide.to_string(),
        matched: Some(matched_seq.to_string()),
        protein_num: Some(protein_number),
        mismatches: Some(mismatches as i64),
        mutated: mutated_positions(peptide, matched_seq),
        idx_start: Some((position + 1) as i64),
        idx_end: Some((position + peptide.len()) as i64),
    }
}

fn miss_record(query_id: &str, peptide: &str) -> HitRecord {
    HitRecord {
        query_id: query_id.to_string(),
        query_seq: peptide.to_string(),
        matched: None,
        protein_num: None,
        mismatches: None,
        mutated: String::from("[]"),
        idx_start: None,
        idx_end: None,
    }
}

fn search_peptide(query_id: &str, peptide: &str, k: usize, max_mismatches: usize, index: &PepIndex) -> Vec<HitRecord> {
    let hits = mismatch_match(peptide, k, max_mismatches, index);
    if hits.is_empty() {
        return vec![miss_record(query_id, peptide)];
    }
    hits.iter()
        .map(|&(matched, mm, start)| hit_record(query_id, peptide, &String::from_utf8_lossy(matched), mm, start))
        .collect()
}

pub(crate) type Columns = (
    Vec<String>, Vec<String>, Vec<Option<String>>, Vec<Option<u32>>,
    Vec<Option<i64>>, Vec<String>, Vec<Option<i64>>, Vec<Option<i64>>,
);

pub(crate) type MetaColumns = (
    Vec<u32>, Vec<String>, Vec<String>, Vec<String>, Vec<String>,
    Vec<String>, Vec<String>, Vec<String>, Vec<String>, Vec<String>,
);

fn unzip_records(records: Vec<HitRecord>) -> Columns {
    let n = records.len();
    let mut qid = Vec::with_capacity(n);
    let mut qseq = Vec::with_capacity(n);
    let mut matched = Vec::with_capacity(n);
    let mut pnum = Vec::with_capacity(n);
    let mut mm = Vec::with_capacity(n);
    let mut mutated = Vec::with_capacity(n);
    let mut s = Vec::with_capacity(n);
    let mut e = Vec::with_capacity(n);
    for r in records {
        qid.push(r.query_id);
        qseq.push(r.query_seq);
        matched.push(r.matched);
        pnum.push(r.protein_num);
        mm.push(r.mismatches);
        mutated.push(r.mutated);
        s.push(r.idx_start);
        e.push(r.idx_end);
    }
    (qid, qseq, matched, pnum, mm, mutated, s, e)
}

/// The mismatches of `residues` (1-based positions) in the protein at `base..base + len`, or
/// None when a position lies outside it or the count passes `budget`.
fn epitope_mismatches(seq: &[u8], base: usize, len: usize, residues: &[(char, usize)], budget: usize) -> Option<usize> {
    let mut mismatches = 0;
    for &(residue, position) in residues {
        if position == 0 || position > len {
            return None;
        }
        if seq[base + position - 1] as char != residue {
            mismatches += 1;
            if mismatches > budget {
                return None;
            }
        }
    }
    Some(mismatches)
}

fn epitope_text(residues: &[(char, usize)]) -> String {
    residues.iter().map(|(r, p)| format!("{}{}", r, p)).collect::<Vec<_>>().join(", ")
}

/// The row for an epitope matched in protein `pn` (at `base` in the sequence block).
fn epitope_record(query_id: &str, query_str: &str, residues: &[(char, usize)], seq: &[u8], base: usize, pn: usize, mismatches: usize) -> HitRecord {
    let matched_str: String = residues.iter()
        .map(|&(_, p)| format!("{}{}", seq[base + p - 1] as char, p))
        .collect::<Vec<_>>()
        .join(", ");
    let mutated: Vec<String> = residues.iter()
        .filter(|&&(r, p)| seq[base + p - 1] as char != r)
        .map(|&(_, p)| p.to_string())
        .collect();
    HitRecord {
        query_id: query_id.to_string(),
        query_seq: query_str.to_string(),
        matched: Some(matched_str),
        protein_num: Some(pn as u32),
        mismatches: Some(mismatches as i64),
        mutated: format!("[{}]", mutated.join(", ")),
        idx_start: residues.first().map(|&(_, p)| p as i64),
        idx_end: residues.last().map(|&(_, p)| p as i64),
    }
}

fn protein_span(index: &PepIndex, pn: usize) -> (usize, usize) {
    let base = index.protein_offset(pn) as usize;
    let end = if pn < index.num_proteins { index.protein_offset(pn + 1) as usize } else { index.seq_len };
    (base, end - base)
}

/// Discontinuous search: queries are (residue, 1-based position) constraints with no
/// contiguous k-mer to look up, so this scans every protein, touching only the requested
/// positions in each.
pub(crate) fn run_discontinuous(
    pepidx_path: &str,
    epitopes: Vec<(String, Vec<(char, usize)>)>,
    max_mismatches: usize,
) -> Columns {
    let index = PepIndex::open(pepidx_path);
    let seq = &index.mmap[index.seq_offset..index.seq_offset + index.seq_len];
    let mut records: Vec<HitRecord> = Vec::new();
    for (query_id, residues) in &epitopes {
        let query_str = epitope_text(residues);
        let before = records.len();
        for pn in 1..=index.num_proteins {
            let (base, len) = protein_span(&index, pn);
            if let Some(mismatches) = epitope_mismatches(seq, base, len, residues, max_mismatches) {
                records.push(epitope_record(query_id, &query_str, residues, seq, base, pn, mismatches));
            }
        }
        if records.len() == before {
            records.push(HitRecord {
                query_id: query_id.clone(),
                query_seq: query_str,
                matched: None,
                protein_num: None,
                mismatches: None,
                mutated: String::from("[]"),
                idx_start: None,
                idx_end: None,
            });
        }
    }
    unzip_records(records)
}

/// Best match's first step for epitopes: for each, the proteins holding it with the fewest
/// mismatches, at most `max_mismatches`, as (epitope number, protein number, mismatches) in
/// epitope then protein order. One scan finds them whatever the budget, so there is no
/// ladder; and only these three numbers come back, because an epitope whose best is poor can
/// tie in every protein long enough to hold it. An epitope with no hit has no row.
pub(crate) fn run_discontinuous_fewest(
    pepidx_path: &str,
    epitopes: Vec<Vec<(char, usize)>>,
    max_mismatches: usize,
) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
    let index = PepIndex::open(pepidx_path);
    let seq = &index.mmap[index.seq_offset..index.seq_offset + index.seq_len];
    let (mut ep, mut prot, mut mm) = (Vec::new(), Vec::new(), Vec::new());
    for (i, residues) in epitopes.iter().enumerate() {
        let mut budget = max_mismatches;   // the fewest found so far
        let first = prot.len();
        for pn in 1..=index.num_proteins {
            let (base, len) = protein_span(&index, pn);
            if let Some(mismatches) = epitope_mismatches(seq, base, len, residues, budget) {
                if mismatches < budget || prot.len() == first {
                    budget = mismatches;
                    ep.truncate(first);
                    prot.truncate(first);
                    mm.truncate(first);
                }
                ep.push(i as u32);
                prot.push(pn as u32);
                mm.push(mismatches as u32);
            }
        }
    }
    (ep, prot, mm)
}

/// Best match's second step: one row per epitope, in order. Epitope `winners[i]` (0-based) gets
/// its row in protein `proteins[i]`; an epitope with no winner gets a miss row, the epitope text
/// as its Query Sequence. The whole result is built here, so no per-epitope work is left to
/// Python. Inputs that cannot come from run_discontinuous_fewest -- mismatched lengths, an
/// epitope out of range or picked twice, a protein not in the index or not holding the epitope
/// -- are refused rather than trusted.
pub(crate) fn run_discontinuous_rows(
    pepidx_path: &str, epitopes: Vec<(String, Vec<(char, usize)>)>, winners: Vec<u32>, proteins: Vec<u32>,
) -> Result<Columns, String> {
    if winners.len() != proteins.len() {
        return Err(format!("{} winners but {} proteins", winners.len(), proteins.len()));
    }
    let index = PepIndex::open(pepidx_path);
    let seq = &index.mmap[index.seq_offset..index.seq_offset + index.seq_len];
    let n = epitopes.len();
    let mut picked: Vec<Option<u32>> = vec![None; n];
    for (&epitope, &pn) in winners.iter().zip(&proteins) {
        let slot = picked.get_mut(epitope as usize).ok_or_else(|| format!("epitope {epitope} is out of range (0..{n})"))?;
        if slot.is_some() {
            return Err(format!("epitope {epitope} is picked twice"));
        }
        if pn == 0 || pn as usize > index.num_proteins {
            return Err(format!("protein number {pn} is not in this index (1..={})", index.num_proteins));
        }
        *slot = Some(pn);
    }
    let records = epitopes
        .iter()
        .zip(picked)
        .map(|((query_id, residues), pn)| match pn {
            Some(pn) => {
                let (base, len) = protein_span(&index, pn as usize);
                let mismatches = epitope_mismatches(seq, base, len, residues, usize::MAX)
                    .ok_or_else(|| format!("protein {pn} does not reach every position of epitope {query_id}"))?;
                Ok(epitope_record(query_id, &epitope_text(residues), residues, seq, base, pn as usize, mismatches))
            }
            None => Ok(miss_record(query_id, &epitope_text(residues))),
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(unzip_records(records))
}

/// One row per protein in `wanted` (ascending, duplicates collapsed), or per protein in the
/// index when `wanted` is None. A search passes only the proteins it hit, so the cost follows
/// the hits rather than the proteome (82k proteins for human, most of which a search never
/// touches). Duplicates are collapsed here because a repeated row would double every hit
/// joined to it.
fn metadata_columns(index: &PepIndex, wanted: Option<Vec<u32>>) -> Result<MetaColumns, String> {
    let n = index.num_proteins;
    let proteins: Vec<u32> = match wanted {
        Some(mut nums) => {
            nums.sort_unstable();
            nums.dedup();
            if let Some(&bad) = nums.iter().find(|&&pn| pn == 0 || pn as usize > n) {
                return Err(format!("protein number {bad} is not in this index (1..={n})"));
            }
            nums
        }
        None => (1..=n as u32).collect(),
    };
    let mut pnum = Vec::with_capacity(proteins.len());
    let mut f: [Vec<String>; 9] = Default::default();
    for v in f.iter_mut() {
        v.reserve(proteins.len());
    }
    for pn in proteins {
        pnum.push(pn);
        let m = index.get_metadata(pn as usize);
        for (i, field) in m.into_iter().enumerate() {
            f[i].push(field);
        }
    }
    let [a, b, c, d, e, g, h, i, j] = f;
    Ok((pnum, a, b, c, d, e, g, h, i, j))
}

/// Seeds for indel and mismatch search: n+1 disjoint query tiles. n edits damage at most n of
/// them, so at least one survives in any match within budget and anchors it. A query searched
/// at the k its length allows has exactly n+1 tiles, and all are used. A longer one (k capped
/// at 5, the largest index k, or the k = 2 floor) has more, and the n+1 with the fewest proteome occurrences are
/// used: any n+1 keep the guarantee, and the rarest anchor the fewest candidates. A query too
/// short for n+1 tiles falls back to covering every residue. Seeds come in query order.
fn pigeonhole_seeds<'a>(
    query: &'a [u8],
    k: usize,
    n: usize,
    index: &PepIndex,
) -> Vec<(&'a [u8], usize)> {
    let tiles: Vec<(&[u8], usize)> = (0..query.len() / k).map(|i| (&query[i * k..(i + 1) * k], i * k)).collect();
    if tiles.len() < n + 1 {
        return minimal_coverage_seeds(query, k);
    }
    if tiles.len() == n + 1 {
        return tiles;
    }
    let mut order: Vec<usize> = (0..tiles.len()).collect();
    order.sort_by_cached_key(|&i| index.seed_count(tiles[i].0));
    let mut chosen: Vec<usize> = order.into_iter().take(n + 1).collect();
    chosen.sort_unstable();
    chosen.into_iter().map(|i| tiles[i]).collect()
}

fn minimal_coverage_seeds(query: &[u8], k: usize) -> Vec<(&[u8], usize)> {
    let query_len = query.len();
    let mut seeds: Vec<(&[u8], usize)> = Vec::new();
    let mut j = 0;
    while j + k <= query_len {
        seeds.push((&query[j..j + k], j));
        j += k;
    }
    if query_len >= k {
        let last_start = query_len - k;
        if seeds.last().map(|(_, s)| *s) != Some(last_start) {
            seeds.push((&query[last_start..], last_start));
        }
    }
    seeds
}

fn is_terminal_deletion(q_idx: isize, query_len: usize, p_idx: isize, protein_len: usize) -> bool {
    // A deletion at the query's own boundary has no query-side context to confirm
    // it's genuinely absent, not just the alignment starting/ending short.
    if q_idx == 0 || q_idx == query_len as isize - 1 {
        return true;
    }
    // p_idx == 0 and p_idx == protein_len - 1 are real, existing residues — only
    // an out-of-bounds reference is a genuine protein boundary edge effect.
    if p_idx < 0 || p_idx >= protein_len as isize {
        return true;
    }
    false
}

/// One extension walk from a seed: the query and protein, the direction (+1 right of the
/// seed, -1 left), and the edit budget. `allow_del` / `allow_ins` mask the edit branches so
/// a single alignment uses deletions OR insertions, never both. extend_bidirectional fixes
/// the mask for a seed's two extensions, which is what stops a left-deletion mixing with a
/// right-insertion.
struct Walk<'a> {
    query: &'a [u8],
    protein: &'a [u8],
    direction: isize,
    allow_del: bool,
    allow_ins: bool,
    max_edits: usize,
}

impl Walk<'_> {
    /// Depth-first extension consuming query and protein characters. Each path that uses up
    /// the query ends in (PROTEIN characters consumed, edits used); they are appended in match,
    /// deletion, insertion order, each pair once. The consumed count is what turns into the
    /// matched substring's bounds. The budget only decides whether an edit branch is open, so
    /// one walk at the full budget lists, for any smaller budget b, exactly what a walk at b
    /// would, in the same order: the entries with at most b edits.
    fn dfs(&self, q_idx: isize, p_idx: isize, edits: usize, consumed: usize, paths: &mut Vec<(usize, usize)>) {
        let query_len = self.query.len();
        let protein_len = self.protein.len();
        if (self.direction == 1 && q_idx >= query_len as isize) || (self.direction == -1 && q_idx < 0) {
            // Within a pass the protein consumed follows from the edits (one fewer per deletion,
            // one more per insertion), so a repeat could only re-emit its first copy's windows.
            if !paths.contains(&(consumed, edits)) {
                paths.push((consumed, edits));
            }
            return;
        }
        let in_protein = p_idx >= 0 && (p_idx as usize) < protein_len;

        // Match branch: both pointers advance, consumes 1 protein char.
        if in_protein && self.query[q_idx as usize] == self.protein[p_idx as usize] {
            self.dfs(q_idx + self.direction, p_idx + self.direction, edits, consumed + 1, paths);
        }

        if edits < self.max_edits {
            // Deletion branch: query pointer advances, protein stays, 0 protein chars consumed.
            if self.allow_del && !is_terminal_deletion(q_idx, query_len, p_idx, protein_len) {
                self.dfs(q_idx + self.direction, p_idx, edits + 1, consumed, paths);
            }
            // Insertion branch: protein pointer advances, query stays, 1 protein char consumed.
            if self.allow_ins && in_protein {
                self.dfs(q_idx, p_idx + self.direction, edits + 1, consumed + 1, paths);
            }
        }
    }
}

/// Lists one query's extensions reuse, so a candidate position allocates nothing.
#[derive(Default)]
struct ExtendBuffers {
    right: Vec<(usize, usize)>,
    left: Vec<(usize, usize)>,
    windows: Vec<(usize, usize)>,
}

/// The protein windows (start, end) the seed at `p_hit_idx` extends to with at most
/// `max_indels` edits, in discovery order and without repeats. They live in `buf`, so they
/// are valid until the next call.
fn extend_bidirectional<'b>(
    query: &[u8],
    q_seed_start: usize,
    p_hit_idx: usize,
    protein: &[u8],
    k: usize,
    max_indels: usize,
    buf: &'b mut ExtendBuffers,
) -> &'b [(usize, usize)] {
    buf.windows.clear();

    // Two homogeneous passes: deletions-only, then insertions-only. Fixing the edit type
    // across BOTH extensions of the seed is what keeps an alignment homogeneous — masking
    // per-side would still let a left-deletion pair with a right-insertion. The window list
    // collapses the exact match, which both passes find.
    for &(allow_del, allow_ins) in &[(true, false), (false, true)] {
        let walk = |direction: isize| Walk { query, protein, direction, allow_del, allow_ins, max_edits: max_indels };
        buf.right.clear();
        walk(1).dfs((q_seed_start + k) as isize, (p_hit_idx + k) as isize, 0, 0, &mut buf.right);
        // Most candidate positions fail here; with no right path there is nothing to pair.
        if buf.right.is_empty() {
            continue;
        }
        buf.left.clear();
        walk(-1).dfs(q_seed_start as isize - 1, p_hit_idx as isize - 1, 0, 0, &mut buf.left);

        // Every split of the budget: right paths with at most r_budget edits against left
        // paths with at most the rest.
        for r_budget in 0..=max_indels {
            let l_budget = max_indels - r_budget;
            for &(r_consumed, r_edits) in &buf.right {
                if r_edits > r_budget {
                    continue;
                }
                for &(l_consumed, l_edits) in &buf.left {
                    if l_edits > l_budget || l_consumed > p_hit_idx {
                        continue;
                    }
                    let start = p_hit_idx - l_consumed;
                    let end = p_hit_idx + k + r_consumed;
                    if end > protein.len() || buf.windows.contains(&(start, end)) {
                        continue;
                    }
                    buf.windows.push((start, end));
                }
            }
        }
    }

    &buf.windows
}

/// Calls `on_hit(protein number, protein, start, end)` once for every distinct indel
/// alignment of `peptide` within `indels_allowed`, the protein window being `protein[start..end]`.
/// The one core of the indel search and its counts, so the two cannot disagree. Dedup is by
/// (protein, start, end), i.e. (protein, start, matched), because different seeds reach the
/// same alignment. A peptide shorter than k has no seeds and no hits.
fn for_each_indel_hit<F>(pep_bytes: &[u8], indels_allowed: usize, index: &PepIndex, mut on_hit: F)
where
    F: FnMut(usize, &[u8], usize, usize),
{
    let k = index.k;
    if pep_bytes.len() < k {
        return;
    }
    let seeds = pigeonhole_seeds(pep_bytes, k, indels_allowed, index);
    let mut seen: HashSet<(usize, usize, usize)> = HashSet::new();
    let mut buf = ExtendBuffers::default();

    for (seed_bytes, q_seed_start) in &seeds {
        if let Some(hit_positions) = index.lookup(seed_bytes) {
            for encoded_hit in hit_positions {
                let prot_num = (encoded_hit / PROTEIN_INDEX_MULTIPLIER) as usize;
                if prot_num == 0 || prot_num > index.num_proteins {
                    continue;
                }
                let local_p_idx = (encoded_hit % PROTEIN_INDEX_MULTIPLIER) as usize;

                let prot_base = index.protein_offset(prot_num) as usize;
                let prot_end = if prot_num < index.num_proteins {
                    index.protein_offset(prot_num + 1) as usize
                } else {
                    index.seq_len
                };
                let protein = &index.mmap[index.seq_offset + prot_base..index.seq_offset + prot_end];

                for &(true_start, end) in
                    extend_bidirectional(pep_bytes, *q_seed_start, local_p_idx, protein, k, indels_allowed, &mut buf)
                {
                    if seen.insert((prot_num, true_start, end)) {
                        on_hit(prot_num, protein, true_start, end);
                    }
                }
            }
        }
    }
}

/// Rows come out in (protein, start, end) order, not seed order: the seeds are the rarest
/// tiles, so seed order -- and best match's pick among full ties -- would change with the
/// proteome's k-mer counts. The `mismatches` field carries the indel count here, reusing the
/// column, and `mutated` the Indel Positions text (left empty without `with_positions`, for
/// the short-target pass, which labels its hits itself).
fn indel_search_peptide(
    query_id: &str,
    peptide: &str,
    indels_allowed: usize,
    index: &PepIndex,
    with_positions: bool,
) -> Vec<HitRecord> {
    let pep_bytes = peptide.as_bytes();
    let mut records: Vec<HitRecord> = Vec::new();
    for_each_indel_hit(pep_bytes, indels_allowed, index, |prot_num, protein, true_start, end| {
        let matched = &protein[true_start..end];
        records.push(HitRecord {
            query_id: query_id.to_string(),
            query_seq: peptide.to_string(),
            matched: Some(String::from_utf8_lossy(matched).into_owned()),
            protein_num: Some(prot_num as u32),
            mismatches: Some(matched.len().abs_diff(pep_bytes.len()) as i64),
            mutated: if with_positions { indel_positions(pep_bytes, matched) } else { String::new() },
            idx_start: Some((true_start + 1) as i64),
            idx_end: Some(end as i64),
        });
    });
    if records.is_empty() {
        vec![miss_record(query_id, peptide)]
    } else {
        records.sort_unstable_by_key(|r| (r.protein_num, r.idx_start, r.idx_end));   // unique keys
        records
    }
}

// Entry points called from lib.rs. A search reads one index per k: `slots[i]` picks the index
// (a position in `pepidx_paths`) peptide i is searched against, or every peptide uses the first
// when it is None. Every index is opened once and shared immutably across the rayon workers.
// Rows come back in the order of `peptides`, each peptide's rows together, with the slot that
// found each row, since protein numbers are that index's own FASTA ordinals.
fn open_all(pepidx_paths: &[String]) -> Vec<PepIndex> {
    pepidx_paths.iter().map(|path| PepIndex::open(path)).collect()
}

fn slot_of(slots: &Option<Vec<u8>>, i: usize) -> u8 {
    slots.as_ref().map_or(0, |s| s[i])
}

fn check_slots(pepidx_paths: &[String], peptides: usize, slots: &Option<Vec<u8>>) -> Result<(), String> {
    if pepidx_paths.is_empty() {
        return Err("no index to search".to_string());
    }
    if let Some(s) = slots {
        if s.len() != peptides {
            return Err(format!("{} slots for {} peptides", s.len(), peptides));
        }
        if let Some(&bad) = s.iter().find(|&&slot| slot as usize >= pepidx_paths.len()) {
            return Err(format!("slot {} but only {} index(es)", bad, pepidx_paths.len()));
        }
    }
    Ok(())
}

/// `search(i)` for every peptide i, returned in query order. Each slot's peptides get their
/// own parallel pass, one index at a time, as when each k was a separate call: a single pass
/// over every peptide sorted by slot ran a mixed-length 2-mismatch search of human 1.6x slower,
/// and one interleaving the indexes 6% slower.
fn in_query_order<T, F>(n: usize, slots: &Option<Vec<u8>>, search: F) -> Vec<Vec<T>>
where
    T: Send,
    F: Fn(usize) -> Vec<T> + Sync,
{
    let Some(s) = slots else {
        return (0..n).into_par_iter().map(&search).collect();
    };
    let mut by_slot: Vec<Vec<usize>> = Vec::new();
    for (i, &slot) in s.iter().enumerate() {
        if by_slot.len() <= slot as usize {
            by_slot.resize_with(slot as usize + 1, Vec::new);
        }
        by_slot[slot as usize].push(i);
    }
    let mut by_position: Vec<Vec<T>> = (0..n).map(|_| Vec::new()).collect();
    for members in by_slot {
        let found: Vec<Vec<T>> = members.par_iter().map(|&i| search(i)).collect();
        for (i, rows) in members.into_iter().zip(found) {
            by_position[i] = rows;
        }
    }
    by_position
}

fn search_all<F>(
    pepidx_paths: &[String],
    peptides: &[(String, String)],
    slots: &Option<Vec<u8>>,
    search: F,
) -> Result<SlotColumns, String>
where
    F: Fn(&str, &str, &PepIndex) -> Vec<HitRecord> + Sync,
{
    check_slots(pepidx_paths, peptides.len(), slots)?;
    let indexes = open_all(pepidx_paths);
    let per_peptide = in_query_order(peptides.len(), slots, |i| {
        let (query_id, peptide) = &peptides[i];
        search(query_id, peptide, &indexes[slot_of(slots, i) as usize])
    });
    let mut row_slots = Vec::new();
    let mut records = Vec::new();
    for (i, rows) in per_peptide.into_iter().enumerate() {
        row_slots.extend(std::iter::repeat_n(slot_of(slots, i), rows.len()));
        records.extend(rows);
    }
    Ok((unzip_records(records), row_slots))
}

// The slots come back to Python as bytes, one per row, which polars reads as UInt8.
pub(crate) type SlotColumns = (Columns, Vec<u8>);

pub(crate) fn run_indel(
    pepidx_paths: Vec<String>,
    peptides: Vec<(String, String)>,
    indels_allowed: usize,
    slots: Option<Vec<u8>>,
) -> Result<SlotColumns, String> {
    search_all(&pepidx_paths, &peptides, &slots, |query_id, peptide, index| {
        indel_search_peptide(query_id, peptide, indels_allowed, index, true)
    })
}

pub(crate) fn run_metadata(pepidx_path: &str, protein_nums: Option<Vec<u32>>) -> Result<MetaColumns, String> {
    let index = PepIndex::open(pepidx_path);
    metadata_columns(&index, protein_nums)
}

/// (protein number, start, end) within the sequence block for every protein with
/// `min_len <= length < max_len`, in protein order. Lengths come from the offsets table, which
/// stores every protein including those shorter than k, so the answer is the same whichever k
/// the index was built at and no k-mers are read.
fn short_protein_ranges(index: &PepIndex, min_len: usize, max_len: usize) -> Vec<(u32, usize, usize)> {
    let mut ranges = Vec::new();
    for prot_num in 1..=index.num_proteins {
        let base = index.protein_offset(prot_num) as usize;
        let end = if prot_num < index.num_proteins {
            index.protein_offset(prot_num + 1) as usize
        } else {
            index.seq_len
        };
        let len = end - base;
        if len >= min_len && len < max_len {
            ranges.push((prot_num as u32, base, end));
        }
    }
    ranges
}

/// Length of protein `prot_num` (1-based) in `index`.
fn protein_len(index: &PepIndex, prot_num: usize) -> usize {
    let base = index.protein_offset(prot_num) as usize;
    let end = if prot_num < index.num_proteins { index.protein_offset(prot_num + 1) as usize } else { index.seq_len };
    end - base
}

/// Reverse hits tallied per (query, edits): (query numbers, edit counts, hit counts) for every
/// nonzero cell, plus how many tallied hits share fewer than `chance_residues` residues with
/// their query (entry length minus edits) and those entries' lengths. A hit is tallied when its
/// entry is shorter than the query and it does not span the whole query (that one is the
/// forward search's alignment of the query on the whole entry). The same per-entry search as
/// run_short_target_match, but no hit is kept: the workers add into one shared table of
/// queries * (edits + 1) counters, so memory is independent of both the number of hits and the
/// number of threads. Lengths are counted in characters, as Python counts them (an entry may
/// hold a non-ASCII residue; queries never do, they are set aside before indexing).
pub(crate) type ShortCountColumns = (Vec<u32>, Vec<i64>, Vec<u64>, u64, Vec<usize>);

pub(crate) fn run_short_target_counts(
    proteome_path: &str,
    queries: &PepIndex,
    min_len: usize,
    max_len: usize,
    edits: usize,
    indels: bool,
    chance_residues: usize,
) -> ShortCountColumns {
    use std::collections::BTreeSet;
    use std::sync::atomic::{AtomicU64, Ordering};
    let proteome = PepIndex::open(proteome_path);
    let q_len: Vec<usize> = (1..=queries.num_proteins).map(|n| protein_len(queries, n)).collect();
    let width = edits + 1;
    let tally: Vec<AtomicU64> = (0..q_len.len() * width).map(|_| AtomicU64::new(0)).collect();
    let chance = AtomicU64::new(0);
    let ranges = short_protein_ranges(&proteome, min_len, max_len);
    let chance_lens: BTreeSet<usize> = ranges
        .par_iter()
        .fold(BTreeSet::new, |mut lens, &(_, base, end)| {
            let entry = String::from_utf8_lossy(&proteome.mmap[proteome.seq_offset + base..proteome.seq_offset + end]);
            let entry_len = entry.chars().count();
            let records = if indels {
                indel_search_peptide("", &entry, edits, queries, false)
            } else {
                search_peptide("", &entry, queries.k, edits, queries)
            };
            for r in records {
                let (Some(q), Some(n), Some(start), Some(stop)) = (r.protein_num, r.mismatches, r.idx_start, r.idx_end) else {
                    continue;   // a miss record
                };
                let len = q_len[q as usize - 1];
                if entry_len >= len || (start == 1 && stop as usize == len) {
                    continue;
                }
                tally[(q as usize - 1) * width + n as usize].fetch_add(1, Ordering::Relaxed);
                if entry_len < chance_residues + n as usize {
                    chance.fetch_add(1, Ordering::Relaxed);
                    lens.insert(entry_len);
                }
            }
            lens
        })
        .reduce(BTreeSet::new, |mut a, b| {
            a.extend(b);
            a
        });
    let (mut qs, mut ns, mut counts) = (Vec::new(), Vec::new(), Vec::new());
    for (cell, c) in tally.iter().enumerate() {
        let c = c.load(Ordering::Relaxed);
        if c > 0 {
            qs.push((cell / width + 1) as u32);
            ns.push((cell % width) as i64);
            counts.push(c);
        }
    }
    (qs, ns, counts, chance.load(Ordering::Relaxed), chance_lens.into_iter().collect())
}

/// Every protein with `min_len <= length < max_len`, as (protein numbers, sequences).
pub(crate) fn run_short_proteins(pepidx_path: &str, min_len: usize, max_len: usize) -> (Vec<u32>, Vec<String>) {
    let index = PepIndex::open(pepidx_path);
    short_protein_ranges(&index, min_len, max_len)
        .into_iter()
        .map(|(num, base, end)| {
            (num, String::from_utf8_lossy(&index.mmap[index.seq_offset + base..index.seq_offset + end]).into_owned())
        })
        .unzip()
}

/// How many proteins have each length in `min_len <= length < max_len`, as (length, count)
/// ascending: what the short-target search needs to choose k and warn, without the sequences.
pub(crate) fn run_short_lengths(pepidx_path: &str, min_len: usize, max_len: usize) -> Vec<(usize, u64)> {
    let index = PepIndex::open(pepidx_path);
    let mut counts: std::collections::BTreeMap<usize, u64> = std::collections::BTreeMap::new();
    for (_, base, end) in short_protein_ranges(&index, min_len, max_len) {
        *counts.entry(end - base).or_insert(0) += 1;
    }
    counts.into_iter().collect()
}

/// Short-target hits: (entry protein number, entry, query window, query number, edits,
/// window start, window end, edit positions), coordinates 1-based inclusive within the query
/// and the positions numbered along it (reverse_positions).
pub(crate) type ShortHitColumns =
    (Vec<u32>, Vec<String>, Vec<String>, Vec<u32>, Vec<i64>, Vec<i64>, Vec<i64>, Vec<String>);

/// The reversed half of the short-target search: every protein of `proteome_path` with
/// `min_len <= length < max_len` is searched, as a peptide, against `queries` (an index of
/// the user's queries: PepIndex::for_queries) by the same per-peptide search the forward pass runs -- search_peptide or
/// indel_search_peptide, at the queries index's own k. Only hits are returned: the entries
/// stay in the mmap and misses never leave Rust, so the cost follows the hits, not the
/// (possibly million-entry) proteome. Rows come out in protein order.
pub(crate) fn run_short_target_match(
    proteome_path: &str,
    queries: &PepIndex,
    min_len: usize,
    max_len: usize,
    edits: usize,
    indels: bool,
) -> ShortHitColumns {
    let proteome = PepIndex::open(proteome_path);
    let ranges = short_protein_ranges(&proteome, min_len, max_len);
    let hits: Vec<(u32, HitRecord, String)> = ranges
        .par_iter()
        .flat_map_iter(|&(num, base, end)| {
            // Lossy, as rs_short_proteins converts the entries it returns.
            let entry = String::from_utf8_lossy(&proteome.mmap[proteome.seq_offset + base..proteome.seq_offset + end]);
            let records = if indels {
                indel_search_peptide("", &entry, edits, queries, false)
            } else {
                search_peptide("", &entry, queries.k, edits, queries)
            };
            // A hit record fills every field; only miss records leave them None.
            records
                .into_iter()
                .filter(|r| r.matched.is_some())
                .map(|r| {
                    let window = r.matched.as_deref().expect("hit has a match");
                    let start = r.idx_start.expect("hit has a start") as usize;
                    let positions = reverse_positions(window, &entry, start, indels);
                    (num, r, positions)
                })
                .collect::<Vec<_>>()
        })
        .collect();

    let n = hits.len();
    let mut cols: ShortHitColumns = (
        Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n),
        Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n),
    );
    for (num, r, positions) in hits {
        cols.0.push(num);
        cols.1.push(r.query_seq);
        cols.2.push(r.matched.expect("hit has a match"));
        cols.3.push(r.protein_num.expect("hit has a protein"));
        cols.4.push(r.mismatches.expect("hit has an edit count"));
        cols.5.push(r.idx_start.expect("hit has a start"));
        cols.6.push(r.idx_end.expect("hit has an end"));
        cols.7.push(positions);
    }
    cols
}

pub(crate) fn run(
    pepidx_paths: Vec<String>,
    peptides: Vec<(String, String)>,
    max_mismatches: usize,
    slots: Option<Vec<u8>>,
) -> Result<SlotColumns, String> {
    search_all(&pepidx_paths, &peptides, &slots, |query_id, peptide, index| {
        search_peptide(query_id, peptide, index.k, max_mismatches, index)
    })
}

// ── Counts-only path: same matching, tallies per edit level instead of materializing
// hits, so memory scales with queries rather than hits. ──
/// (Query ID, Query Sequence, level, Count): the level is the mismatch or indel count, or None
/// on the one row of a peptide with no hits, whose Count is 0.
pub(crate) type CountColumns = (Vec<String>, Vec<String>, Vec<Option<i64>>, Vec<u64>);

/// Tally accepted matches per mismatch level for one peptide: the same search as
/// mismatch_match, through the same core, without building any per-hit row.
fn mismatch_count(peptide: &str, k: usize, max_mismatches: usize, index: &PepIndex, counts: &mut [u64]) {
    for_each_mismatch_hit(peptide.as_bytes(), k, max_mismatches, index, |_, mismatches, _| {
        counts[mismatches] += 1;
    });
}

/// Tally indel hits per indel level for one peptide, through the indel search's own core.
fn indel_count(peptide: &str, indels_allowed: usize, index: &PepIndex, counts: &mut [u64]) {
    let len = peptide.len();
    for_each_indel_hit(peptide.as_bytes(), indels_allowed, index, |_, _, start, end| {
        counts[(end - start).abs_diff(len)] += 1;
    });
}

type CountRow = (String, String, Option<i64>, u64);

fn count_peptide(query_id: &str, peptide: &str, edits: usize, indels: bool, index: &PepIndex) -> Vec<CountRow> {
    let mut counts = vec![0u64; edits + 1];
    if indels {
        indel_count(peptide, edits, index, &mut counts);
    } else {
        mismatch_count(peptide, index.k, edits, index, &mut counts);
    }
    let mut out: Vec<CountRow> = counts
        .iter()
        .enumerate()
        .filter(|&(_, &c)| c > 0)
        .map(|(level, &c)| (query_id.to_string(), peptide.to_string(), Some(level as i64), c))
        .collect();
    if out.is_empty() {
        out.push((query_id.to_string(), peptide.to_string(), None, 0));
    }
    out
}

pub(crate) fn run_counts(
    pepidx_paths: Vec<String>,
    peptides: Vec<(String, String)>,
    edits: usize,
    indels: bool,
    slots: Option<Vec<u8>>,
) -> Result<CountColumns, String> {
    check_slots(&pepidx_paths, peptides.len(), &slots)?;
    let indexes = open_all(&pepidx_paths);
    let rows: Vec<CountRow> = in_query_order(peptides.len(), &slots, |i| {
        let (query_id, peptide) = &peptides[i];
        count_peptide(query_id, peptide, edits, indels, &indexes[slot_of(&slots, i) as usize])
    })
    .into_iter()
    .flatten()
    .collect();
    let n = rows.len();
    let mut qid = Vec::with_capacity(n);
    let mut qseq = Vec::with_capacity(n);
    let mut mm = Vec::with_capacity(n);
    let mut cnt = Vec::with_capacity(n);
    for (a, b, c, d) in rows {
        qid.push(a);
        qseq.push(b);
        mm.push(c);
        cnt.push(d);
    }
    Ok((qid, qseq, mm, cnt))
}
