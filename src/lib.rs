mod aligner;
mod column_cull;
mod consensus;
mod dedupe;
mod genome_prep;
mod genome_splice;
mod flexcull;
mod ntbatch;
mod scaffold_bits;
mod seedscan;
mod shake;
mod flankscan;
mod pn2codon;
mod reads;
mod repeat_copy;
mod overlap;
mod pseq;
mod blosum_tables;
mod translate;

use flexcull::*;
use overlap::get_overlap;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashSet;

/// Mismatches between two texts of equal length (SIMD).
#[inline]
pub(crate) fn hamming(alpha: &[u8], beta: &[u8]) -> u64 {
    assert_eq!(
        alpha.len(),
        beta.len(),
        "simd hamming distance cannot be calculated for texts of different length ({}!={})",
        alpha.len(),
        beta.len()
    );
    triple_accel::hamming(alpha, beta) as u64
}

/// IUPAC complement of each byte, case kept; any other byte maps to itself.
const COMPLEMENT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    let (from, to) = (b"AGCTYRWSKMDVHBN", b"TCGARYWSMKHBDVN");
    let mut j = 0;
    while j < from.len() {
        t[from[j] as usize] = to[j];
        t[from[j] as usize + 32] = to[j] + 32;
        j += 1;
    }
    t
};

#[pyfunction]
fn bio_revcomp(sequence: String) -> String {
    let mut bytes = sequence.into_bytes();
    bytes.reverse();
    for b in &mut bytes {
        *b = COMPLEMENT[*b as usize];
    }
    String::from_utf8(bytes).unwrap()
}

fn find_indices(sequence: &[u8], gap: u8) -> (usize, usize) {
    (
        sequence.iter().position(|c: &u8| *c != gap).unwrap_or(0),
        sequence.iter().rposition(|c: &u8| *c != gap).unwrap_or(0) + 1,
    )
}

#[pyfunction]
fn find_index_pair(sequence: &str, gap: &str) -> PyResult<(usize, usize)> {
    if gap.len() != 1 {
        return Err(PyValueError::new_err(
            "Gap character must be a single character",
        ));
    }
    let gap_char = gap.as_bytes()[0];
    Ok(find_indices(sequence.as_bytes(), gap_char))
}

#[pyfunction]
fn is_same_kmer(one: &str, two: &str) -> PyResult<bool> {
    if one.len() != two.len() {
        return Err(PyValueError::new_err(format!(
            "is_same_kmer needs texts of equal length ({}!={})",
            one.len(),
            two.len()
        )));
    }
    Ok(hamming(one.as_ref(), two.as_ref()) == 0)
}

#[pyfunction]
fn constrained_distance(consensus: &str, candidate: &str) -> PyResult<u64> {
    let can = candidate.as_bytes();
    let con = consensus.as_bytes();

    let (start, end) = find_indices(candidate.as_bytes(), b'-');
    if end > con.len() || end > can.len() {
        return Err(PyValueError::new_err(format!(
            "candidate span {}..{} does not fit (consensus length {}, candidate length {})",
            start,
            end,
            con.len(),
            can.len()
        )));
    }
    let con = &con[start..end];
    let can = &can[start..end];
    let hamming_distance = hamming(con, can);
    let blank_count = con.iter().filter(|c: &&u8| **c == b'X').count() as u64;
    Ok(match hamming_distance > blank_count {
        true => hamming_distance - blank_count,
        false => 0,
    })
}

#[pyfunction]
fn blosum62_distance(one: String, two: String) -> PyResult<f64> {
    // only used for ref to ref
    let first: &[u8] = one.as_bytes();
    let second: &[u8] = two.as_bytes();
    let mut score = 0;
    let mut max_first = 0;
    let mut max_second = 0;
    let length = first.len();
    if second.len() < length {
        return Err(PyValueError::new_err(format!(
            "second is shorter than first ({}<{})",
            second.len(),
            length
        )));
    }
    // bio's matrix is a LazyLock and its lookup() is a four-branch chain, both
    // paid three times per residue. Index a const table instead, and take the
    // two self-scores off the diagonal, which is a per-character constant.
    for i in 0..length {
        let mut char1 = first[i];
        let mut char2 = second[i];
        if first[i] == 45 {
            char1 = b'*';
        }
        if second[i] == 45 {
            char2 = b'*';
        }
        let a = blosum_tables::XLAT[char1 as usize];
        let b = blosum_tables::XLAT[char2 as usize];
        if a == blosum_tables::INVALID {
            return Err(PyValueError::new_err(format!(
                "first[i]  {} not in allowed\n{}",
                char1 as char, one
            )));
        }
        if b == blosum_tables::INVALID {
            return Err(PyValueError::new_err(format!(
                "second[i] {} not in allowed\n{}",
                char2 as char, two
            )));
        }
        let (ai, bi) = (a as usize, b as usize);
        score += blosum_tables::BLOSUM[27 * ai + bi];
        max_first += blosum_tables::DIAG[ai];
        max_second += blosum_tables::DIAG[bi];
    }
    let maximum_score = std::cmp::max(max_first, max_second);
    Ok(1.0_f64 - (score as f64 / maximum_score as f64))
}

#[pyfunction]
fn blosum62_candidate_to_reference(candidate: &str, reference: &str) -> PyResult<f64> {
    let cand_bytes: &[u8] = candidate.as_bytes();
    let ref_bytes: &[u8] = reference.as_bytes();
    let mut score = 0;
    let mut max_first = 0;
    let mut max_second = 0;
    let length = cand_bytes.len();
    if length != ref_bytes.len() {
        return Err(PyValueError::new_err(format!(
            "candidate and reference differ in length ({}!={})",
            length,
            ref_bytes.len()
        )));
    }
    for i in 0..length {
        let mut char1 = cand_bytes[i];
        let char2 = ref_bytes[i];
        if cand_bytes[i] == 45 {
            char1 = b'*';
        }
        if ref_bytes[i] == 45 || ref_bytes[i] == b'*' {
            continue;
        }
        let a = blosum_tables::XLAT[char1 as usize];
        let b = blosum_tables::XLAT[char2 as usize];
        if a == blosum_tables::INVALID {
            return Err(PyValueError::new_err(format!(
                "first[i]  {} not in allowed\n{}",
                char1 as char, candidate
            )));
        }
        if b == blosum_tables::INVALID {
            return Err(PyValueError::new_err(format!(
                "second[i] {} not in allowed\n{}",
                char2 as char, reference
            )));
        }
        let (ai, bi) = (a as usize, b as usize);

        if char1 == b'*' || char1 == b'-' {
            score += -11;
            max_first += -11;
            max_second += blosum_tables::DIAG[bi];
        } else {
            score += blosum_tables::BLOSUM[27 * ai + bi];
            max_first += blosum_tables::DIAG[ai];
            max_second += blosum_tables::DIAG[bi];
        }
    }
    let maximum_score = std::cmp::max(max_first, max_second);
    Ok(1.0_f64 - (score as f64 / maximum_score as f64))
}

/// Column-filter helper: drops alignment columns where every sequence holds
/// a gap.  Operates on `(header, sequence)` pairs the SAPPHYRE Python side
/// already has on hand.
#[pyfunction]
fn delete_empty_columns_pairs(records: Vec<(String, String)>) -> PyResult<Vec<(String, String)>> {
    if records.is_empty() {
        return Ok(Vec::new());
    }
    let len = records[0].1.len();
    let n_recs = records.len();

    // Mark each column as kept the moment we see a non-gap character.
    let mut keep = vec![false; len];
    let mut remaining = len;
    'cols: for col in 0..len {
        for (_, seq) in &records {
            // Defensive: ragged inputs shouldn't happen but skip past the end.
            if col >= seq.len() {
                continue;
            }
            if seq.as_bytes()[col] != b'-' {
                keep[col] = true;
                remaining -= 1;
                if remaining == 0 {
                    break 'cols;
                }
                break;
            }
        }
    }

    let kept_indices: Vec<usize> = keep
        .iter()
        .enumerate()
        .filter_map(|(i, &k)| if k { Some(i) } else { None })
        .collect();

    let mut out = Vec::with_capacity(n_recs);
    for (header, seq) in records {
        let bytes = seq.as_bytes();
        let mut buf = Vec::with_capacity(kept_indices.len());
        for &i in &kept_indices {
            if i < bytes.len() {
                buf.push(bytes[i]);
            }
        }
        // Byte columns can split a multi-byte character in non-ASCII input.
        let seq = String::from_utf8(buf)
            .map_err(|e| PyValueError::new_err(format!("{header}: alignment is not ASCII ({e})")))?;
        out.push((header, seq));
    }
    Ok(out)
}

/// Sliding-window low-complexity check on a nucleotide sequence.
///
/// Mirrors `sapphyre.utils.low_complexity.is_low_complexity_nt` but runs the
/// inner counting / entropy loops in Rust.
///
/// Each window in each non-N segment is scored against the dinucleotide and
/// trinucleotide entropy thresholds.  Failing windows are tallied across all
/// segments; the sequence is flagged only when both the failing fraction and
/// the failing bp coverage (bases inside at least one failing window, each
/// counted once) exceed their thresholds.  This avoids
/// false positives where a single localized compositionally-biased region
/// (e.g. a polyK / polyE protein tail encoded with AAG / GAA codons) triggers
/// removal of an otherwise normal coding sequence.
#[pyfunction]
#[pyo3(signature = (
    seq,
    window_size = 60,
    step = 15,
    dinuc_entropy_threshold = 2.5,
    trinuc_entropy_threshold = 3.75,
    min_segment_length = 30,
    min_failing_fraction = 0.5,
    min_failing_bp = 100,
    min_total_windows = 4,
))]
pub fn is_low_complexity_nt(
    seq: &str,
    window_size: usize,
    step: usize,
    dinuc_entropy_threshold: f64,
    trinuc_entropy_threshold: f64,
    min_segment_length: usize,
    min_failing_fraction: f64,
    min_failing_bp: usize,
    min_total_windows: usize,
) -> PyResult<bool> {
    // Encode bases A/C/G/T -> 0..3, anything else -> 4 ("N").
    let mut codes = Vec::with_capacity(seq.len());
    for b in seq.as_bytes() {
        let c = match b.to_ascii_uppercase() {
            b'A' => 0u8,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 4,
        };
        codes.push(c);
    }

    // Collect inclusive (start, end) spans of contiguous non-N bases.
    let mut segments: Vec<(usize, usize)> = Vec::new();
    let n = codes.len();
    let mut i = 0;
    while i < n {
        if codes[i] == 4 {
            i += 1;
            continue;
        }
        let mut j = i;
        while j < n && codes[j] != 4 {
            j += 1;
        }
        segments.push((i, j - 1));
        i = j;
    }
    if segments.is_empty() {
        return Ok(false);
    }

    let entropy_from_counts = |counts: &[u32], total: u32| -> f64 {
        if total == 0 {
            return 0.0;
        }
        let inv_total = 1.0 / total as f64;
        let log_total = (total as f64).ln();
        let mut sum_clogc = 0.0;
        for &c in counts {
            if c > 0 {
                let cf = c as f64;
                sum_clogc += cf * cf.ln();
            }
        }
        // H = sum(-(c/T) log2(c/T)) = (log T - (1/T) sum(c log c)) / ln 2
        (log_total - sum_clogc * inv_total) / std::f64::consts::LN_2
    };

    // Cross-segment aggregation.  We track failing windows (count and bp
    // coverage) and total windows so the fraction threshold is applied once
    // at the end rather than short-circuiting on the first failure.
    // Windows overlap, so coverage is the union of failing windows: windows
    // come in increasing start order, and `covered_end` (exclusive, absolute)
    // marks how far failing bases are already counted.
    let mut total_windows: usize = 0;
    let mut failing_windows: usize = 0;
    let mut failing_bp: usize = 0;
    let mut covered_end: usize = 0;

    for (seg_start, seg_end) in segments {
        let seg_len = seg_end - seg_start + 1;
        if seg_len < min_segment_length {
            continue;
        }

        // Helper that evaluates one window over the segment.
        // Returns whether the window fails.
        let check_window = |wstart: usize, wend: usize| -> bool {
            let abs_start = seg_start + wstart;
            let abs_end = seg_start + wend; // inclusive

            // Dinucleotides: positions abs_start..abs_end (i to i+1)
            let mut di = [0u32; 16];
            let mut di_total = 0u32;
            for k in abs_start..abs_end {
                let a = codes[k];
                let b = codes[k + 1];
                if a < 4 && b < 4 {
                    di[(a as usize) * 4 + b as usize] += 1;
                    di_total += 1;
                }
            }
            let dinuc_h = if di_total == 0 {
                4.0
            } else {
                entropy_from_counts(&di, di_total)
            };
            if dinuc_h < dinuc_entropy_threshold {
                return true;
            }

            // Trinucleotides: positions abs_start..abs_end-1 (i to i+2)
            if abs_end >= abs_start + 1 {
                let mut tri = [0u32; 64];
                let mut tri_total = 0u32;
                let stop = abs_end.saturating_sub(1);
                for k in abs_start..stop {
                    let a = codes[k];
                    let b = codes[k + 1];
                    let c = codes[k + 2];
                    if a < 4 && b < 4 && c < 4 {
                        tri[(a as usize) * 16 + (b as usize) * 4 + c as usize] += 1;
                        tri_total += 1;
                    }
                }
                let trinuc_h = if tri_total == 0 {
                    6.0
                } else {
                    entropy_from_counts(&tri, tri_total)
                };
                if trinuc_h < trinuc_entropy_threshold {
                    return true;
                }
            }

            false
        };

        // Tally one window; a failing window adds only its bases not yet counted.
        let mut tally = |wstart: usize, wend: usize| {
            total_windows += 1;
            if check_window(wstart, wend) {
                failing_windows += 1;
                let (abs_start, abs_end) = (seg_start + wstart, seg_start + wend + 1);
                if abs_end > covered_end {
                    failing_bp += abs_end - abs_start.max(covered_end);
                    covered_end = abs_end;
                }
            }
        };

        // Sliding windows over the segment.  Accumulate into the cross-segment
        // tallies rather than returning early on the first failure.
        if window_size >= seg_len {
            tally(0, seg_len - 1);
            continue;
        }

        // step == 0 never advances `w`, so the loop below would never end.
        // window_size == 0 makes the first window end at w - 1, which wraps
        // and runs past the end of `codes` when the segment starts at 0.
        if step == 0 || (window_size == 0 && seg_start == 0) {
            return Err(PyValueError::new_err(format!(
                "step ({}) and window_size ({}) must be positive",
                step, window_size
            )));
        }
        let mut w = 0usize;
        while w + window_size <= seg_len {
            tally(w, w + window_size - 1);
            w += step;
        }
        // Tail window aligned to the end if it isn't already covered.
        let last_start = seg_len - window_size;
        if last_start > w.saturating_sub(step) {
            tally(last_start, seg_len - 1);
        }
    }

    // Need a minimum number of windows before any verdict can be trusted.
    // Very short sequences with one or two windows shouldn't be flaggable on
    // a single failing window.
    if total_windows < min_total_windows {
        return Ok(false);
    }

    let failing_fraction = failing_windows as f64 / total_windows as f64;
    Ok(failing_fraction >= min_failing_fraction && failing_bp >= min_failing_bp)
}

fn find_question_marks(sequences: Vec<&[u8]>, start: usize, stop: usize) -> HashSet<usize> {
    fn check_index(index: usize, sequences: &Vec<&[u8]>) -> bool {
        for seq in sequences {
            if seq[index] != b'-' {
                return false;
            }
        }
        true
    }

    let mut output = HashSet::new();
    for i in start..stop {
        if check_index(i, &sequences) {
            output.insert(i);
        }
    }
    output
}

fn replace_small_gaps(mut consensus_array: Vec<u8>, limit: usize) -> Vec<u8> {
    let mut last_seen = Option::None;
    for i in 0..consensus_array.len() {
        let bp = consensus_array[i];
        if bp == 63 {
            match last_seen {
                None => last_seen = Some(i),
                _ => {}
            }
        } else {
            match last_seen {
                Some(index) => {
                    if i - index < limit {
                        for letter in index..i {
                            consensus_array[letter] = 45;
                        }
                    }
                }
                _ => {}
            }
            last_seen = None;
        }
    }
    return consensus_array;
}

#[pyfunction]
fn convert_consensus(sequences: Vec<String>, consensus: &str) -> String {
    let replacement = b'?';
    let seqs: Vec<&[u8]> = sequences.iter().map(|seq| seq.as_bytes()).collect();
    let con_list = consensus.as_bytes();
    let (start, stop) = find_indices(con_list, b'X');
    let mut con_list = con_list.to_vec();
    let to_replace = find_question_marks(seqs, start, stop);
    for index in to_replace {
        con_list[index] = replacement;
    }
    con_list = replace_small_gaps(con_list, 8_usize);
    String::from_utf8(con_list).unwrap()
}


// A Python module implemented in Rust.
#[pymodule]

fn sapphyre_tools(_py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(blosum62_distance, m)?)?;
    m.add_function(wrap_pyfunction!(bio_revcomp, m)?)?;
    m.add_function(wrap_pyfunction!(constrained_distance, m)?)?;
    m.add_function(wrap_pyfunction!(convert_consensus, m)?)?;
    m.add_function(wrap_pyfunction!(consensus::dumb_consensus, m)?)?;
    m.add_function(wrap_pyfunction!(consensus::dumb_consensus_dupe, m)?)?;
    m.add_function(wrap_pyfunction!(consensus::consensus_distance, m)?)?;
    m.add_function(wrap_pyfunction!(find_index_pair, m)?)?;
    m.add_function(wrap_pyfunction!(blosum62_candidate_to_reference, m)?)?;
    m.add_function(wrap_pyfunction!(delete_empty_columns_pairs, m)?)?;
    m.add_function(wrap_pyfunction!(is_low_complexity_nt, m)?)?;
    m.add_function(wrap_pyfunction!(join_with_exclusions, m)?)?;
    m.add_function(wrap_pyfunction!(join_triplets_with_exclusions_many, m)?)?;
    m.add_function(wrap_pyfunction!(get_overlap, m)?)?;
    m.add_function(wrap_pyfunction!(is_same_kmer, m)?)?;
    m.add_function(wrap_pyfunction!(translate::translate, m)?)?;
    m.add_function(wrap_pyfunction!(aligner::hmm_align, m)?)?;
    m.add_function(wrap_pyfunction!(column_cull::cull_columns, m)?)?;
    m.add_function(wrap_pyfunction!(column_cull::apply_gff_culls, m)?)?;
    m.add_function(wrap_pyfunction!(genome_splice::run::exonfill_run, m)?)?;
    m.add_function(wrap_pyfunction!(repeat_copy::repeat_copy_matches, m)?)?;
    m.add_function(wrap_pyfunction!(genome_splice::run::exonfill_model_cols, m)?)?;
    m.add_function(wrap_pyfunction!(genome_splice::run::exonfill_junctions, m)?)?;
    m.add_function(wrap_pyfunction!(pn2codon::pn2codon, m)?)?;

    m.add_class::<CullTables>()?;
    m.add_class::<ntbatch::NtBatchScanner>()?;
    m.add_class::<seedscan::SeedScanner>()?;
    m.add_class::<flankscan::SeedHits>()?;
    m.add_function(wrap_pyfunction!(flankscan::flank_first_pass, m)?)?;
    m.add_function(wrap_pyfunction!(flankscan::flank_extend, m)?)?;
    m.add_function(wrap_pyfunction!(flankscan::flank_overlap_tails, m)?)?;
    m.add_function(wrap_pyfunction!(flankscan::flank_grow, m)?)?;
    m.add_function(wrap_pyfunction!(shake::shake_contigs, m)?)?;
    m.add_class::<dedupe::PreparedReads>()?;
    m.add_function(wrap_pyfunction!(dedupe::dedupe_reads, m)?)?;
    m.add_class::<genome_prep::GenomeScanner>()?;
    m.add_function(wrap_pyfunction!(genome_prep::genome_windows, m)?)?;
    m.add_function(wrap_pyfunction!(scaffold_bits::profile_exon_bits, m)?)?;
    m.add_function(wrap_pyfunction!(pseq::pack_pseq, m)?)?;
    m.add_function(wrap_pyfunction!(pseq::unpack_pseq, m)?)?;
    m.add_function(wrap_pyfunction!(pseq::unpack_pseq_many, m)?)?;

    Ok(())
}

#[cfg(test)]
#[path = "tests/lib.rs"]
mod tests;
