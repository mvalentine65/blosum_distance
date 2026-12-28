//! Profile score of an exon, or of two in a row, in a stretch of genome (SAPPHYRE's scaffold recheck).

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::translate::TABLE_1;

const LETTERS: usize = 22; // 20 amino acids, stop, unknown
const AA: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";
const MAX_AA: usize = 110; // longest exon read from an acceptor
const MIN_AA: usize = 12;
const MIN_COLS: usize = 10; // columns of the profile an exon has to start before its end
const MIN_BITS: f64 = 6.0;
const TOP: usize = 60; // best exons tried in pairs
const PAIR_COST: f64 = 3.0;
const MIN_INTRON: usize = 30;
const COL_SLACK: usize = 3; // columns the second exon may start before the first one's last

/// bits, first column, last column, acceptor, base after the exon
type Hit = (f64, usize, usize, usize, usize);

/// Row of the profile for a codon; one with any base but A, C, G or T is unknown.
fn letter(codon: &[u8]) -> usize {
    let Some(i) = codon.iter().try_fold(0, |i, b| b"TCAG".iter().position(|x| x == b).map(|x| 4 * i + x)) else { return 21 };
    match TABLE_1[i] {
        b'*' => 20,
        a => AA.iter().position(|&x| x == a).unwrap_or(21),
    }
}

/// Best run of `window` against the profile from each acceptor (first base of the exon) in each frame, for every start column.
/// prof[a][c]: score of letter a in column c.
fn hits(window: &[u8], acceptors: &[usize], prof: &[Vec<f64>], n_col: usize) -> Vec<Hit> {
    let starts = n_col + 1 - MIN_COLS;
    let (mut sum, mut best, mut last) = (vec![0.0f64; starts], vec![0.0f64; starts], vec![0u64; starts]);
    let mut out = Vec::new();
    // the row of the codon at each base
    let at: Vec<usize> = window.windows(3).map(letter).collect();
    for &a in acceptors {
        for from in a..a + 3 {
            let codons = || at.iter().skip(from).step_by(3).take(MAX_AA);
            if codons().count() < MIN_AA { continue; }
            sum.fill(0.0);
            best.fill(f64::NEG_INFINITY);
            last.fill(0);
            for (j, &x) in codons().enumerate().take(n_col) {
                let row = &prof[x][j..];
                for (((s, b), l), v) in sum.iter_mut().zip(best.iter_mut()).zip(last.iter_mut()).zip(row) {
                    *s += v;
                    let up = *s > *b;
                    *b = if up { *s } else { *b };
                    *l = if up { j as u64 } else { *l };
                }
            }
            for (k, (&b, &l)) in best.iter().zip(&last).enumerate() {
                if b > MIN_BITS { out.push((b, k, k + l as usize, a, from + 3 * (l as usize + 1))); }
            }
        }
    }
    out
}

/// Bits of the best exon, or of the best two colinear exons less PAIR_COST; 0 with none over MIN_BITS.
pub(crate) fn exon_bits(window: &[u8], acceptors: &[usize], prof: &[Vec<f64>], n_col: usize) -> f64 {
    if n_col < MIN_COLS { return 0.0; }
    let mut h = hits(window, acceptors, prof, n_col);
    h.sort_by(|x, y| y.partial_cmp(x).unwrap_or(std::cmp::Ordering::Equal));
    h.truncate(TOP);
    let Some(top) = h.first().map(|x| x.0) else { return 0.0 };
    let two = h.iter().flat_map(|x| h.iter().map(move |y| (x, y)))
        .filter(|(x, y)| y.1 + COL_SLACK >= x.2 && y.3 >= x.4 + MIN_INTRON)
        .map(|(x, y)| x.0 + y.0).fold(0.0, f64::max);
    top.max(two - PAIR_COST)
}

/// Best score, in bits, of one exon or of two colinear exons less 3 bits in `window`, each starting at one of `acceptors`.
/// profile: float64 rows of 22 (20 amino acids in the order ARNDCQEGHILKMFPSTWYV, stop, unknown), one per column.
#[pyfunction]
pub fn profile_exon_bits(py: Python<'_>, window: &str, acceptors: Vec<usize>, profile: &[u8]) -> PyResult<f64> {
    if !profile.len().is_multiple_of(8 * LETTERS) {
        return Err(PyValueError::new_err("profile: float64 rows of 22 expected"));
    }
    let n_col = profile.len() / (8 * LETTERS);
    let mut prof = vec![vec![0.0; n_col]; LETTERS];
    for (i, b) in profile.chunks_exact(8).enumerate() {
        prof[i % LETTERS][i / LETTERS] = f64::from_ne_bytes(b.try_into().unwrap());
    }
    Ok(py.detach(|| exon_bits(window.as_bytes(), &acceptors, &prof, n_col)))
}
#[cfg(test)]
#[path = "tests/scaffold_bits.rs"]
mod tests;
