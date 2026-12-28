//! A row's missing last exon, chosen by the reference proteins: ref_lead from the other end. Each donor near the last
//! exon's 3' end is joined to each acceptor downstream, read on to the first stop, and aligned with the end of the
//! row's nearest references, everything reversed. Reading the last exon on to its own stop is judged beside them.

use super::ref_lead::{bits, judge, End, ACCEPTOR, ANCHOR, DONOR, EDGE_IN, EDGE_OUT, MAX_CODONS, MIN_INTRON};
use super::sites::{base, splice_scores, translate, AccTable, Code};

/// bits the best end must lead the next by
const MARGIN: f64 = 5.0;
/// and across an intron longer than FAR nt: more splice sites compete by chance
const FAR_MARGIN: f64 = 10.0;
const FAR: usize = 500;
/// bits an end must reach
const BITS: f64 = 20.0;
/// bits reading on has over a further exon, which had many splice sites to choose from
const ON_SITE: f64 = 16.0;

/// The end as found, offsets into the window: the stop codon's last base, and the further exon's first base, the last
/// exon's new last base and the split codon's bases the further exon holds (first 0: the last exon reads on).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Found {
    pub stop: usize,
    pub first: usize,
    pub three: usize,
    pub split: usize,
    pub donor: f64,
    pub acceptor: f64,
    pub bits: f64,
    pub margin: f64,
    pub id: f64,
}

/// win: the coding strand from the last exon's first base on; end: the offset after that exon's last whole codon;
/// prot: the row's protein up to there.
pub fn find(code: Code, win: &[u8], end: usize, prot: &[u8], refs: &[&[u8]], acc: &AccTable) -> Option<Found> {
    if prot.len() < 25 || refs.is_empty() || end + 3 > win.len() { return None; }
    // from offset i to the first stop: the residues and the stop's last base
    let read = |i: usize| -> Option<(Vec<u8>, usize)> {
        let mut pep = Vec::new();
        for k in (i..win.len().saturating_sub(2)).step_by(3) {
            let r = translate(code, &win[k..k + 3]);
            if r == b'*' { return Some((pep, k + 2)); }
            if pep.len() as i64 >= MAX_CODONS { return None; }
            pep.push(r);
        }
        None
    };
    let mut on: Vec<u8> = Vec::new();
    for k in (end..win.len().saturating_sub(2)).step_by(3) {
        let r = translate(code, &win[k..k + 3]);
        if r == b'*' || on.len() as i64 >= MAX_CODONS { break; }
        on.push(r);
    }
    let e = on.len();
    let p: Vec<u8> = prot.iter().chain(&on).rev().copied().collect();
    let anchor = e + ANCHOR.min(prot.len() / 2);
    let mut cs: Vec<End> = Vec::new();
    let mut fs: Vec<Found> = Vec::new();
    let none = Found { stop: 0, first: 0, three: 0, split: 0, donor: 0.0, acceptor: 0.0, bits: 0.0, margin: 0.0, id: 0.0 };
    if let Some((_, stop)) = read(end) {
        cs.push(End { key: stop, w: Vec::new(), x: 0, site: ON_SITE });
        fs.push(Found { stop, ..none });
    }
    let t: Vec<u8> = win.iter().map(|&b| base(b)).collect();
    let (mut s5, mut s3) = (vec![0f64; t.len()], vec![0f64; t.len()]);
    splice_scores(&t, acc, &mut s5, &mut s3);
    // donors: the last exon's new end d (its GT), the whole codon it leaves at c, and the residue its last whole codon is
    let mut dn: Vec<(usize, usize, usize)> = Vec::new();
    for d in end.saturating_sub(EDGE_IN as usize).max(9)..(end + (3 * e).max(EDGE_OUT as usize)).min(win.len() - 1) {
        if &win[d..d + 2] != b"GT" || s5[d] < DONOR { continue; }
        // up to the stop the last exon reads on to
        let k = (d as i64 - end as i64).div_euclid(3);
        let x = e as i64 - k;
        if x >= 0 && (x as usize) + 3 < anchor { dn.push((d, (end as i64 + 3 * k) as usize, x as usize)); }
    }
    if let Some(&(first, ..)) = dn.first() {
        for q in first + MIN_INTRON as usize..win.len().saturating_sub(5) {
            if &win[q - 2..q] != b"AG" || s3[q - 1] < ACCEPTOR { continue; }
            // read once for each number of bases the split codon takes
            let mut seen: [Option<Option<(Vec<u8>, usize)>>; 3] = [None, None, None];
            for &(d, c, x) in &dn {
                if q < d + MIN_INTRON as usize { continue; }
                let o = (3 - (d - c)) % 3;
                let Some((pep, stop)) = seen[o].get_or_insert_with(|| read(q + o)) else { continue };
                let mut w: Vec<u8> = pep.iter().rev().copied().collect();
                if o > 0 {
                    let mut cd = win[c..d].to_vec();
                    cd.extend_from_slice(&win[q..q + o]);
                    let r = translate(code, &cd);
                    if r == b'*' { continue; }
                    w.push(r);
                }
                let far = ((q - d) as f64 / 1000.0).log2().max(0.0);
                cs.push(End { key: *stop, w, x, site: bits(s5[d]) + bits(s3[q - 1]) - far });
                fs.push(Found { stop: *stop, first: q, three: d - 1, split: o, donor: s5[d], acceptor: s3[q - 1], ..none });
            }
        }
    }
    if cs.is_empty() { return None; }
    let back: Vec<Vec<u8>> = refs.iter().map(|r| r.iter().rev().take(400).copied().collect()).collect();
    let (b, bits, margin, id) = judge(&p, e, anchor, cs, &back.iter().map(|r| r.as_slice()).collect::<Vec<_>>())?;
    let far = fs[b].first > 0 && fs[b].first - fs[b].three - 1 > FAR;
    if margin < if far { FAR_MARGIN } else { MARGIN } || bits < BITS { return None; }
    Some(Found { bits, margin, id, ..fs[b] })
}

#[cfg(test)]
#[path = "../tests/genome_ref_trail.rs"]
mod tests;
