//! A row's missing exon 1, chosen by the reference proteins. Each start exon the
//! splice sites allow upstream (ATG, open frame, donor), joined to each acceptor
//! near the first exon's 5' end, is read as protein and aligned end to end with
//! the start of the row's nearest references. The best is taken when it beats
//! every other start by MARGIN bits, the ATGs inside the first exon included, and
//! fits the references better than the row does as it stands. An ATG inside the
//! first exon can win as well: the exon then ran past the start.

use super::sites::{base, splice_scores, translate, AccTable, Code};
use crate::blosum_tables::{BLOSUM, XLAT};
use std::collections::HashMap;

/// nt upstream of the first exon searched for exon 1
pub const REACH: i64 = 20_000;
/// nt before and after the first exon's 5' end an acceptor may lie
const EDGE_OUT: i64 = 60;
const EDGE_IN: i64 = 90;
const MIN_INTRON: i64 = 45;
/// longest exon 1, codons
const MAX_CODONS: i64 = 100;
/// residues of the first exon on the anchored alignment starts from
const ANCHOR: usize = 45;
/// references a start is read against (the nearest), and how many of them each start is judged on (its best)
const NEAREST: usize = 5;
const JUDGED: usize = 3;
/// a reference counts a start at most this many bits under its own best one
const FLOOR: f64 = 40.0;
/// bits a start inside the first exon gets over one that needs an exon and an intron more
const NO_EXON: f64 = 24.0;
/// bits the best start must lead the next by
const MARGIN: f64 = 5.0;
/// the same for an exon 1 more than FAR nt away
const FAR_MARGIN: f64 = 8.0;
const FAR: usize = 1000;
/// bits an exon 1 must reach
const BITS: f64 = 40.0;
/// the same for an ATG inside the first exon, and the bits it must reach: with no splice sites to vouch for it
const IN_MARGIN: f64 = 15.0;
const IN_BITS: f64 = 60.0;
/// site scores (ln x 1.5) a donor and an acceptor must reach
const DONOR: f64 = 0.0;
const ACCEPTOR: f64 = 0.0;
const GO: i32 = 11;
const GE: i32 = 1;
const NEG: i32 = -1_000_000;

fn sub(a: u8, b: u8) -> i32 {
    let ix = |c: u8| -> usize { let i = XLAT[c as usize]; if i == 255 { XLAT[b'X' as usize] as usize } else { i as usize } };
    BLOSUM[ix(a) * 27 + ix(b)]
}

/// Bits of a site score.
fn bits(s: f64) -> f64 { s / 1.5 / std::f64::consts::LN_2 }

/// Best local alignment of p and q: the residue of q each residue of p pairs with, and identity over the pairs.
fn local(p: &[u8], q: &[u8]) -> (Vec<Option<usize>>, f64, usize) {
    let w = q.len() + 1;
    let (mut h, mut e, mut f) = (vec![0i32; (p.len() + 1) * w], vec![NEG; (p.len() + 1) * w], vec![NEG; (p.len() + 1) * w]);
    let (mut top, mut at) = (0, (0, 0));
    for i in 1..=p.len() {
        for j in 1..=q.len() {
            let k = i * w + j;
            e[k] = (e[k - 1] - GE).max(h[k - 1] - GO - GE);
            f[k] = (f[k - w] - GE).max(h[k - w] - GO - GE);
            h[k] = (h[k - w - 1] + sub(p[i - 1], q[j - 1])).max(e[k]).max(f[k]).max(0);
            if h[k] > top { top = h[k]; at = (i, j); }
        }
    }
    let mut map = vec![None; p.len()];
    let ((mut i, mut j), mut st, mut same, mut n) = (at, 0u8, 0usize, 0usize);
    while i > 0 && j > 0 {
        let k = i * w + j;
        match st {
            0 if h[k] == 0 => break,
            0 if h[k] == h[k - w - 1] + sub(p[i - 1], q[j - 1]) => {
                map[i - 1] = Some(j - 1);
                n += 1;
                same += (p[i - 1] == q[j - 1]) as usize;
                i -= 1;
                j -= 1;
            }
            0 => st = if h[k] == e[k] { 1 } else { 2 },
            1 => { if e[k] == h[k - 1] - GO - GE { st = 0; } j -= 1; }
            _ => { if f[k] == h[k - w] - GO - GE { st = 0; } i -= 1; }
        }
    }
    (map, same as f64 / n.max(1) as f64, n)
}

/// h[x * (q.len() + 1) + y]: score of p[x..] aligned end to end with q[y..].
fn suffixes(p: &[u8], q: &[u8]) -> Vec<i32> {
    let (m, n, w) = (p.len(), q.len(), q.len() + 1);
    let (mut h, mut e, mut f) = (vec![0i32; (m + 1) * w], vec![NEG; (m + 1) * w], vec![NEG; (m + 1) * w]);
    for x in (0..=m).rev() {
        for y in (0..=n).rev() {
            let k = x * w + y;
            if x == m && y == n { continue; }
            if y < n { e[k] = (e[k + 1] - GE).max(h[k + 1] - GO - GE); }
            if x < m { f[k] = (f[k + w] - GE).max(h[k + w] - GO - GE); }
            let d = if x < m && y < n { h[k + w + 1] + sub(p[x], q[y]) } else { NEG };
            h[k] = d.max(e[k]).max(f[k]);
        }
    }
    h
}

/// Half-bits of exon 1's residues w and then the row from residue x, against the whole start of reference q.
fn score(w: &[u8], x: usize, q: &[u8], h: &[i32]) -> i32 {
    let row = &h[x * (q.len() + 1)..(x + 1) * (q.len() + 1)];
    if w.is_empty() { return row[0]; }
    let (mut s, mut best) = (0, NEG);
    for y in 0..=(w.len() + 8).min(q.len()) {
        if y > 0 && y <= w.len() { s += sub(w[y - 1], q[y - 1]); }
        let d = y.abs_diff(w.len()) as i32;
        if d <= 8 { best = best.max(s - if d > 0 { GO + d * GE } else { 0 } + row[y]); }
    }
    best
}

/// The start as found: offsets into the window. An exon 1 (donor_end, its last base) and the first exon's new 5' base,
/// or an ATG of the first exon itself (donor_end 0).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Found {
    pub atg: usize,
    pub donor_end: usize,
    pub five: usize,
    /// bases of the split codon the first exon holds
    pub split: usize,
    pub donor: f64,
    pub acceptor: f64,
    pub bits: f64,
    pub margin: f64,
    /// identity of the references judged on to the row's start (median)
    pub id: f64,
}

/// One start: exon 1 (none for an ATG inside the first exon), residue of the row it joins at, its sites' bits.
struct Cand { atg: usize, w: Vec<u8>, x: usize, site: f64, ex: Option<(usize, usize, usize, f64, f64)> }

/// win: the coding strand from up to REACH nt upstream of the row's first exon to that exon's end; cod: the first
/// whole codon of the exon in it; first_nt: the exon's length from there; prot: the row's protein from that codon on.
pub fn find(code: Code, win: &[u8], cod: usize, first_nt: usize, prot: &[u8], refs: &[Vec<u8>], acc: &AccTable) -> Option<Found> {
    if prot.len() < 25 || refs.is_empty() || cod + 3 > win.len() || &win[cod..cod + 3] == b"ATG" { return None; }
    // the first exon read back to a stop
    let mut ext: Vec<u8> = Vec::new();
    let mut i = cod;
    while i >= 3 && ext.len() < 60 {
        let a = translate(code, &win[i - 3..i]);
        if a == b'*' { break; }
        ext.push(a);
        i -= 3;
    }
    ext.reverse();
    let e = ext.len();
    let mut p = ext;
    p.extend_from_slice(prot);
    let anchor = e + ANCHOR.min(prot.len() / 2);
    let at = |x: usize| (cod + 3 * x).wrapping_sub(3 * e);
    let mut cs: Vec<Cand> = Vec::new();
    for x in 0..(anchor - 5).min(e + (first_nt / 3).saturating_sub(2).clamp(2, 40)) {
        if p[x] == b'M' && &win[at(x)..at(x) + 3] == b"ATG" { cs.push(Cand { atg: at(x), w: Vec::new(), x, site: NO_EXON, ex: None }); }
    }
    let t: Vec<u8> = win.iter().map(|&b| base(b)).collect();
    let (mut s5, mut s3) = (vec![0f64; t.len()], vec![0f64; t.len()]);
    splice_scores(&t, acc, &mut s5, &mut s3);
    // acceptors: the first exon's first base q, the split codon's bases o it holds, the residue its whole codons start at
    let mut ac: Vec<(usize, usize, usize)> = Vec::new();
    let (lo, hi) = ((cod as i64 - EDGE_OUT).max(20) as usize, (cod as i64 + EDGE_IN.min(first_nt as i64 - 9)).min(win.len() as i64 - 3).max(0) as usize);
    for q in lo..hi {
        if &win[q - 2..q] != b"AG" || s3[q - 1] < ACCEPTOR { continue; }
        let o = (cod as i64 - q as i64).rem_euclid(3) as usize;
        let x = e as i64 + (q as i64 + o as i64 - cod as i64) / 3;
        if x >= 0 && (x as usize) + 3 < anchor { ac.push((q, o, x as usize)); }
    }
    for a in 0..cod.saturating_sub(MIN_INTRON as usize) {
        if &win[a..a + 3] != b"ATG" { continue; }
        let mut pep: Vec<u8> = Vec::new();
        for k in (a..(a + 3 * MAX_CODONS as usize).min(cod)).step_by(3) {
            for d in k..k + 3 {
                if d < a + 3 || d + 2 > win.len() || &win[d..d + 2] != b"GT" || s5[d] < DONOR { continue; }
                for &(q, o, x) in &ac {
                    if (d - a + o) % 3 != 0 || (q as i64 - d as i64) < MIN_INTRON { continue; }
                    let mut w = pep.clone();
                    if o > 0 {
                        let mut c = win[d - (3 - o)..d].to_vec();
                        c.extend_from_slice(&win[q..q + o]);
                        let r = translate(code, &c);
                        if r == b'*' { continue; }
                        w.push(r);
                    }
                    let far = ((q - d) as f64 / 1000.0).log2().max(0.0);
                    cs.push(Cand { atg: a, w, x, site: bits(s5[d]) + bits(s3[q - 1]) - far, ex: Some((d - 1, q, o, s5[d], s3[q - 1])) });
                }
            }
            let r = translate(code, &win[k..k + 3]);
            if r == b'*' { break; }
            pep.push(r);
        }
    }
    if cs.is_empty() { return None; }
    // the nearest references, each anchored on the residue the row's anchor pairs with
    let head = &p[..p.len().min(anchor + 80)];
    let mut near: Vec<(f64, &[u8], usize, usize)> = refs.iter().filter_map(|r| {
        let q = &r[..r.len().min(400)];
        let (map, id, n) = local(head, q);
        if n < 25 { return None; }
        (anchor..head.len().min(anchor + 40)).find_map(|i| map[i].map(|j| (id, q, i, j)))
    }).collect();
    near.sort_by(|a, b| b.0.total_cmp(&a.0));
    near.truncate(NEAREST);
    if near.is_empty() { return None; }
    let id = near[near.len() / 2].0;
    // the row as it stands, read against the same references: a new start must fit them better
    let rivals = cs.len();
    cs.push(Cand { atg: cod, w: Vec::new(), x: e, site: 0.0, ex: None });
    let mut by: Vec<Vec<f64>> = vec![Vec::new(); cs.len()];
    for &(_, q, i, j) in &near {
        let h = suffixes(&p[..i], &q[..j]);
        let v: Vec<f64> = cs.iter().map(|c| score(&c.w, c.x, &q[..j], &h) as f64 / 2.0).collect();
        let top = v.iter().copied().fold(f64::MIN, f64::max);
        for (b, s) in by.iter_mut().zip(&v) { b.push(s.max(top - FLOOR)); }
    }
    let total: Vec<f64> = by.iter_mut().zip(&cs).map(|(v, c)| {
        v.sort_by(|a, b| b.total_cmp(a));
        let k = v.len().min(JUDGED);
        v[..k].iter().sum::<f64>() / k as f64 + c.site
    }).collect();
    let b = (0..rivals).max_by(|&i, &j| total[i].total_cmp(&total[j]))?;
    if total[b] - cs[b].site <= total[rivals] { return None; }
    let next = (0..rivals).filter(|&i| cs[i].atg != cs[b].atg).map(|i| total[i]).fold(f64::MIN, f64::max);
    let (donor_end, five, split, donor, acceptor) = cs[b].ex.unwrap_or((0, cs[b].atg, 0, 0.0, 0.0));
    let (margin, least) = if donor_end == 0 { (IN_MARGIN, IN_BITS) } else { (if five - donor_end > FAR { FAR_MARGIN } else { MARGIN }, BITS) };
    if total[b] - next < margin || total[b] < least { return None; }
    Some(Found { atg: cs[b].atg, donor_end, five, split, donor, acceptor, bits: total[b], margin: (total[b] - next).min(999.0), id })
}

/// Each gene's reference proteins (gene, tab, protein), gaps and stops out; empty when there is no such file.
pub fn read_refs(path: &str) -> HashMap<String, Vec<Vec<u8>>> {
    let mut m: HashMap<String, Vec<Vec<u8>>> = HashMap::new();
    for l in std::fs::read_to_string(path).unwrap_or_default().lines() {
        if let Some((g, s)) = l.split_once('\t') { m.entry(g.to_string()).or_default().push(s.as_bytes().to_vec()); }
    }
    m
}

#[cfg(test)]
#[path = "../tests/genome_ref_lead.rs"]
mod tests;