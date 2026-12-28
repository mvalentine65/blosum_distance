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
pub const EDGE_OUT: i64 = 60;
pub const EDGE_IN: i64 = 90;
pub const MIN_INTRON: i64 = 45;
/// longest exon 1, codons
pub const MAX_CODONS: i64 = 100;
/// residues of the first exon on the anchored alignment starts from
pub const ANCHOR: usize = 45;
/// references a start is read against (the nearest), and how many of them each start is judged on (its best)
const NEAREST: usize = 5;
const JUDGED: usize = 3;
/// a reference counts a start at most this many bits under its own best one
const FLOOR: f64 = 40.0;
/// bits a start inside the first exon gets over one that needs an exon and an intron more
pub const NO_EXON: f64 = 24.0;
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
pub const DONOR: f64 = 0.0;
pub const ACCEPTOR: f64 = 0.0;
const GO: i32 = 11;
const GE: i32 = 1;
const NEG: i32 = -1_000_000;

fn sub(a: u8, b: u8) -> i32 {
    let ix = |c: u8| -> usize { let i = XLAT[c as usize]; if i == 255 { XLAT[b'X' as usize] as usize } else { i as usize } };
    BLOSUM[ix(a) * 27 + ix(b)]
}

/// Bits of a site score.
pub fn bits(s: f64) -> f64 { s / 1.5 / std::f64::consts::LN_2 }

/// References aligned side by side.
const LANES: usize = 16;
type Lane = [i16; LANES];
/// under any score a cell can hold, and far enough from the end of the type to take a gap over the whole reference
const LOW: i16 = -20_000;
/// what a column past a reference's end scores
const PAD: i16 = -1_000;
/// traceback of a cell: where its score is from (0: the alignment starts), and whether its gaps open there
const DIAG: u8 = 1;
const LEFT: u8 = 2;
const UP: u8 = 3;
const LEFT_OPEN: u8 = 4;
const UP_OPEN: u8 = 8;

/// A local alignment: the residue of the reference each residue of p pairs with, identity over the pairs, their number.
type Local = (Vec<Option<usize>>, f64, usize);

/// Per reference, the best score so far and the cell (row, column, from 1) it is in.
struct Tops { score: Lane, row: Lane, col: Lane }

/// One residue of p (row i, from 1) against every column: h and f hold the row before, from column 1, and take this one.
type Row = unsafe fn(i: i16, sc: &[Lane], tb: &mut [[u8; LANES]], h: &mut [Lane], f: &mut [Lane], top: &mut Tops);

#[inline(always)]
fn zipped<'a>(sc: &'a [Lane], tb: &'a mut [[u8; LANES]], h: &'a mut [Lane], f: &'a mut [Lane]) -> impl Iterator<Item = (((&'a Lane, &'a mut [u8; LANES]), &'a mut Lane), &'a mut Lane)> {
    sc.iter().zip(tb).zip(h).zip(f)
}

fn row_any(i: i16, sc: &[Lane], tb: &mut [[u8; LANES]], h: &mut [Lane], f: &mut [Lane], top: &mut Tops) {
    let (go, ge) = ((GO + GE) as i16, GE as i16);
    let (mut diag, mut left, mut e) = ([0i16; LANES], [0i16; LANES], [LOW; LANES]);
    for (y, (((sc, tr), hc), fc)) in zipped(sc, tb, h, f).enumerate() {
        for l in 0..LANES {
            let (eo, uo) = (left[l] - go, hc[l] - go);
            let ev = (e[l] - ge).max(eo);
            let fv = (fc[l] - ge).max(uo);
            let d = diag[l] + sc[l];
            let v = d.max(ev).max(fv).max(0);
            let from = if v == 0 { 0 } else if v == d { DIAG } else if v == ev { LEFT } else { UP };
            tr[l] = from | if ev == eo { LEFT_OPEN } else { 0 } | if fv == uo { UP_OPEN } else { 0 };
            (diag[l], hc[l], left[l], e[l], fc[l]) = (hc[l], v, v, ev, fv);
            if v > top.score[l] { (top.score[l], top.row[l], top.col[l]) = (v, i, y as i16 + 1); }
        }
    }
}

/// `row_any`, a vector per column. Written out: the compiler does not always make vectors of the loop over the lanes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn row_avx2(i: i16, sc: &[Lane], tb: &mut [[u8; LANES]], h: &mut [Lane], f: &mut [Lane], top: &mut Tops) {
    use std::arch::x86_64::*;
    let load = |x: &Lane| _mm256_loadu_si256(x.as_ptr().cast());
    let store = |x: &mut Lane, v: __m256i| _mm256_storeu_si256(x.as_mut_ptr().cast(), v);
    let set = |x: i16| _mm256_set1_epi16(x);
    let (go, ge, zero) = (set((GO + GE) as i16), set(GE as i16), _mm256_setzero_si256());
    let (from_diag, from_left, from_up) = (set(DIAG as i16), set(LEFT as i16), set(UP as i16));
    let (left_open, up_open) = (set(LEFT_OPEN as i16), set(UP_OPEN as i16));
    let (mut diag, mut left, mut e) = (zero, zero, set(LOW));
    let (mut best, mut row, mut col, here) = (load(&top.score), load(&top.row), load(&top.col), set(i));
    for (y, (((sc, tr), hc), fc)) in zipped(sc, tb, h, f).enumerate() {
        let above = load(hc);
        let (eo, uo) = (_mm256_sub_epi16(left, go), _mm256_sub_epi16(above, go));
        let ev = _mm256_max_epi16(_mm256_sub_epi16(e, ge), eo);
        let fv = _mm256_max_epi16(_mm256_sub_epi16(load(fc), ge), uo);
        let d = _mm256_add_epi16(diag, load(sc));
        let v = _mm256_max_epi16(_mm256_max_epi16(d, ev), _mm256_max_epi16(fv, zero));
        let from = _mm256_blendv_epi8(from_up, from_left, _mm256_cmpeq_epi16(v, ev));
        let from = _mm256_blendv_epi8(from, from_diag, _mm256_cmpeq_epi16(v, d));
        let from = _mm256_andnot_si256(_mm256_cmpeq_epi16(v, zero), from);
        let opens = _mm256_or_si256(_mm256_and_si256(_mm256_cmpeq_epi16(ev, eo), left_open), _mm256_and_si256(_mm256_cmpeq_epi16(fv, uo), up_open));
        // to bytes: each half packs on its own, so their first quarters are brought together
        let bytes = _mm256_permute4x64_epi64::<0b1000>(_mm256_packus_epi16(_mm256_or_si256(from, opens), zero));
        _mm_storeu_si128(tr.as_mut_ptr().cast(), _mm256_castsi256_si128(bytes));
        store(hc, v);
        store(fc, fv);
        (diag, left, e) = (above, v, ev);
        let up = _mm256_cmpgt_epi16(v, best);
        best = _mm256_blendv_epi8(best, v, up);
        row = _mm256_blendv_epi8(row, here, up);
        col = _mm256_blendv_epi8(col, set(y as i16 + 1), up);
    }
    store(&mut top.score, best);
    store(&mut top.row, row);
    store(&mut top.col, col);
}

/// The fastest `Row` this processor runs.
fn row_fn() -> Row {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") { return row_avx2; }
    row_any
}

/// Best local alignment of p with each of up to LANES references.
fn local_lanes(p: &[u8], qs: &[&[u8]], fill: Row) -> Vec<Local> {
    let n = qs.iter().map(|q| q.len()).max().unwrap_or(0);
    // each kind of residue in p against every column
    let mut slot = [usize::MAX; 256];
    let mut prof: Vec<Lane> = Vec::new();
    for &a in p {
        if slot[a as usize] != usize::MAX { continue; }
        slot[a as usize] = prof.len();
        for y in 0..n { prof.push(std::array::from_fn(|l| qs.get(l).and_then(|q| q.get(y)).map_or(PAD, |&b| sub(a, b) as i16))); }
    }
    let mut h = vec![[0i16; LANES]; n];
    let mut f = vec![[LOW; LANES]; n];
    let mut tb = vec![[0u8; LANES]; p.len() * n];
    let mut top = Tops { score: [0; LANES], row: [0; LANES], col: [0; LANES] };
    for (i, &a) in p.iter().enumerate() {
        let sc = &prof[slot[a as usize]..slot[a as usize] + n];
        // SAFETY: row_fn gives the AVX2 row only where the processor has it
        unsafe { fill(i as i16 + 1, sc, &mut tb[i * n..(i + 1) * n], &mut h, &mut f, &mut top); }
    }
    qs.iter().enumerate().map(|(l, q)| {
        let mut map = vec![None; p.len()];
        let (mut i, mut j, mut st, mut same, mut pairs) = (top.row[l] as usize, top.col[l] as usize, 0u8, 0usize, 0usize);
        while i > 0 && j > 0 {
            let t = tb[(i - 1) * n + j - 1][l];
            match st {
                0 => match t & 3 {
                    0 => break,
                    DIAG => {
                        map[i - 1] = Some(j - 1);
                        pairs += 1;
                        same += (p[i - 1] == q[j - 1]) as usize;
                        i -= 1;
                        j -= 1;
                    }
                    s => st = s,
                },
                LEFT => { if t & LEFT_OPEN != 0 { st = 0; } j -= 1; }
                _ => { if t & UP_OPEN != 0 { st = 0; } i -= 1; }
            }
        }
        (map, same as f64 / pairs.max(1) as f64, pairs)
    }).collect()
}

/// Best local alignment of p with each reference, in their order.
fn locals(p: &[u8], qs: &[&[u8]]) -> Vec<Local> {
    // references of like length together: a batch is as long as its longest
    let mut order: Vec<usize> = (0..qs.len()).collect();
    order.sort_by_key(|&i| qs[i].len());
    let mut out: Vec<Local> = vec![(Vec::new(), 0.0, 0); qs.len()];
    for c in order.chunks(LANES) {
        let batch: Vec<&[u8]> = c.iter().map(|&i| qs[i]).collect();
        for (&i, r) in c.iter().zip(local_lanes(p, &batch, row_fn())) { out[i] = r; }
    }
    out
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

/// One way a row may begin (or, all of it reversed, end): what it adds before the row's residue x, the bits of its
/// splice sites, and where it begins.
pub struct End { pub key: usize, pub w: Vec<u8>, pub x: usize, pub site: f64 }

/// The best of the ends, judged by the nearest references: its place in cs, bits, margin over the next that begins
/// elsewhere, and the references' identity. None when the row as it stands (from residue e of p) fits them as well.
pub fn judge(p: &[u8], e: usize, anchor: usize, mut cs: Vec<End>, refs: &[&[u8]]) -> Option<(usize, f64, f64, f64)> {
    // the nearest references, each anchored on the residue the row's anchor pairs with
    let head = &p[..p.len().min(anchor + 80)];
    let qs: Vec<&[u8]> = refs.iter().map(|r| &r[..r.len().min(400)]).collect();
    let mut near: Vec<(f64, &[u8], usize, usize)> = locals(head, &qs).into_iter().zip(&qs).filter_map(|((map, id, n), &q)| {
        if n < 25 { return None; }
        (anchor..head.len().min(anchor + 40)).find_map(|i| map[i].map(|j| (id, q, i, j)))
    }).collect();
    near.sort_by(|a, b| b.0.total_cmp(&a.0));
    near.truncate(NEAREST);
    if near.is_empty() { return None; }
    let id = near[near.len() / 2].0;
    // the row as it stands, read against the same references: a new start must fit them better
    let rivals = cs.len();
    cs.push(End { key: usize::MAX, w: Vec::new(), x: e, site: 0.0 });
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
    let next = (0..rivals).filter(|&i| cs[i].key != cs[b].key).map(|i| total[i]).fold(f64::MIN, f64::max);
    Some((b, total[b], (total[b] - next).min(999.0), id))
}

/// win: the coding strand from up to REACH nt upstream of the row's first exon to that exon's end; cod: the first
/// whole codon of the exon in it; first_nt: the exon's length from there; prot: the row's protein from that codon on.
pub fn find(code: Code, win: &[u8], cod: usize, first_nt: usize, prot: &[u8], refs: &[&[u8]], acc: &AccTable) -> Option<Found> {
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
    let ends = cs.iter().map(|c| End { key: c.atg, w: c.w.clone(), x: c.x, site: c.site }).collect();
    let (b, bits, margin, id) = judge(&p, e, anchor, ends, refs)?;
    let (donor_end, five, split, donor, acceptor) = cs[b].ex.unwrap_or((0, cs[b].atg, 0, 0.0, 0.0));
    let (lead, least) = if donor_end == 0 { (IN_MARGIN, IN_BITS) } else { (if five - donor_end > FAR { FAR_MARGIN } else { MARGIN }, BITS) };
    if margin < lead || bits < least { return None; }
    Some(Found { atg: cs[b].atg, donor_end, five, split, donor, acceptor, bits, margin, id })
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