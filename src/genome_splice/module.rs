//! Mutually exclusive alternatives of an internal exon: copies of it in the
//! introns on either side. Each intron is translated in three frames with stops
//! read as X, so a degraded copy aligns as one piece; its stops are left to the
//! pseudogene stage, not held against it. A hit is an alternative by
//! the module rule (similar length, the same model nodes) when it
//! beats its own reversal clearly and per residue: repeats give long hits
//! whose score is spread thin. The same scan finds the copies of an
//! N-terminal row's tail for the rebase step. seq_copy finds a sibling row's exon
//! again in a row's gap by the exon's own residues (BLOSUM62), for sibling_fill.

use super::crew::{Crew, Share};
use std::collections::HashMap;
use std::sync::{Condvar, Mutex, MutexGuard};
use std::fmt::Write as _;

use super::chain::{Chain, ChainExon, SRC_ALT, SRC_SIBFILL};
use super::align::AlnHit;
use super::hmm::Hmm;
use super::orf::{is_repeat, tandem, translate_frame, Aligner};
use super::sites::{revcomp, Code};
use crate::blosum_tables::{BLOSUM, INVALID, XLAT};

/// node overlap of the smaller span (the length ratio and the overlap of the
/// larger span are the caller's: on the hit, or later on the refined exons)
const NODES_SMALL: f64 = 0.80;
// DEBUG 2026-12-01 (fork only, no behaviour change): rebase_tails sets this around copies(); scan then prints each hit it judges
thread_local! { pub static TAIL_DEBUG: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }
/// bits a stretch's best alignment must score to be searched further
const MIN_BITS: f32 = 5.0;
/// bits a hit must score above its reversal, in all and per residue
const MIN_MARGIN: f32 = 9.0;
const MIN_DENSITY: f32 = 0.2;
/// a short hit may pass on less, if denser
const SHORT_MARGIN: f32 = 6.0;
const SHORT_DENSITY: f32 = 0.25;
/// nt between an alternative and the exon it replaces
const MIN_DIST: i64 = 30;
/// nodes past the exon's own range an alternative may reach
const MARGIN: i64 = 5;
/// hits tried per frame of one intron
const MAX_HITS: usize = 256;

fn oriented(sc: &[u8], lo: i64, hi: i64, strand: u8) -> Vec<u8> {
    let s = &sc[(lo - 1) as usize..hi as usize];
    if strand == b'-' { revcomp(s) } else { s.to_vec() }
}

/// Residues and bits of exon x in its best frame (aligner set to its nodes).
fn exon_bits(al: &mut Aligner, code: Code, sc: &[u8], x: &ChainExon, strand: u8) -> (usize, f32) {
    let xnt = oriented(sc, x.start, x.end, strand);
    let (mut xb, mut xlen) = (f32::NEG_INFINITY, 0usize);
    for f in 0..3 {
        let t: Vec<u8> = translate_frame(code, &xnt, f).into_iter().map(|q| if q == b'*' { b'X' } else { q }).collect();
        if t.is_empty() { continue; }
        let bits = al.fwd_bits(&t);
        if bits > xb { xb = bits; xlen = t.len(); }
    }
    (xlen, xb)
}

/// The score gate of an alternative search: a hit is dropped when it scores under `ratio`
/// of the exon it would replace (`exon_bits`); each candidate is logged.
pub struct ScoreGate<'a> {
    pub ratio: f32,
    pub min_exon_bits: f32,
    pub exon_bits: f32,
    pub log: &'a mut String,
    pub prefix: String,
}

/// A hit is kept when it scores at least `ratio` of the exon it would replace; an exon under
/// `min_exon_bits` says nothing about its copies (ratio 0: always kept).
fn gate_keeps(bits: f32, ratio: f32, exon_bits: f32, min_exon_bits: f32) -> bool {
    ratio <= 0.0 || exon_bits < min_exon_bits || bits >= ratio * exon_bits
}

/// The nodes a scan aligns with.
#[derive(Clone, Copy)]
struct Nodes<'a> { hid: usize, hmm: &'a Hmm, a: usize, b: usize }

/// A stretch of a reading frame: frame, first residue, end.
type Stretch = (usize, usize, usize);

/// Best hits of the stretches of a scan. Each hit leaves the stretches either side of it to search; idle workers take
/// those ahead of the scan, which asks for them in its own order. A stretch's hit depends on nothing but the stretch,
/// so scans of the same nodes that end at different places share all but the stretches at their open end.
struct Stretches<'a> {
    nodes: Nodes<'a>,
    aa: &'a [(usize, Vec<u8>, Vec<u8>)],
    least: f64,
    /// more than one scan: short stretches are kept as well
    many: bool,
    crew: Option<&'a Crew>,
    st: Mutex<Found>,
    cv: Condvar,
}
/// hit: None while it is worked out
#[derive(Default)]
struct Found { todo: Vec<Stretch>, hit: HashMap<Stretch, Option<Option<AlnHit>>>, closed: bool }

/// Residues in a stretch worth handing to another worker, and in a scan worth offering.
const SHARE_STRETCH: usize = 1000;
const SHARE_SCAN: usize = 3000;

impl Stretches<'_> {
    fn lock(&self) -> MutexGuard<'_, Found> { self.st.lock().unwrap_or_else(|e| e.into_inner()) }
    /// The best hit of a stretch; None when Forward alone settles it.
    fn align(&self, al: &mut Aligner, (n, s0, e0): Stretch) -> Option<AlnHit> {
        let aa = &self.aa[n].2[s0..e0];
        // Forward alone settles most stretches (the bits a full run reports)
        (al.fwd_bits(aa) >= MIN_BITS).then(|| al.one(aa))
    }
    /// Work out a stretch taken from the list, and list the two its hit leaves.
    fn take(&self, al: &mut Aligner, x: Stretch) -> Option<AlnHit> {
        let h = self.align(al, x);
        let (n, s0, e0) = x;
        let mut g = self.lock();
        if let Some(h) = h.filter(|h| h.nmatch > 0 && h.bits >= MIN_BITS) {
            for y in [(n, s0, s0 + h.rf as usize - 1), (n, s0 + h.rl as usize, e0)] {
                if y.2 - y.1 >= SHARE_STRETCH && (y.2 - y.1) as f64 >= self.least && !g.closed && !g.hit.contains_key(&y) && !g.todo.contains(&y) { g.todo.push(y); }
            }
        }
        g.hit.insert(x, Some(h));
        drop(g);
        self.cv.notify_all();
        if let Some(c) = self.crew { c.ring(); }
        h
    }
    fn get(&self, al: &mut Aligner, x: Stretch) -> Option<AlnHit> {
        if !self.many && (self.crew.is_none() || x.2 - x.1 < SHARE_STRETCH) { return self.align(al, x); }
        let mut g = self.lock();
        loop {
            match g.hit.get(&x) {
                Some(Some(h)) => return *h,
                Some(None) => {
                    if self.crew.is_some_and(|c| c.failed()) { panic!("another exonfill worker panicked"); }
                    g = self.cv.wait_timeout(g, std::time::Duration::from_millis(20)).unwrap_or_else(|e| e.into_inner()).0;
                }
                None => {
                    g.todo.retain(|y| *y != x);
                    g.hit.insert(x, None);
                    drop(g);
                    return self.take(al, x);
                }
            }
        }
    }
}

impl Share for Stretches<'_> {
    fn open(&self) -> bool { !self.lock().todo.is_empty() }
    fn help(&self, al: &mut Aligner) {
        al.set(self.nodes.hid, self.nodes.hmm, self.nodes.a, self.nodes.b);
        loop {
            let x = {
                let mut g = self.lock();
                let Some(i) = (0..g.todo.len()).max_by_key(|&i| g.todo[i].2 - g.todo[i].1) else { return };
                let x = g.todo.swap_remove(i);
                g.hit.insert(x, None);
                x
            };
            self.take(al, x);
        }
    }
}

/// Copies of exon x (xlen residues) in each lo..hi of `spans`, each with its bits over its reversal (aligner set to x's
/// nodes). The spans must lie inside the widest of them; with more than one, all three frames are read.
#[allow(clippy::too_many_arguments)]
fn scan(al: &mut Aligner, nodes: Nodes, code: Code, strand: u8, x: &ChainExon, xlen: usize, sc: &[u8], spans: &[(i64, i64)], size: f64, nodes_large: f64,
        frames: std::ops::Range<usize>, mut gates: Option<&mut [ScoreGate]>, outs: &mut [Vec<(ChainExon, f32)>]) {
    let fits = |&(lo, hi): &(i64, i64)| hi - lo + 1 >= 3 * (size * xlen as f64) as i64 && hi as usize <= sc.len() && lo >= 1;
    let Some(&(wlo, whi)) = spans.iter().filter(|s| fits(s)).max_by_key(|s| s.1 - s.0) else { return };
    let xspan = x.k2 - x.k1 + 1;
    let s = oriented(sc, wlo, whi, strand);
    // frame, its translation, and that with stops as X
    let read: Vec<(usize, Vec<u8>, Vec<u8>)> = frames.clone().map(|f| {
        let raw = translate_frame(code, &s, f);
        let aa = raw.iter().map(|&q| if q == b'*' { b'X' } else { q }).collect();
        (f, raw, aa)
    }).collect();
    // each span's frames as (its frame, the frame of the widest span it lies on, first residue there, end)
    let views: Vec<Option<(usize, Vec<Frame>)>> = spans.iter().map(|sp| fits(sp).then(|| {
        let skip = if strand == b'-' { whi - sp.1 } else { sp.0 - wlo } as usize;
        let len = (sp.1 - sp.0 + 1) as usize;
        (skip, frames.clone().map(|f| {
            let n = read.iter().position(|r| r.0 == (skip + f) % 3).expect("a span off the frames read");
            let r0 = (skip + f) / 3;
            Frame { f, n, r0, len: len.saturating_sub(f) / 3 }
        }).collect())
    })).collect();
    let crew = al.sw.crew.clone().filter(|_| read.iter().map(|x| x.2.len()).sum::<usize>() >= SHARE_SCAN);
    let least = size * xlen as f64;
    let mut whole: Vec<Stretch> = Vec::new();
    for v in views.iter().flatten().flat_map(|v| &v.1) {
        let y = (v.n, v.r0, v.r0 + v.len);
        if v.len >= SHARE_STRETCH && v.len as f64 >= least && !whole.contains(&y) { whole.push(y); }
    }
    let found = Stretches { nodes, aa: &read, least, many: views.iter().flatten().count() > 1, crew: crew.as_deref(),
                            st: Mutex::new(Found { todo: whole, ..Default::default() }), cv: Condvar::new() };
    let mut search = || {
        for (i, v) in views.iter().enumerate() {
            let Some((skip, fr)) = v else { continue };
            let (lo, hi) = spans[i];
            search(al, nodes.hmm, strand, x, xlen, xspan, &s[*skip..], fr, &found, lo, hi, size, nodes_large,
                   gates.as_deref_mut().map(|g| &mut g[i]), &mut outs[i]);
        }
        // nothing more is needed (a frame gives up after MAX_HITS)
        let mut g = found.lock();
        g.closed = true;
        g.todo.clear();
    };
    match crew.as_deref() { Some(c) => c.offer(&found, search), None => search() }
}

/// A reading frame of a span: the span's frame f is residues r0..r0 + len of the n-th frame read.
struct Frame { f: usize, n: usize, r0: usize, len: usize }

/// scan()'s reading frames, each from its best hit outward.
#[allow(clippy::too_many_arguments)]
fn search(al: &mut Aligner, hmm: &Hmm, strand: u8, x: &ChainExon, xlen: usize, xspan: i64, s: &[u8], frames: &[Frame], found: &Stretches, lo: i64, hi: i64, size: f64,
          nodes_large: f64, mut gate: Option<&mut ScoreGate>, out: &mut Vec<(ChainExon, f32)>) {
    for &Frame { f, n, r0, len } in frames {
        let (raw, aa) = (&found.aa[n].1[r0..r0 + len], &found.aa[n].2[r0..r0 + len]);
        let mut todo = vec![(0usize, aa.len())];
        let mut tried = 0;
        while let Some((s0, e0)) = todo.pop() {
            if tried >= MAX_HITS || ((e0 - s0) as f64) < size * xlen as f64 { continue; }
            tried += 1;
            let Some(h) = found.get(al, (n, r0 + s0, r0 + e0)) else { continue };
            let dbg = TAIL_DEBUG.with(|d| d.get());
            if h.nmatch == 0 || h.bits < MIN_BITS { if dbg { eprintln!("[tails]     frame {f} stretch {s0}-{e0} aa: best hit {:.1} bits < {MIN_BITS}", h.bits); } continue; }
            let (hs, he) = (s0 + h.rf as usize - 1, s0 + h.rl as usize - 1);
            if hs > s0 { todo.push((s0, hs)); }
            if he + 1 < e0 { todo.push((he + 1, e0)); }
            let hlen = he + 1 - hs;
            let (kf, kl) = (h.kf as i64, h.kl as i64);
            let span = kl - kf + 1;
            let ov = kl.min(x.k2) - kf.max(x.k1) + 1;
            let ratio = hlen.min(xlen) as f64 / hlen.max(xlen) as f64;
            if ratio < size || (ov as f64) < NODES_SMALL * span.min(xspan) as f64 || (ov as f64) < nodes_large * span.max(xspan) as f64 {
                if dbg { eprintln!("[tails]     frame {f} hit aa {hs}-{he} k{kf}-{kl} ({:.1} bits): REJECT size/nodes: length {hlen} vs exon {xlen} (ratio {ratio:.2}, need {size}); nodes overlap {ov} of hit {span} / exon {xspan} (need {NODES_SMALL} of smaller, {nodes_large} of larger)", h.bits); }
                continue;
            }
            let hit = &aa[hs..=he];
            let rev: Vec<u8> = hit.iter().rev().copied().collect();
            let fwd = al.fwd_bits(hit);
            let margin = fwd - al.fwd_bits(&rev);
            let dens = margin / hlen as f32;
            if dens < MIN_DENSITY || (margin < MIN_MARGIN && (margin < SHORT_MARGIN || dens < SHORT_DENSITY)) {
                if dbg { eprintln!("[tails]     frame {f} hit aa {hs}-{he} k{kf}-{kl}: REJECT reversal: margin {margin:.1} bits, density {dens:.2}"); }
                continue;
            }
            if is_repeat(hit, hmm, kf, kl) || tandem(&s[f + 3 * hs..f + 3 * he + 3], hmm, kf, kl) { if dbg { eprintln!("[tails]     frame {f} hit aa {hs}-{he}: REJECT repeat"); } continue; }
            let (o1, o2) = (f as i64 + 3 * hs as i64, f as i64 + 3 * he as i64 + 2);
            let (gs, ge) = if strand == b'-' { (hi - o2, hi - o1) } else { (lo + o1, lo + o2) };
            let dist = if ge < x.start { x.start - ge - 1 } else { gs - x.end - 1 };
            if dist < MIN_DIST { if dbg { eprintln!("[tails]     hit {gs}-{ge}: REJECT within {MIN_DIST} nt of the exon"); } continue; }
            if dbg { eprintln!("[tails]     frame {f} hit {gs}-{ge} k{kf}-{kl}: KEPT (length {hlen} vs {xlen}, margin {margin:.1})"); }
            if let Some(g) = gate.as_deref_mut() {
                let stops = raw[hs..=he].iter().filter(|&&q| q == b'*').count();
                let kept = gate_keeps(fwd, g.ratio, g.exon_bits, g.min_exon_bits);
                let _ = writeln!(g.log, "{}\t{gs}\t{ge}\t{stops}\t{fwd:.2}\t{:.2}\t{:.3}\t{}",
                                 g.prefix, g.exon_bits, fwd / g.exon_bits, kept as u8);
                if !kept { continue; }
            }
            out.push((ChainExon { start: gs, end: ge, k1: kf, k2: kl, src: SRC_ALT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }, margin));
        }
    }
}

/// Where alternatives() looks for one chain: the introns before and after the exon, up to the next module's block.
pub struct AltRow<'a> { pub gene: &'a str, pub scaffold: &'a str, pub before: (i64, i64), pub after: (i64, i64) }

/// The introns either side of exon j (0 < j < last) of chain c, as alternatives() scans them.
/// stop: other modules' block in the intron before and after the exon; each scan ends there.
pub fn alt_row<'a>(c: &'a Chain, j: usize, stop: [Option<(i64, i64)>; 2]) -> AltRow<'a> {
    let x = c.ex[j];
    let [before, after] = [(j - 1, stop[0]), (j + 1, stop[1])].map(|(nb, stop)| {
        let p = c.ex[nb];
        let (mut lo, mut hi) = if p.end < x.start { (p.end + 1, x.start - 1) } else { (x.end + 1, p.start - 1) };
        if let Some((s0, s1)) = stop {
            if p.end < x.start { lo = lo.max(s1 + 1); } else { hi = hi.min(s0 - 1); }
        }
        (lo, hi)
    });
    AltRow { gene: &c.gene, scaffold: &c.scaffold, before, after }
}

/// Alternatives of exon x for each row that has it between two others, and each row's lines for the log (alt_scores).
/// size: least length ratio of hit to exon; nodes_large: least node overlap of the larger span.
/// score_ratio: a hit needs this share of the exon's bits when the exon scores at least min_exon_bits (ratio 0: no gate).
#[allow(clippy::too_many_arguments)]
pub fn alternatives(al: &mut Aligner, hid: usize, hmm: &Hmm, code: Code, x: &ChainExon, strand: u8, rows: &[AltRow], sc: &[u8], size: f64,
                    nodes_large: f64, score_ratio: f32, min_exon_bits: f32) -> Vec<(Vec<ChainExon>, String)> {
    let m = hmm.m as i64;
    let (a, b) = (1.max(x.k1 - MARGIN), m.min(x.k2 + MARGIN));
    let none = || rows.iter().map(|_| (Vec::new(), String::new())).collect();
    if x.start < 1 || x.end as usize > sc.len() || b < a { return none(); }
    let nodes = Nodes { hid, hmm, a: a as usize, b: b as usize };
    al.set(hid, hmm, nodes.a, nodes.b);
    let (xlen, xbits) = exon_bits(al, code, sc, x, strand);
    if xlen == 0 { return none(); }
    let mut logs = vec![String::new(); rows.len()];
    let mut outs = vec![Vec::new(); rows.len()];
    let mut gates: Vec<ScoreGate> = rows.iter().zip(&mut logs).map(|(r, log)| ScoreGate {
        ratio: score_ratio, min_exon_bits, exon_bits: xbits, log,
        prefix: format!("{}\t{}\t{}\t{}\t{}", r.gene, r.scaffold, strand as char, x.start, x.end),
    }).collect();
    for side in [|r: &AltRow| r.before, |r: &AltRow| r.after] {
        // rows lying the other way round along the genome share nothing with these: left of the exon, then right of it
        for left in [true, false] {
            let spans: Vec<(i64, i64)> = rows.iter().map(|r| { let s = side(r); if (s.1 < x.start) == left { s } else { (0, -1) } }).collect();
            scan(al, nodes, code, strand, x, xlen, sc, &spans, size, nodes_large, 0..3, Some(&mut gates), &mut outs);
        }
    }
    drop(gates);
    outs.into_iter().zip(logs).map(|(o, l)| (o.into_iter().map(|(e, _)| e).collect(), l)).collect()
}

/// Copies of exon x anywhere in lo..hi in the given reading frames, each with its bits over its reversal.
#[allow(clippy::too_many_arguments)]
pub fn copies(al: &mut Aligner, hid: usize, hmm: &Hmm, code: Code, strand: u8, x: &ChainExon, sc: &[u8], lo: i64, hi: i64,
              size: f64, nodes_large: f64, frames: std::ops::Range<usize>) -> Vec<(ChainExon, f32)> {
    let (a, b) = (1.max(x.k1 - MARGIN), (hmm.m as i64).min(x.k2 + MARGIN));
    let mut out = [Vec::new()];
    if x.start < 1 || x.end as usize > sc.len() || b < a { return Vec::new(); }
    let nodes = Nodes { hid, hmm, a: a as usize, b: b as usize };
    al.set(hid, hmm, nodes.a, nodes.b);
    let (xlen, _) = exon_bits(al, code, sc, x, strand);
    if xlen > 0 { scan(al, nodes, code, strand, x, xlen, sc, &[(lo, hi)], size, nodes_large, frames, None, &mut out); }
    let [out] = out;
    out
}

/// BLOSUM62 a sequence copy must score over its reversal, in all and per residue
const SEQ_MIN_MARGIN: i32 = 60;
const SEQ_MIN_DENSITY: f32 = 0.8;
const SEQ_GAP_OPEN: i32 = 10;
const SEQ_GAP_EXT: i32 = 1;

fn b62(a: u8, b: u8) -> i32 {
    let (i, j) = (XLAT[a as usize], XLAT[b as usize]);
    if i == INVALID || j == INVALID { -4 } else { BLOSUM[27 * i as usize + j as usize] }
}

/// Best local alignment of q in t (affine gaps): score and t's first and last residue.
fn local(q: &[u8], t: &[u8]) -> (i32, usize, usize) {
    let n = q.len();
    let mut h = vec![0i32; n + 1];
    let mut hs = vec![0usize; n + 1];
    let mut e = vec![i32::MIN / 2; n + 1];
    let mut es = vec![0usize; n + 1];
    let mut best = (0, 0, 0);
    for (j, &tc) in t.iter().enumerate() {
        let (mut diag, mut diag_s) = (0, j);
        let (mut f, mut fs) = (i32::MIN / 2, j);
        for i in 1..=n {
            let (up, up_s) = (h[i], hs[i]);
            // gap in q (t advances): from the cell left of this one, kept in e
            if up - SEQ_GAP_OPEN > e[i] - SEQ_GAP_EXT { e[i] = up - SEQ_GAP_OPEN; es[i] = up_s; } else { e[i] -= SEQ_GAP_EXT; }
            // gap in t (q advances): from the cell above
            if h[i - 1] - SEQ_GAP_OPEN > f - SEQ_GAP_EXT { f = h[i - 1] - SEQ_GAP_OPEN; fs = hs[i - 1]; } else { f -= SEQ_GAP_EXT; }
            let (mut v, mut vs) = (diag + b62(q[i - 1], tc), if diag > 0 { diag_s } else { j });
            if e[i] > v { v = e[i]; vs = es[i]; }
            if f > v { v = f; vs = fs; }
            if v <= 0 { v = 0; vs = j + 1; }
            diag = up; diag_s = up_s;
            h[i] = v; hs[i] = vs;
            if v > best.0 { best = (v, vs, j); }
        }
    }
    best
}

/// The copy of exon x in lo..hi (spans in mask read as N) found by x's own residues: its best
/// local BLOSUM62 hit in three frames, kept when it beats its reversal clearly and per residue.
#[allow(clippy::too_many_arguments)]
pub fn seq_copy(code: Code, strand: u8, x: &ChainExon, sc: &[u8], lo: i64, hi: i64, mask: &[(i64, i64)], size: f64) -> Option<(ChainExon, f32)> {
    if x.start < 1 || x.end as usize > sc.len() || lo < 1 || hi as usize > sc.len() || hi - lo + 1 < 60 { return None; }
    let xnt = oriented(sc, x.start, x.end, strand);
    // x's frame: fewest stops, then longest
    let xp = (0..3).map(|f| translate_frame(code, &xnt, f)).min_by_key(|t| (t.iter().filter(|&&c| c == b'*').count(), usize::MAX - t.len()))?;
    let mut nt = sc[(lo - 1) as usize..hi as usize].to_vec();
    for &(s, e) in mask {
        for p in s.max(lo)..=e.min(hi) { nt[(p - lo) as usize] = b'N'; }
    }
    let s = if strand == b'-' { revcomp(&nt) } else { nt };
    let mut best: Option<(i32, usize, usize, usize, Vec<u8>)> = None;
    for f in 0..3usize {
        let t = translate_frame(code, &s, f);
        let (v, ts, te) = local(&xp, &t);
        if v > 0 && best.as_ref().map_or(true, |b| v > b.0) { best = Some((v, f, ts, te, t)); }
    }
    let (v, f, ts, te, t) = best?;
    let hit = &t[ts..=te];
    let ratio = hit.len().min(xp.len()) as f64 / hit.len().max(xp.len()) as f64;
    let rev: Vec<u8> = hit.iter().rev().copied().collect();
    let margin = v - local(&xp, &rev).0;
    if ratio < size || margin < SEQ_MIN_MARGIN || (margin as f32) / (hit.len() as f32) < SEQ_MIN_DENSITY { return None; }
    let (o1, o2) = (f as i64 + 3 * ts as i64, f as i64 + 3 * te as i64 + 2);
    let (gs, ge) = if strand == b'-' { (hi - o2, hi - o1) } else { (lo + o1, lo + o2) };
    Some((ChainExon { start: gs, end: ge, k1: x.k1, k2: x.k2, src: SRC_SIBFILL, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }, margin as f32))
}

#[cfg(test)]
#[path = "../tests/genome_module.rs"]
mod tests;
