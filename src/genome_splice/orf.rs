//! ORF stage: align stop-to-stop ORFs to the missing nodes of a window, judge
//! and dedup them; anchor frame detection and trimming.

use super::align::{residue_code, AlnHit, Dp, Profile};
use super::chain::{ChainExon, SRC_ORF};
use super::gate::{in_run, keep_piece, keep_run, least_bits, owes_intron, run_next, run_start, Piece};
use super::splice::MIN_INTRON;
use super::hmm::Hmm;
use super::sites::{revcomp, translate, Code};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::hash::{Hash, Hasher};
use std::sync::Mutex;

#[cfg(target_arch = "x86_64")]
pub use super::avx::XRow as ChainRow;
#[cfg(not(target_arch = "x86_64"))]
pub struct ChainRow;

/// Bits by which the fast aligner's scores of a chain may differ from the exact Forward.
const CHAIN_TOL: f32 = 0.005;

pub struct OrfOpts {
    pub margin: i64,
    pub min_aa: usize,
    pub thr: f32,
    pub near: i64,
    pub revthr: f32,
    pub minm: i32,
    pub all: bool,
    pub decoy: bool,
    pub overlap: i64,
    pub anchored: bool,
    /// flank windows: charge log2(1 + ORFs nearer the anchor) instead of log2(ORFs)
    pub rank: bool,
    /// flank windows: judge pieces that follow one another as one (gate::keep_run)
    pub runs: bool,
}

/// A profile slice kept while consecutive calls use the same model and nodes.
/// With AVX2 the striped profile runs BATH's SIMD path; otherwise the generic one.
#[derive(Default)]
pub struct Aligner {
    key: Option<(usize, usize, usize)>,
    prof: Option<Profile>,
    #[cfg(target_arch = "x86_64")]
    oprof: Option<super::avx::OProfile>,
    #[cfg(target_arch = "x86_64")]
    avxdp: super::avx::AvxDp,
    pub dp: Dp,
    /// spliced-aligner buffers, reused across junctions
    pub sw: super::splice::SpliceWork,
}

impl Aligner {
    pub fn set(&mut self, hmm_id: usize, hmm: &Hmm, a: usize, b: usize) {
        if self.key == Some((hmm_id, a, b)) {
            return;
        }
        let p = Profile::new(hmm, a, b);
        #[cfg(target_arch = "x86_64")]
        { self.oprof = if super::avx::available() { Some(super::avx::OProfile::new(&p)) } else { None }; }
        self.prof = Some(p);
        self.key = Some((hmm_id, a, b));
    }
    fn run(&mut self, pep: &[u8]) -> (AlnHit, Vec<(usize, usize)>) {
        let seq: Vec<u8> = pep.iter().map(|&c| residue_code(c)).collect();
        let p = self.prof.as_ref().unwrap();
        #[cfg(target_arch = "x86_64")]
        if let Some(om) = self.oprof.as_ref() {
            let r = super::avx::align(p, om, &seq, &mut self.avxdp);
            self.avxdp.trim();
            if let Some(r) = r { return r; }
            // rare: a worker does not keep the generic matrices
            let r = super::align::align_both(p, &seq, &mut self.dp, self.sw.crew.as_deref());
            self.dp = Dp::default();
            return r;
        }
        super::align::align_both(p, &seq, &mut self.dp, self.sw.crew.as_deref())
    }
    /// ln C per residue of `pep` against the current slice (see avx::fwd_lnc).
    pub fn fwd_lnc(&mut self, pep: &[u8]) -> Vec<f64> {
        let seq: Vec<u8> = pep.iter().map(|&c| residue_code(c)).collect();
        #[cfg(target_arch = "x86_64")]
        if let Some(om) = self.oprof.as_ref() { return super::avx::fwd_lnc(om, &seq, &mut self.avxdp); }
        super::align::fwd_lnc(self.prof.as_ref().unwrap(), &seq, &mut self.dp)
    }
    /// Forward bits of a whole chain `pep`, by a Forward that cannot lose a path.
    /// Also the state after each row of `marks` (ascending), for `fwd_bits_chain_from`.
    pub fn fwd_bits_chain(&self, pep: &[u8], marks: &[usize]) -> (f32, Vec<ChainRow>) {
        let seq: Vec<u8> = pep.iter().map(|&c| residue_code(c)).collect();
        #[cfg(target_arch = "x86_64")]
        if let Some(om) = self.oprof.as_ref() {
            let mut snaps = Vec::with_capacity(marks.len());
            let b = super::avx::fwd_bits_x(om, &seq, 0, None, marks, &mut snaps);
            return (b, snaps);
        }
        let _ = marks;
        (super::align::fwd_bits_exact(self.prof.as_ref().unwrap(), &seq), Vec::new())
    }
    /// The same for a chain that has the first `row` residues of the one `snap`
    /// was taken from (and its length): only the rows after `row` are computed.
    pub fn fwd_bits_chain_from(&self, pep: &[u8], snap: Option<&ChainRow>, row: usize) -> f32 {
        let seq: Vec<u8> = pep.iter().map(|&c| residue_code(c)).collect();
        #[cfg(target_arch = "x86_64")]
        if let (Some(om), Some(s)) = (self.oprof.as_ref(), snap) {
            return super::avx::fwd_bits_x(om, &seq, row, Some(s), &[], &mut Vec::new());
        }
        let _ = (snap, row);
        super::align::fwd_bits_exact(self.prof.as_ref().unwrap(), &seq)
    }
    /// Forward bits of `pep` against the current slice.
    pub fn fwd_bits(&mut self, pep: &[u8]) -> f32 {
        #[cfg(target_arch = "x86_64")]
        if let Some(om) = self.oprof.as_ref() {
            let seq: Vec<u8> = pep.iter().map(|&c| residue_code(c)).collect();
            return super::avx::fwd_bits(om, &seq, &mut self.avxdp);
        }
        self.one(pep).bits
    }
    pub fn one(&mut self, pep: &[u8]) -> AlnHit {
        self.run(pep).0
    }
}

pub fn translate_frame(code: Code, nt: &[u8], f: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(nt.len() / 3 + 1);
    let mut i = f;
    while i + 2 < nt.len() {
        out.push(translate(code, &nt[i..i + 3]));
        i += 3;
    }
    out
}

/// Frame (0-2 from the anchor's first base) whose translation best aligns to
/// nodes k1..k2; stops read as X. With keep > 0, also the kept span next to
/// the junction (side 0: A keeps its tail; side 1: B keeps its head) and the
/// node the cut falls at. Returns (frame relative to lo, lo, hi, k).
pub fn anchor_frame(al: &mut Aligner, hmm_id: usize, hmm: &Hmm, code: Code, nt: &[u8], k1: usize, k2: usize,
                    side: i32, keep: usize, pad: i64) -> (i64, i64, i64, usize) {
    let n = nt.len() as i64;
    let (mut lo, mut hi) = (0i64, n);
    let mut kcut = if side == 0 { k1 } else { k2 };
    al.set(hmm_id, hmm, k1, k2);
    let (mut best, mut bsc) = (0usize, f32::NEG_INFINITY);
    let frames: Vec<Vec<u8>> = (0..3)
        .map(|f| translate_frame(code, nt, f).into_iter().map(|c| if c == b'*' { b'X' } else { c }).collect())
        .collect();
    // frame by Forward alone (the bits a full run reports); only the best one is decoded
    for f in 0..3 {
        if frames[f].is_empty() {
            continue;
        }
        let b = al.fwd_bits(&frames[f]);
        if b > bsc {
            bsc = b;
            best = f;
        }
    }
    if keep > 0 && k2 + 1 - k1 > keep {
        // frame 0 when none scored
        let tr = al.one_trace(&frames[best]);
        let cut = if side == 0 { k2 - keep + 1 } else { k1 + keep - 1 };
        let mut res = 0usize;
        for &(node, i) in &tr {
            if side == 0 && node >= cut { res = i; break; }
            if side == 1 && node <= cut { res = i; }
        }
        if res > 0 {
            if side == 0 { lo = (best as i64 + 3 * (res as i64 - 1) - pad).max(0); } else { hi = (best as i64 + 3 * res as i64 + pad).min(n); }
            kcut = cut;
        }
    }
    ((((best as i64 - lo) % 3) + 3) % 3, lo, hi, kcut)
}

impl Aligner {
    /// Matched (node, residue) pairs of the optimal-accuracy path.
    pub fn one_trace(&mut self, pep: &[u8]) -> Vec<(usize, usize)> {
        self.run(pep).1
    }
    /// The same for a whole chain. The fast aligner's path stands only if its Forward
    /// and Backward scores both match the exact Forward: then neither lost a path.
    pub fn chain_trace(&mut self, pep: &[u8]) -> Vec<(usize, usize)> {
        let seq: Vec<u8> = pep.iter().map(|&c| residue_code(c)).collect();
        let p = self.prof.as_ref().unwrap();
        #[cfg(target_arch = "x86_64")]
        if let Some(om) = self.oprof.as_ref() {
            let r = super::avx::align(p, om, &seq, &mut self.avxdp);
            let bck = self.avxdp.bck_bits;
            self.avxdp.trim();
            if let Some((h, tr)) = r {
                let exact = super::avx::fwd_bits_x(om, &seq, 0, None, &[], &mut Vec::new());
                if (h.bits - exact).abs() <= CHAIN_TOL && (bck - exact).abs() <= CHAIN_TOL { return tr; }
            }
            let r = super::align::align_both(p, &seq, &mut self.dp, self.sw.crew.as_deref());
            self.dp = Dp::default();
            return r.1;
        }
        super::align::align_both(p, &seq, &mut self.dp, self.sw.crew.as_deref()).1
    }
}

/// A hit this much inside short-period runs (period 1-3, >= PERIOD_RUN residues) may be a repeat,
const MAX_PERIODIC: f32 = 0.3;
const PERIOD_RUN: usize = 10;
/// unless the model's consensus over the hit's nodes is at least this much the runs' residues.
const REF_UNIT: f32 = 0.35;

/// Share of residues inside runs repeating the residue p back (p = 1..3, best p), and the runs' residues.
fn periodic(aa: &[u8]) -> (f32, [bool; 21]) {
    let n = aa.len();
    let (mut best, mut unit) = (0usize, [false; 21]);
    for p in 1..=3usize {
        if n <= p { continue; }
        let (mut cov, mut u, mut i) = (0usize, [false; 21], 0usize);
        while i + p < n {
            if aa[i] != aa[i + p] { i += 1; continue; }
            let mut j = i;
            while j + p < n && aa[j] == aa[j + p] { j += 1; }
            if j - i + p >= PERIOD_RUN {
                cov += j - i + p;
                for &c in &aa[i..j + p] { u[residue_code(c) as usize] = true; }
            }
            i = j;
        }
        if cov > best { best = cov; unit = u; }
    }
    (best as f32 / n.max(1) as f32, unit)
}

/// A short-period repeat (e.g. (TA)n read as IYIY) that the model's consensus at nodes k1..k2 does not share.
pub fn is_repeat(aa: &[u8], hmm: &Hmm, k1: i64, k2: i64) -> bool {
    let (share, unit) = periodic(aa);
    if share < MAX_PERIODIC { return false; }
    let (a, b) = (k1.max(1) as usize, (k2.max(0) as usize).min(hmm.m));
    if b < a { return true; }
    let cons = |k: usize| (0..hmm.mat[k].len()).max_by(|&x, &y| hmm.mat[k][x].total_cmp(&hmm.mat[k][y])).unwrap_or(0);
    let n = (a..=b).filter(|&k| unit[cons(k)]).count();
    (n as f32) / ((b - a + 1) as f32) < REF_UNIT
}

/// is_repeat for an exon (oriented nt) in its frame with the fewest stops, or a tandem array.
pub fn exon_is_repeat(code: Code, nt: &[u8], hmm: &Hmm, k1: i64, k2: i64) -> bool {
    tandem(nt, hmm, k1, k2) || (0..3).map(|f| translate_frame(code, nt, f)).filter(|t| !t.is_empty())
        .min_by_key(|t| t.iter().filter(|&&c| c == b'*').count())
        .is_some_and(|t| is_repeat(&t, hmm, k1, k2))
}

/// A tandem array matches itself this far above chance at some lag, as reads::periodicity scores it,
const TANDEM_EXCESS: f64 = 0.4;
/// a lag up to MAX_LAG nt with MIN_PAIRS positions compared,
const MAX_LAG: usize = 300;
const MIN_PAIRS: usize = 60;
/// unless the model's consensus over its nodes repeats at that lag by this much: the gene's own repeat.
const REF_EXCESS: f64 = 0.2;

/// Best excess self-match of `s` over lags 1..=max_lag, and that lag. Chance comes from the
/// composition at each third position, frame unknown: codon bias alone repeats at every third lag.
fn best_lag(s: &[u8], max_lag: usize, min_pairs: usize) -> (f64, usize) {
    let mut freq = [[0f64; 256]; 3];
    let mut n = [0f64; 3];
    for (i, &c) in s.iter().enumerate() { freq[i % 3][c as usize] += 1.0; n[i % 3] += 1.0; }
    let chance = |d: usize| (0..3).map(|c| {
        let o = (c + d) % 3;
        (0..256).map(|b| freq[c][b] * freq[o][b]).sum::<f64>() / (n[c] * n[o])
    }).sum::<f64>() / 3.0;
    let e = [chance(0), chance(1), chance(2)];
    let mut best = (f64::NEG_INFINITY, 0usize);
    for p in 1..=max_lag.min(s.len().saturating_sub(min_pairs)) {
        let m = s[p..].iter().zip(s).filter(|(a, b)| a == b).count();
        let e = e[p % 3];
        let x = if e >= 1.0 { 1.0 } else { (m as f64 / (s.len() - p) as f64 - e) / (1.0 - e) };
        if x > best.0 { best = (x, p); }
    }
    best
}

/// A tandem array in `nt`, whatever its period, whatever the model holds at nodes k1..k2 aside.
pub fn tandem_array(nt: &[u8]) -> Option<usize> {
    let s = nt.to_ascii_uppercase();
    let (x, lag) = best_lag(&s, MAX_LAG, MIN_PAIRS);
    (x >= TANDEM_EXCESS).then_some(lag)
}

/// A tandem array the model's consensus at nodes k1..k2 does not share.
pub fn tandem(nt: &[u8], hmm: &Hmm, k1: i64, k2: i64) -> bool {
    let Some(lag) = tandem_array(nt) else { return false };
    if lag % 3 != 0 { return true; }
    let (a, b) = (k1.max(1) as usize, (k2.max(0) as usize).min(hmm.m));
    if b < a { return true; }
    let cons: Vec<u8> = (a..=b).map(|k| (0..hmm.mat[k].len()).max_by(|&x, &y| hmm.mat[k][x].total_cmp(&hmm.mat[k][y])).unwrap_or(0) as u8).collect();
    let u = lag / 3;
    if cons.len() < u + 10 { return true; }
    let m = cons[u..].iter().zip(&cons).filter(|(x, y)| x == y).count() as f64 / (cons.len() - u) as f64;
    let mut freq = [0usize; 256];
    for &c in &cons { freq[c as usize] += 1; }
    let e: f64 = freq.iter().map(|&c| (c as f64 / cons.len() as f64).powi(2)).sum();
    e >= 1.0 || (m - e) / (1.0 - e) < REF_EXCESS
}

#[derive(Clone, Copy)]
struct Cand {
    slo: i64,
    shi: i64,
    nmatch: i32,
    kf: i32,
    kl: i32,
    dist: i64,
    kept: bool,
    bits: f32,
    margin: f32,
    rep: bool,
    /// kept only as one of a run
    run: bool,
    /// stays only if it pays for its intron (gate::owes_intron)
    owes: bool,
}

/// Forward hits of ORFs already scored, reused by windows that share a node slice: an ORF's
/// hit and its reversal's depend only on the peptide and the slice, so a window reads the
/// same values it would compute. Key: model, slice, peptide length and two hashes of it.
/// model, slice ends, peptide length and two hashes of the peptide
type OrfKey = (usize, usize, usize, usize, u64, u64);
/// Forward bits, and both hits once a window needed them
type OrfScore = (f32, Option<(AlnHit, AlnHit)>);
type OrfShard = Mutex<HashMap<OrfKey, OrfScore>>;

/// Bits an ORF's Forward may lie under what a window asks and still be aligned: the
/// generic aligner, used when the fast one's decoding overflows, scores a little apart.
const LEAST_SLACK: f32 = 0.5;

pub struct OrfCache {
    shards: Vec<OrfShard>,
    hit: std::sync::atomic::AtomicUsize,
    miss: std::sync::atomic::AtomicUsize,
}

impl Default for OrfCache {
    fn default() -> Self { OrfCache { shards: (0..64).map(|_| Mutex::new(HashMap::new())).collect(), hit: Default::default(), miss: Default::default() } }
}

impl OrfCache {
    pub fn hits(&self) -> usize { self.hit.load(std::sync::atomic::Ordering::Relaxed) }
    pub fn misses(&self) -> usize { self.miss.load(std::sync::atomic::Ordering::Relaxed) }
    fn key(hmm_id: usize, a: usize, b: usize, aa: &[u8]) -> OrfKey {
        let h = |seed: u8| { let mut x = std::collections::hash_map::DefaultHasher::new(); seed.hash(&mut x); aa.hash(&mut x); x.finish() };
        (hmm_id, a, b, aa.len(), h(0), h(1))
    }
    fn shard(&self, k: &OrfKey) -> &OrfShard {
        &self.shards[(k.4 % self.shards.len() as u64) as usize]
    }
}

/// One gap/flank window (+ strand sequence) of a row; `start`: the row's first
/// exon reads back to a start codon of its own; `joined`: the gap's two exons join on their own. Rows go to `out`;
/// kept exons to `kept`.
#[allow(clippy::too_many_arguments)]
pub fn orf_window(al: &mut Aligner, hmm_id: usize, hmm: &Hmm, code: Code, o: &OrfOpts, id: &str, lead: &str, goff: i64,
                  strand: u8, a0: i64, b0: i64, mut alo: i64, mut ahi: i64, wseq: &[u8], start: bool, joined: bool,
                  out: &mut String, kept: &mut Vec<ChainExon>, cache: Option<&OrfCache>) {
    let w = wseq.len() as i64;
    let s: Vec<u8> = if strand == b'-' {
        let t1 = if alo != 0 { w - alo + 1 } else { 0 };
        let t2 = if ahi != 0 { w - ahi + 1 } else { 0 };
        alo = t1;
        ahi = t2;
        revcomp(wseq)
    } else {
        wseq.to_vec()
    };
    let up = (alo > 0 && alo <= w / 2) || (ahi > 0 && ahi <= w / 2);
    let dn = alo > w / 2 || ahi > w / 2;
    let a = 1.max(a0 - o.margin - if up { o.overlap } else { 0 });
    let b = (hmm.m as i64).min(b0 + o.margin + if dn { o.overlap } else { 0 });
    if b < a {
        return;
    }
    let flank = up != dn;
    // a piece between exons that join on their own is refused whatever it scores (gap_covered)
    if joined && !flank && !o.all { return; }
    let one_sided = o.anchored && flank;
    // the ORFs, stop to stop: residues and start
    let mut orfs: Vec<(Vec<u8>, i64)> = Vec::new();
    for f in 0..3usize {
        let mut aa: Vec<u8> = Vec::new();
        let mut start = f as i64;
        let mut i = f;
        while i + 2 < s.len() {
            let c = translate(code, &s[i..i + 3]);
            if c != b'*' {
                aa.push(c);
            } else {
                if aa.len() >= o.min_aa { orfs.push((std::mem::take(&mut aa), start)); }
                aa.clear();
                start = i as i64 + 3;
            }
            i += 3;
        }
        if aa.len() >= o.min_aa { orfs.push((aa, start)); }
    }
    let adj = if orfs.len() > 1 { (orfs.len() as f32).log2() } else { 0.0 };
    // an ORF whose Forward falls short of any piece the window could keep needs no alignment
    let filter = !(o.all || o.decoy || (o.rank && flank));
    let dist_of = |slo: i64, shi: i64| {
        let mut d = 1i64 << 30;
        if alo > 0 { d = d.min(if slo > alo { slo - alo } else if alo > shi { alo - shi } else { 0 }); }
        if ahi > 0 { d = d.min(if ahi > shi { ahi - shi } else if slo > ahi { slo - ahi } else { 0 }); }
        d
    };
    let mut cands: Vec<Cand> = Vec::new();
    let mut score = |aa: &[u8], start: i64, cands: &mut Vec<Cand>| {
        let n = aa.len() as i64;
        let (mut ca, mut cb) = (a, b);
        if one_sided {
            if up { cb = b.min(a + n + 10) } else { ca = a.max(b - n - 10) }
        }
        // the peptide's hit and its reversal's, from the cache when a window sharing the slice scored it
        let key = cache.map(|_| OrfCache::key(hmm_id, ca as usize, cb as usize, aa));
        let got = match (cache, key) { (Some(c), Some(k)) => c.shard(&k).lock().unwrap().get(&k).copied(), _ => None };
        if let Some(c) = cache { (if got.is_some() { &c.hit } else { &c.miss }).fetch_add(1, std::sync::atomic::Ordering::Relaxed); }
        let (olo, ohi) = (start + 1, start + 3 * n);
        let (hf, hr) = match got {
            Some((_, Some(x))) => x,
            _ => {
                al.set(hmm_id, hmm, ca as usize, cb as usize);
                if filter {
                    let bits = got.map_or_else(|| al.fwd_bits(aa), |g| g.0);
                    if bits < least_bits(flank, dist_of(olo, ohi), n, adj, o) - LEAST_SLACK {
                        if let (Some(c), Some(k), true) = (cache, key, got.is_none()) { c.shard(&k).lock().unwrap().insert(k, (bits, None)); }
                        cands.push(Cand { slo: olo, shi: ohi, nmatch: 0, kf: 0, kl: 0, dist: 0, kept: false, bits, margin: 0.0, rep: false, run: false, owes: false });
                        return;
                    }
                }
                let ra: Vec<u8> = aa.iter().rev().copied().collect();
                let x = (al.one(aa), al.one(&ra));
                if let (Some(c), Some(k)) = (cache, key) { c.shard(&k).lock().unwrap().insert(k, (x.0.bits, Some(x))); }
                x
            }
        };
        let (fh, rh) = if o.decoy { (hr, hf) } else { (hf, hr) };
        let slo = if fh.nmatch > 0 { start + 3 * (fh.rf as i64 - 1) + 1 } else { olo };
        let shi = if fh.nmatch > 0 { start + 3 * fh.rl as i64 } else { ohi };
        let d = dist_of(slo, shi);
        let rev: Vec<u8>;
        let fp: &[u8] = if o.decoy { rev = aa.iter().rev().copied().collect(); &rev } else { aa };
        let rep = fh.nmatch > 0 && (is_repeat(&fp[(fh.rf - 1) as usize..fh.rl as usize], hmm, fh.kf as i64, fh.kl as i64)
            || (fh.nmatch >= o.minm && fh.bits - rh.bits >= o.revthr && tandem(&s[(slo - 1) as usize..shi as usize], hmm, fh.kf as i64, fh.kl as i64)));
        cands.push(Cand { slo, shi, nmatch: fh.nmatch, kf: fh.kf, kl: fh.kl, dist: d, kept: false, bits: fh.bits, margin: fh.bits - rh.bits, rep, run: false, owes: false });
    };
    for (aa, start) in &orfs { score(aa, *start, &mut cands); }
    let piece = |c: &Cand, cands: &[Cand]| {
        let charge = if o.rank && flank {
            (1.0 + cands.iter().filter(|x| x.dist < c.dist).count() as f32).log2()
        } else { adj };
        // the row's exon is before the window (up), after it (dn), or both
        let (from_up, to_dn) = (c.kf as i64 - a0, b0 - c.kl as i64);
        let skip = if !dn { from_up } else if !up { to_dn } else { from_up.min(to_dn) };
        Piece { bits: c.bits, margin: c.margin, charge, nmatch: c.nmatch, aa: (c.shi - c.slo + 1) / 3, repeat: c.rep,
                dist: c.dist, skip, flank, lead: dn && !up, start, joined }
    };
    for n in 0..cands.len() {
        let p = piece(&cands[n], &cands);
        (cands[n].kept, cands[n].owes) = (keep_piece(&p, o), owes_intron(&p));
    }
    if flank && o.runs {
        // the best run leading away from the row's exon: position and nodes as they
        // grow that way (mirrored before the exon)
        let away = |c: &Cand| if up { (c.slo, c.shi, c.kf as i64, c.kl as i64) } else { (-c.shi, -c.slo, -(c.kl as i64), -(c.kf as i64)) };
        let mut ord: Vec<usize> = (0..cands.len()).filter(|&n| !cands[n].kept && cands[n].nmatch > 0 && in_run(&piece(&cands[n], &cands), o)).collect();
        ord.sort_by_key(|&n| away(&cands[n]).0);
        // sum: bits of the best run ending at each piece; from: the piece before it
        let (mut sum, mut from) = (vec![f32::NEG_INFINITY; ord.len()], vec![usize::MAX; ord.len()]);
        for i in 0..ord.len() {
            let (lo, _, kf, kl) = away(&cands[ord[i]]);
            if run_start(&piece(&cands[ord[i]], &cands)) { sum[i] = cands[ord[i]].bits; }
            for j in 0..i {
                let (_, phi, _, pkl) = away(&cands[ord[j]]);
                if sum[j] > f32::NEG_INFINITY && kl > pkl && run_next(lo - phi - 1, kf - pkl - 1, MIN_INTRON as i64)
                    && sum[j] + cands[ord[i]].bits > sum[i] {
                    sum[i] = sum[j] + cands[ord[i]].bits;
                    from[i] = j;
                }
            }
        }
        let best = (0..ord.len()).filter(|&i| from[i] != usize::MAX).max_by(|&x, &y| sum[x].partial_cmp(&sum[y]).unwrap_or(std::cmp::Ordering::Equal));
        if let Some(mut i) = best {
            let mut run = vec![ord[i]];
            while from[i] != usize::MAX { i = from[i]; run.push(ord[i]); }
            if keep_run(sum[best.unwrap()], run.len(), adj, o) {
                for n in run { cands[n].kept = true; cands[n].run = true; }
            }
        }
    }
    // by bits; a piece that owes its intron displaces none that owes nothing. A piece goes when it overlaps one kept before
    // it by over half the shorter node span, or the two lie in crossed order (one first along the window, coding
    // orientation, the other first in the model): crossed pieces cannot both be exons of this gene.
    cands.sort_by(|x, y| x.owes.cmp(&y.owes).then(y.bits.partial_cmp(&x.bits).unwrap_or(std::cmp::Ordering::Equal)));
    for k in 0..cands.len() {
        if !cands[k].kept { continue; }
        let x = cands[k];
        let clash = |y: &Cand| {
            let ov = x.kl.min(y.kl) - x.kf.max(y.kf) + 1;
            let sh = (x.kl - x.kf).min(y.kl - y.kf) + 1;
            let (a, b) = if x.slo < y.slo { (&x, y) } else { (y, &x) };
            let crossed = x.nmatch > 0 && y.nmatch > 0 && x.slo != y.slo && !(a.kf < b.kf && a.kl < b.kl);
            2 * ov > sh || crossed
        };
        if cands[..k].iter().any(|y| y.kept && clash(y)) { cands[k].kept = false; }
    }
    for c in &cands {
        if !c.kept && !o.all { continue; }
        let (mut slo, mut shi) = (c.slo, c.shi);
        if strand == b'-' { slo = w - c.shi + 1; shi = w - c.slo + 1; }
        let _ = writeln!(out, "{lead}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{id}", goff + slo, goff + shi,
                         c.bits, c.margin, c.nmatch, c.kf, c.kl, c.dist, if c.run { 2 } else { c.kept as i32 });
        if c.kept {
            kept.push(ChainExon { start: goff + slo, end: goff + shi, k1: c.kf as i64, k2: c.kl as i64, src: SRC_ORF, codon: 0, bits: c.bits, run: c.run, owes: c.owes, five: 0 });
        }
    }
}

#[cfg(test)]
#[path = "../tests/genome_orf.rs"]
mod tests;
