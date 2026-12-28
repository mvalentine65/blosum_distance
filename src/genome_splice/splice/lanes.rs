//! kernel_body() four model rows at a time (AVX2, one f64 lane per row).
//!
//! Rows go in blocks of four. At step t lane j holds row r0+3-j at column t-3+j, so a lane's own earlier columns are
//! the same lane some steps back, and the row above at the same column is lane j+1 one step back. The last row of the
//! block above comes from the `edge` arrays, which each block overwrites behind itself. Blocks advance in tiles of
//! TILE steps, each block three steps behind the one above, so a tile's state stays in cache. Every addition and
//! comparison is kernel_body's, in its order: scores, pointers and ties come out the same.
//!
//! Idle workers (crew) take tiles of a long locus: whoever takes a tile runs every block over it, each block once the
//! tile to the left is done with that block. A block then has its own past and the row above complete, and the blocks
//! below are far enough behind not to need what it overwrites, so the order of the work changes, not its result.

use super::*;
use super::super::crew::Share;
use super::super::orf::Aligner;
use std::arch::x86_64::*;
use std::sync::atomic::{AtomicUsize, Ordering};

const L: usize = 4;
/// Column arrays start this many columns before column 0 and run as far past the last.
const PAD: usize = 8;
const TILE: usize = 512;
/// Columns a step reads ahead of its last lane (the codon a split one ending there competes with).
const AHEAD: usize = 3;
const YES: f64 = f64::from_bits(u64::MAX);
const NO: f64 = 0.0;

/// Per column, what a cell there may do: masks (all ones or 0) and scores.
struct Columns {
    codon: [*mut f64; 2], // a codon may end here: [any row, anchor row]
    insert: *mut f64, stop: *mut f64,
    shift1: *mut f64, shift2: *mut f64,
    zone: *mut f64, near: *mut f64, intron: *mut f64, skip: *mut f64, reset: *mut f64,
    don: *mut f64, acc: *mut f64, valid: *mut f64,
    open1: [*mut f64; 2], open2: [*mut f64; 2], // a split codon's donor: [any node, anchor node]
    close1: [*mut f64; 2], close2: [*mut f64; 2],
    aa: *mut u8,
}
const COLUMNS: usize = 23;

/// What the columns are worked out from.
struct Marks<'a> { ok: &'a [bool], in_gap: &'a [bool], wl: &'a [bool], bar: &'a [bool], gapb: &'a [bool], ins_stop: bool, stop: f64 }

impl Columns {
    /// Over `at`: room for COLUMNS arrays of n, zeros.
    unsafe fn over(at: *mut f64, n: usize) -> Columns {
        let c = |i: usize| at.add(i * n);
        Columns {
            codon: [c(0), c(1)], insert: c(2), stop: c(3), shift1: c(4), shift2: c(5), zone: c(6), near: c(7), intron: c(8), skip: c(9), reset: c(10),
            don: c(11), acc: c(12), valid: c(13), open1: [c(14), c(15)], open2: [c(16), c(17)], close1: [c(18), c(19)], close2: [c(20), c(21)],
            aa: c(22) as *mut u8,
        }
    }

    /// Work out places i0..i1 of every array (a place is a column + PAD); those off the locus allow nothing.
    unsafe fn fill(&self, t: &Tables, m: &Marks, i0: usize, i1: usize) {
        let d = t.d;
        let yes = |b: bool| if b { YES } else { NO };
        let base = |p: usize| t.tb[p] < 4 && !m.bar[p];
        for i in i0..i1 {
            // the buffer may hold an earlier locus: every array is written
            let set = |a: *mut f64, v: f64| *a.add(i) = v;
            let on = i >= PAD && i - PAD <= d;
            let k = i.wrapping_sub(PAD);
            let ck = if on { t.codaa[k] } else { -1 };
            let cod = on && k >= 3 && ck >= 0 && m.ok[k];
            set(self.valid, yes(on));
            set(self.codon[0], yes(cod));
            set(self.codon[1], yes(cod && !m.in_gap[k]));
            set(self.insert, yes(on && (m.ins_stop || ck != RES_STOP as i32)));
            set(self.stop, if ck == RES_STOP as i32 { m.stop } else { 0.0 });
            *self.aa.add(i) = ck.max(0) as u8;
            set(self.shift1, yes(on && k >= 1 && !m.wl[k - 1]));
            set(self.shift2, yes(on && k >= 2 && !m.wl[k - 1] && !m.wl[k - 2]));
            let inside = on && k < d;
            let (z, ki, don, acc) = if inside { (t.zstart[k], k as i64, t.don[k], t.acc[k]) } else { (-1, 0, NEG, NEG) };
            set(self.zone, yes(z >= 0));
            set(self.near, yes(z >= 0 && ki > z));
            set(self.intron, yes(z >= 0 && ki - MIN_INTRON as i64 + 1 >= z));
            set(self.skip, yes(z >= 0 && ki - SKIP_INTRON as i64 + 1 >= z));
            set(self.reset, yes(z >= 0 && (ki <= z || k == 0)));
            set(self.don, don);
            set(self.acc, acc);
            for a in 0..2 {
                let free = |p: usize| base(p) && !(a == 1 && m.gapb[p]);
                set(self.open1[a], yes(don > HALF && k >= 1 && free(k - 1)));
                set(self.open2[a], yes(don > HALF && k >= 2 && free(k - 2) && free(k - 1)));
                let shut = z >= 0 && acc > HALF && free(k + 1);
                set(self.close2[a], yes(shut));
                set(self.close1[a], yes(shut && k + 2 <= d && free(k + 2)));
            }
        }
    }
}

/// Where tiles write: the edge (the row above the next block, by column), the pointers and the end scores.
/// Two tiles never write the same place at once.
#[derive(Clone, Copy)]
struct To { bin: *mut f64, h1: *mut f64, h2: *mut f64, h1d: *mut i64, h2d: *mut i64, ml: *mut f64, x: *mut f64, il: *mut f64, il1: *mut f64, il2: *mut f64,
            ptr: *mut u32, md: *mut i32, last: *mut f64 }
const EDGES: usize = 10;

impl To {
    /// No row above yet at places i0..i1.
    unsafe fn clear(&self, i0: usize, i1: usize) {
        for a in [self.bin, self.h1, self.h2, self.ml, self.x, self.il, self.il1, self.il2] { std::slice::from_raw_parts_mut(a.add(i0), i1 - i0).fill(NEG); }
        for a in [self.h1d, self.h2d] { std::slice::from_raw_parts_mut(a.add(i0), i1 - i0).fill(-1); }
    }
}

/// A fill others may take tiles of.
struct Wave<'a> {
    t: &'a Tables, c: Columns, marks: Marks<'a>, em12: &'a [[f64; 128]], emx: &'a [[f64; 20]], emtop: &'a [f64],
    ra: i64, rb: i64, fs: f64, skip_open: f64,
    to: To, blocks: *mut Block, nb: usize,
    tiles: usize, steps: usize, places: usize,
    next: AtomicUsize,
    /// per block, the tiles done
    done: Vec<Counter>,
    crew: Option<&'a Crew>,
}
/// On a cache line of its own.
#[repr(align(64))]
struct Counter(AtomicUsize);
unsafe impl Sync for Wave<'_> {}

impl Wave<'_> {
    /// Take tiles until none is left.
    #[target_feature(enable = "avx2")]
    unsafe fn run(&self) {
        loop {
            let n = self.next.fetch_add(1, Ordering::Relaxed);
            if n >= self.tiles { return; }
            let t0 = n * TILE;
            // the places this tile is the first to read; block 0 waits for the tile to the left, and so for its places
            let i0 = if n == 0 { 0 } else { (t0 + PAD + AHEAD).min(self.places) };
            let i1 = if n + 1 == self.tiles { self.places } else { (t0 + TILE + PAD + AHEAD).min(self.places) };
            self.c.fill(self.t, &self.marks, i0, i1);
            self.to.clear(i0, i1);
            for b in 0..self.nb {
                let mut spins = 0u32;
                while self.done[b].0.load(Ordering::Acquire) < n {
                    spins += 1;
                    if spins < 200 { std::hint::spin_loop(); } else {
                        if self.crew.is_some_and(|c| c.failed()) { panic!("another exonfill worker panicked"); }
                        std::thread::yield_now();
                    }
                }
                // block b runs three steps behind block b - 1
                let (lo, hi) = (t0.saturating_sub(3 * b), (t0 + TILE).saturating_sub(3 * b).min(self.steps));
                if lo < hi {
                    tile(self.t, &self.c, self.to, &mut *self.blocks.add(b), self.em12, self.emx, self.emtop, b * L, lo, hi, self.ra, self.rb, self.fs, self.skip_open);
                }
                self.done[b].0.store(n + 1, Ordering::Release);
            }
        }
    }
    /// Every tile is done.
    fn settle(&self) {
        while self.done[self.nb - 1].0.load(Ordering::Acquire) < self.tiles {
            if self.crew.is_some_and(|c| c.failed()) { panic!("another exonfill worker panicked"); }
            std::thread::yield_now();
        }
    }
}

impl Share for Wave<'_> {
    fn open(&self) -> bool { self.next.load(Ordering::Relaxed) + 1 < self.tiles }
    fn help(&self, _: &mut Aligner) { unsafe { self.run() } }
}

/// Cells of a fill worth offering to idle workers.
const SHARE_CELLS: usize = if cfg!(test) { 1 } else { 1_000_000 };

/// One lane's open split-codon entries, and their best and worst.
#[derive(Clone, Copy)]
struct Open { o1: [f64; 4], d1: [i32; 4], o2: [f64; 16], d2: [i32; 16] }
const SHUT: Open = Open { o1: [NEG; 4], d1: [-1; 4], o2: [NEG; 16], d2: [-1; 16] };

/// A block's own past: 64 steps of the donors, 8 of the rest.
struct Block {
    e0: [__m256d; 64], e1: [__m256d; 64], e2: [__m256d; 64],
    bin: [__m256d; 8], ml: [__m256d; 8], x: [__m256d; 8], y: [__m256d; 8], bp: [__m256d; 8], ir: [__m256d; 8],
    il: [__m256d; 8], il1: [__m256d; 8], il2: [__m256d; 8], h1: [__m256d; 8], h2: [__m256d; 8], em: [__m256d; 8],
    h1d: [__m256i; 8], h2d: [__m256i; 8],
    open: [Open; 4], max1: [f64; 4], max2: [f64; 4], min1: [f64; 4], min2: [f64; 4],
}

#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
pub(super) unsafe fn kernel(t: &Tables, ok: &[bool], in_gap: &[bool], wl: &[bool], bar: &[bool], gapb: &[bool], ra: i64, rb: i64, fs: f64, skip_open: f64, ins_stop: bool, p: &mut SpliceWork) {
    let (lp, d) = (t.lp, t.d);
    let d1 = d + 1;
    assert!(ok.len() == d1 && in_gap.len() == d1 && wl.len() == d1 && bar.len() == d1 && gapb.len() == d1 && t.codaa.len() == d1 && t.tb.len() == d1 && t.don.len() == d && t.acc.len() == d);
    assert!(p.ptr.len() >= (lp + 1) * d1 && p.md.len() >= (lp + 1) * d1 && p.last.len() >= d1);
    let nc = d1 + 2 * PAD;
    p.cols.grow((COLUMNS + EDGES) * nc, true);
    // per row, emissions regrouped by the acceptor-side bases: [x*4 + b] then 64 + [y*16 + c]; the best of all and of each group
    let mut em12 = vec![[0f64; 128]; lp];
    let mut emx = vec![[NEG; 20]; lp];
    let mut emtop = vec![NEG; lp];
    for r in 0..lp {
        let mut emr = [0f64; 64];
        for i in 0..64 { emr[i] = t.em[r][t.cod64[i]]; }
        for b in 0..4 { for x in 0..16 { em12[r][x * 4 + b] = emr[b * 16 + x]; } }
        for q in 0..16 { for y in 0..4 { em12[r][64 + y * 16 + q] = emr[(q >> 2) * 16 + (q & 3) * 4 + y]; } }
        for x in 0..16 { emx[r][x] = em12[r][x * 4..x * 4 + 4].iter().copied().fold(NEG, f64::max); }
        for y in 0..4 { emx[r][16 + y] = em12[r][64 + y * 16..80 + y * 16].iter().copied().fold(NEG, f64::max); }
        emtop[r] = emr.iter().copied().fold(NEG, f64::max);
    }
    let nv = _mm256_set1_pd(NEG);
    let none = _mm256_set1_epi64x(-1);
    let nb = lp / L + 1;
    let mut blocks: Vec<Block> = (0..nb).map(|_| Block {
        e0: [nv; 64], e1: [nv; 64], e2: [nv; 64], bin: [nv; 8], ml: [nv; 8], x: [nv; 8], y: [nv; 8], bp: [nv; 8], ir: [nv; 8],
        il: [nv; 8], il1: [nv; 8], il2: [nv; 8], h1: [nv; 8], h2: [nv; 8], em: [nv; 8], h1d: [none; 8], h2d: [none; 8],
        open: [SHUT; 4], max1: [NEG; 4], max2: [NEG; 4], min1: [NEG; 4], min2: [NEG; 4],
    }).collect();
    let steps = d1 + L - 1;
    let at = p.cols.as_mut_ptr();
    let edge = |i: usize| at.add((COLUMNS + i) * nc);
    let to = To {
        bin: edge(0), h1: edge(1), h2: edge(2), ml: edge(3), x: edge(4), il: edge(5), il1: edge(6), il2: edge(7),
        h1d: edge(8) as *mut i64, h2d: edge(9) as *mut i64, ptr: p.ptr.as_mut_ptr(), md: p.md.as_mut_ptr(), last: p.last.as_mut_ptr(),
    };
    let crew = p.crew.as_deref().filter(|_| (lp + 1) * d1 >= SHARE_CELLS);
    let wave = Wave {
        t, c: Columns::over(at, nc), marks: Marks { ok, in_gap, wl, bar, gapb, ins_stop, stop: t.em[0][RES_STOP] }, em12: &em12, emx: &emx, emtop: &emtop, ra, rb, fs, skip_open, to, blocks: blocks.as_mut_ptr(), nb,
        tiles: (steps + 3 * (nb - 1)).div_ceil(TILE), steps, places: nc, next: AtomicUsize::new(0),
        done: (0..nb).map(|_| Counter(AtomicUsize::new(0))).collect(), crew,
    };
    match crew {
        Some(crew) => crew.offer(&wave, || { wave.run(); wave.settle(); }),
        None => wave.run(),
    }
}

macro_rules! ld { ($v:expr, $i:expr) => { _mm256_loadu_pd(($v as *const f64).add($i)) } }

#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn tile(t: &Tables, c: &Columns, to: To, s: &mut Block, em12: &[[f64; 128]], emx: &[[f64; 20]], emtop: &[f64],
               r0: usize, lo: usize, hi: usize, ra: i64, rb: i64, fs: f64, skip_open: f64) {
    let (lp, d) = (t.lp, t.d);
    let d1 = d + 1;
    let row = |j: usize| r0 + 3 - j;
    // per lane, the row's own numbers
    let lane = |g: &dyn Fn(usize) -> f64| -> __m256d { let v: [f64; 4] = std::array::from_fn(|j| g(row(j))); _mm256_loadu_pd(v.as_ptr()) };
    let tr = |i: usize, above: bool| lane(&|r| if above { if r > 0 && r <= lp { t.t[i][r - 1] } else { NEG } } else if r <= lp { t.t[i][r] } else { NEG });
    let (t_mm, t_mi, t_ym, t_yy, t_xm) = (tr(0, false), tr(1, false), tr(3, false), tr(4, false), tr(5, false));
    let (t_mx, t_xx) = (tr(2, true), tr(6, true));
    let flag = |g: &dyn Fn(usize) -> bool| lane(&|r| if g(r) { YES } else { NO });
    let anchor = flag(&|r| r as i64 <= ra || r as i64 >= rb);
    let next_anchor = flag(&|r| (r + 1) as i64 <= ra || (r + 1) as i64 >= rb);
    let below = flag(&|r| r > 0);
    let inner = flag(&|r| r < lp);
    let top = lane(&|r| if r < lp { emtop[r] } else { NEG });
    let em_row: [*const f64; 4] = std::array::from_fn(|j| t.em[row(j).min(lp - 1)].as_ptr());
    let em_up = t.em[r0.max(1) - 1].as_ptr(); // node r0 (row 0 has none and never reads it)
    let first = (0..4).find(|&j| row(j) <= lp).unwrap(); // lanes under it are past the last row
    let last_lane = (0..4).find(|&j| row(j) == lp);
    let (nv, hv, fv, sv) = (_mm256_set1_pd(NEG), _mm256_set1_pd(HALF), _mm256_set1_pd(fs), _mm256_set1_pd(skip_open));
    let zero = _mm256_setzero_pd();
    let gt = |a: __m256d, b: __m256d| _mm256_cmp_pd::<_CMP_GT_OQ>(a, b);
    let and = |a: __m256d, b: __m256d| _mm256_and_pd(a, b);
    let or = |a: __m256d, b: __m256d| _mm256_or_pd(a, b);
    let add = |a: __m256d, b: __m256d| _mm256_add_pd(a, b);
    let pick = |m: __m256d, a: __m256d, b: __m256d| _mm256_blendv_pd(b, a, m);
    // the choice a mask makes, as a small integer
    let num = |m: __m256d, v: i64| _mm256_and_si256(_mm256_castpd_si256(m), _mm256_set1_epi64x(v));
    let picki = |m: __m256d, a: __m256i, b: __m256i| _mm256_blendv_epi8(b, a, _mm256_castpd_si256(m));
    let one = |v: i64| _mm256_set1_epi64x(v);
    let bits = |m: __m256d| _mm256_movemask_pd(m) as u32;
    // the row above: one lane up, the block's top row from the edge
    let up = |v: __m256d, e: f64| _mm256_permute4x64_pd::<0b00_11_10_01>(_mm256_blend_pd::<1>(v, _mm256_castpd128_pd256(_mm_set_sd(e))));
    let upi = |v: __m256i, e: i64| _mm256_permute4x64_epi64::<0b00_11_10_01>(_mm256_blend_epi32::<3>(v, _mm256_castsi128_si256(_mm_set_epi64x(0, e))));
    let pack = _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);

    for k3 in lo..hi {
        // lane j is at column k3 - 3 + j; i is lane 0's place in the column arrays, i3 lane 3's
        let i = k3 + PAD - 3;
        let i3 = k3 + PAD;
        let (n, n1, n2, n3, n4) = (k3 & 7, k3.wrapping_sub(1) & 7, k3.wrapping_sub(2) & 7, k3.wrapping_sub(3) & 7, k3.wrapping_sub(4) & 7);
        let q = k3 & 63;
        let q29 = k3.wrapping_sub(MIN_INTRON - 1) & 63;
        let q59 = k3.wrapping_sub(SKIP_INTRON - 1) & 63;
        let codon = |at: usize, anc: __m256d| pick(anc, ld!(c.codon[1], at), ld!(c.codon[0], at));
        // node r+1's emission of the codon ending three columns on; node r's here is the lane above's of four steps ago
        let aa = |j: usize| *em_row[j].add(*c.aa.add(i + 3 + j) as usize);
        let em_next = _mm256_setr_pd(aa(0), aa(1), aa(2), aa(3));
        s.em[n] = em_next;
        let em = up(s.em[n4], *em_up.add(*c.aa.add(i3) as usize));
        let cod = codon(i, anchor);
        let dk = ld!(c.don, i);

        // match: a whole codon, or one split by an intron
        let b3 = up(s.bin[n4], *to.bin.add(i3 - 3));
        let m1 = and(cod, gt(b3, hv));
        let mut best = pick(m1, add(b3, em), nv);
        let mut from = num(m1, 1);
        let v = up(s.h1[n4], *to.h1.add(i3 - 3));
        let m2 = gt(v, best);
        best = pick(m2, v, best);
        from = picki(m2, one(2), from);
        let v = up(s.h2[n3], *to.h2.add(i3 - 2));
        let m3 = gt(v, best);
        best = pick(m3, v, best);
        from = picki(m3, one(3), from);
        let live = gt(best, hv);
        let mk = pick(live, best, nv);
        let mut w = _mm256_slli_epi64::<{ B_M as i32 }>(_mm256_and_si256(_mm256_castpd_si256(live), from));
        let split = bits(and(live, or(m2, m3)));
        if split != 0 {
            let dn = picki(m3, upi(s.h2d[n3], *to.h2d.add(i3 - 2)), upi(s.h1d[n4], *to.h1d.add(i3 - 3)));
            let mut a = [0i64; 4];
            _mm256_storeu_si256(a.as_mut_ptr() as *mut __m256i, dn);
            for j in first..4 { if split >> j & 1 == 1 { *to.md.add(row(j) * d1 + k3 + j - 3) = a[j] as i32; } }
        }
        // skipped node
        let vo = add(up(s.ml[n1], *to.ml.add(i3)), t_mx);
        let ve = add(up(s.x[n1], *to.x.add(i3)), t_xx);
        let any = or(gt(vo, hv), gt(ve, hv));
        let ext = gt(ve, vo);
        let xk = pick(any, pick(ext, ve, vo), nv);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_X as i32 }>(_mm256_and_si256(_mm256_castpd_si256(any), picki(ext, one(2), one(1)))));
        let ge = _mm256_cmp_pd::<_CMP_GE_OQ>(mk, xk);
        let bpv = pick(ge, mk, xk);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_BP as i32 }>(_mm256_and_si256(_mm256_castpd_si256(below), picki(ge, one(1), one(2)))));
        // inserted codon
        let yst = ld!(c.stop, i);
        let vo = add(add(s.ml[n3], t_mi), yst);
        let ve = add(add(s.y[n3], t_yy), yst);
        let any = and(and(cod, ld!(c.insert, i)), or(gt(vo, hv), gt(ve, hv)));
        let ext = gt(ve, vo);
        let yk = pick(any, pick(ext, ve, vo), nv);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_Y as i32 }>(_mm256_and_si256(_mm256_castpd_si256(any), picki(ext, one(2), one(1)))));
        // frameshift of one or two bases
        let v = s.bp[n1];
        let m1 = and(ld!(c.shift1, i), gt(v, hv));
        let mut fk = pick(m1, add(v, fv), nv);
        let mut from = num(m1, 2);
        let v = s.bp[n2];
        let v2 = add(v, fv);
        let m2 = and(and(ld!(c.shift2, i), gt(v, hv)), gt(v2, fk));
        fk = pick(m2, v2, fk);
        from = picki(m2, one(3), from);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_F as i32 }>(from));
        // best way to end an exon here
        let (mut e, mut from) = (mk, _mm256_setzero_si256());
        for (v, no) in [(xk, 1), (yk, 2), (fk, 3)] { let m = gt(v, e); e = pick(m, v, e); from = picki(m, one(no), from); }
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_E as i32 }>(from));
        let e0 = pick(and(gt(dk, hv), gt(e, hv)), add(e, dk), nv);
        // introns between codons, plain and node-skipping
        let (zone, near, intron, skip) = (ld!(c.zone, i), ld!(c.near, i), ld!(c.intron, i), ld!(c.skip, i));
        let ir1 = s.ir[n1];
        let m1 = and(near, gt(ir1, hv));
        let mut irk = pick(m1, ir1, nv);
        let v = s.e0[q29];
        let m2 = and(intron, gt(v, irk));
        irk = pick(m2, v, irk);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_I as i32 }>(picki(m2, one(2), num(m1, 1))));
        let il_1 = s.il[n1];
        let m1 = and(near, gt(il_1, hv));
        let mut ilk = pick(m1, il_1, nv);
        let v = add(s.e0[q59], sv);
        let m2 = and(skip, gt(v, ilk));
        ilk = pick(m2, v, ilk);
        let v = up(s.il[n1], *to.il.add(i3));
        let m3 = and(and(zone, below), and(gt(v, hv), gt(v, ilk)));
        ilk = pick(m3, v, ilk);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_IL as i32 }>(picki(m3, one(3), picki(m2, one(2), num(m1, 1)))));
        // node-skipping introns inside a codon
        macro_rules! split_skip { ($st:ident, $ev:ident, $bit:ident) => {{
            let own = s.$st[n1];
            let m1 = and(near, gt(own, hv));
            let mut v0 = pick(m1, own, nv);
            let ev = s.$ev[q59];
            let v = add(ev, sv);
            let m2 = and(and(skip, gt(ev, hv)), gt(v, v0));
            v0 = pick(m2, v, v0);
            let v = up(own, *to.$st.add(i3));
            let m3 = and(and(zone, below), and(gt(v, hv), gt(v, v0)));
            v0 = pick(m3, v, v0);
            w = _mm256_or_si256(w, _mm256_slli_epi64::<{ $bit as i32 }>(picki(m3, one(3), picki(m2, one(2), num(m1, 1)))));
            v0
        }} }
        let il1k = split_skip!(il1, e1, B_IL1);
        let il2k = split_skip!(il2, e2, B_IL2);
        // out of an intron
        let a1 = ld!(c.acc, i - 1);
        let can = gt(a1, hv);
        let m1 = and(can, gt(ir1, hv));
        let mut ak = pick(m1, add(ir1, a1), nv);
        let v = add(il_1, a1);
        let m2 = and(and(can, gt(il_1, hv)), gt(v, ak));
        ak = pick(m2, v, ak);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_A as i32 }>(picki(m2, one(2), num(m1, 1))));
        // node r done; row 0 may start anywhere
        let (mut ml, mut from) = (mk, one(1));
        for (v, no) in [(fk, 2), (ak, 3)] { let m = gt(v, ml); ml = pick(m, v, ml); from = picki(m, one(no), from); }
        ml = pick(ld!(c.valid, i), pick(below, ml, zero), nv);
        from = picki(below, from, one(4));
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_ML as i32 }>(from));
        let (mut bi, mut from) = (add(ml, t_mm), one(1));
        for (v, no) in [(add(yk, t_ym), 2), (add(xk, t_xm), 3)] { let m = gt(v, bi); bi = pick(m, v, bi); from = picki(m, one(no), from); }
        let m = gt(bi, hv);
        let bin = pick(m, bi, nv);
        w = _mm256_or_si256(w, _mm256_slli_epi64::<{ B_BIN as i32 }>(_mm256_and_si256(_mm256_castpd_si256(m), from)));
        // split codons: donors one and two bases into the next node's codon
        let v = s.bin[n1];
        let e1 = pick(and(pick(next_anchor, ld!(c.open1[1], i), ld!(c.open1[0], i)), gt(v, hv)), add(v, dk), nv);
        let v = s.bin[n2];
        let e2 = pick(and(pick(next_anchor, ld!(c.open2[1], i), ld!(c.open2[0], i)), gt(v, hv)), add(v, dk), nv);
        let reset = bits(ld!(c.reset, i));
        if reset != 0 {
            for j in 0..4 { if reset >> j & 1 == 1 { s.open[j] = SHUT; s.max1[j] = NEG; s.max2[j] = NEG; s.min1[j] = NEG; s.min2[j] = NEG; } }
        }
        let v1 = s.e1[q29];
        let v2 = s.e2[q29];
        let n1m = bits(and(and(intron, gt(v1, hv)), gt(v1, ld!(s.min1.as_ptr(), 0))));
        let n2m = bits(and(and(intron, gt(v2, hv)), gt(v2, ld!(s.min2.as_ptr(), 0))));
        if n1m | n2m != 0 {
            let (mut a1, mut a2) = ([0f64; 4], [0f64; 4]);
            _mm256_storeu_pd(a1.as_mut_ptr(), v1);
            _mm256_storeu_pd(a2.as_mut_ptr(), v2);
            for j in 0..4 {
                let dd = (k3 + j).wrapping_sub(3 + MIN_INTRON - 1);
                let o = &mut s.open[j];
                if n1m >> j & 1 == 1 {
                    let b = t.tb[dd - 1] as usize;
                    if a1[j] > o.o1[b] {
                        o.o1[b] = a1[j]; o.d1[b] = dd as i32;
                        if a1[j] > s.max1[j] { s.max1[j] = a1[j]; }
                        s.min1[j] = o.o1.iter().copied().fold(f64::INFINITY, f64::min);
                    }
                }
                if n2m >> j & 1 == 1 {
                    let b = t.tb[dd - 2] as usize * 4 + t.tb[dd - 1] as usize;
                    if a2[j] > o.o2[b] {
                        o.o2[b] = a2[j]; o.d2[b] = dd as i32;
                        if a2[j] > s.max2[j] { s.max2[j] = a2[j]; }
                        s.min2[j] = o.o2.iter().copied().fold(f64::INFINITY, f64::min);
                    }
                }
            }
        }
        // acceptors: an entry is read only when it beats the whole codon ending at the same place, so it is worked out
        // only when the best it could score does
        let ak0 = ld!(c.acc, i);
        let shut1 = and(inner, pick(next_anchor, ld!(c.close1[1], i), ld!(c.close1[0], i)));
        let shut2 = and(inner, pick(next_anchor, ld!(c.close2[1], i), ld!(c.close2[0], i)));
        let whole1 = pick(and(codon(i + 3, next_anchor), gt(bin, hv)), add(bin, em_next), nv);
        let whole2 = pick(and(codon(i + 2, next_anchor), gt(s.bin[n1], hv)), add(s.bin[n1], s.em[n1]), nv);
        let (top1, top2) = (ld!(s.max1.as_ptr(), 0), ld!(s.max2.as_ptr(), 0));
        let f1 = bits(and(and(shut1, gt(top1, hv)), gt(add(add(top1, ak0), top), whole1)));
        let f2 = bits(and(and(shut2, gt(top2, hv)), gt(add(add(top2, ak0), top), whole2)));
        let (mut h1, mut h2, mut h1d, mut h2d) = (nv, nv, one(-1), one(-1));
        if f1 | f2 != 0 {
            let (mut v1, mut v2, mut x1, mut x2, mut w1, mut w2) = ([NEG; 4], [NEG; 4], [-1i64; 4], [-1i64; 4], [0f64; 4], [0f64; 4]);
            _mm256_storeu_pd(w1.as_mut_ptr(), whole1);
            _mm256_storeu_pd(w2.as_mut_ptr(), whole2);
            for j in 0..4 {
                let r = row(j);
                let k = (k3 + j).wrapping_sub(3);
                if f1 >> j & 1 == 1 {
                    let (a, x) = (t.acc[k], t.tb[k + 1] as usize * 4 + t.tb[k + 2] as usize);
                    if s.max1[j] + a + emx[r][x] > w1[j] { let (v, dn) = fold_avx(&s.open[j].o1, &s.open[j].d1, a, &em12[r][x * 4..64]); v1[j] = v; x1[j] = dn as i64; }
                }
                if f2 >> j & 1 == 1 {
                    let (a, y) = (t.acc[k], t.tb[k + 1] as usize);
                    if s.max2[j] + a + emx[r][16 + y] > w2[j] { let (v, dn) = fold_avx(&s.open[j].o2, &s.open[j].d2, a, &em12[r][64 + y * 16..]); v2[j] = v; x2[j] = dn as i64; }
                }
            }
            h1 = _mm256_loadu_pd(v1.as_ptr()); h2 = _mm256_loadu_pd(v2.as_ptr());
            h1d = _mm256_loadu_si256(x1.as_ptr() as *const __m256i); h2d = _mm256_loadu_si256(x2.as_ptr() as *const __m256i);
        }
        let v = add(il1k, ak0);
        let m = and(and(shut1, gt(il1k, hv)), gt(v, h1));
        h1 = pick(m, v, h1); h1d = picki(m, one(-2), h1d);
        let v = add(il2k, ak0);
        let m = and(and(shut2, gt(il2k, hv)), gt(v, h2));
        h2 = pick(m, v, h2); h2d = picki(m, one(-2), h2d);

        // keep: the block's past, the edge behind it, pointers
        macro_rules! keep { ($($f:ident = $v:expr),*) => { $( s.$f[n] = $v; *to.$f.add(i) = _mm256_cvtsd_f64($v); )* } }
        keep!(bin = bin, ml = ml, x = xk, il = ilk, il1 = il1k, il2 = il2k, h1 = h1, h2 = h2);
        s.h1d[n] = h1d; *to.h1d.add(i) = _mm256_extract_epi64::<0>(h1d);
        s.h2d[n] = h2d; *to.h2d.add(i) = _mm256_extract_epi64::<0>(h2d);
        s.y[n] = yk; s.bp[n] = bpv; s.ir[n] = irk;
        s.e0[q] = e0; s.e1[q] = e1; s.e2[q] = e2;
        let w = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(w, pack));
        let mut wa = [0u32; 4];
        _mm_storeu_si128(wa.as_mut_ptr() as *mut __m128i, w);
        for j in first..4 {
            if k3 + j >= 3 && k3 + j - 3 <= d { *to.ptr.add(row(j) * d1 + k3 + j - 3) = wa[j]; }
        }
        if let Some(j) = last_lane {
            if k3 + j >= 3 && k3 + j - 3 <= d { let mut a = [0f64; 4]; _mm256_storeu_pd(a.as_mut_ptr(), bin); *to.last.add(k3 + j - 3) = a[j]; }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Random models and loci: every pointer, every split-codon donor read back and every end score as kernel_body has them.
    #[test]
    fn same_as_one_row_at_a_time() {
        if !super::super::super::avx::available() { return; }
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut rnd = move |n: u64| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; (x >> 11) % n };
        let (mut split, mut shared) = (0usize, 0usize);
        for round in 0..400 {
            let (lp, d) = (1 + rnd(40) as usize, 40 + rnd(if round % 20 == 0 { 6000 } else { 900 }) as usize);
            let coarse = round % 3 == 0; // round scores: many ties
            let mut sc = |lo: i64, hi: i64| { let v = lo as f64 + rnd(((hi - lo) * 64) as u64) as f64 / 64.0; if coarse { (v / 4.0).round() * 4.0 } else { v } };
            let stop = if round % 2 == 0 { -1000.0 } else { -14.0 };
            let em: Vec<[f64; 22]> = (0..lp).map(|_| { let mut e = [0f64; 22]; for v in e.iter_mut() { *v = sc(-12, 12); } e[RES_X] = 0.0; e[RES_STOP] = stop; e }).collect();
            let t7: [Vec<f64>; 7] = std::array::from_fn(|j| (0..=lp).map(|_| if j == 0 || j == 3 || j == 5 { sc(-3, 0) } else { sc(-14, 0) }).collect());
            let tb: Vec<u8> = (0..=d).map(|_| { let v = sc(0, 100); if v < 0.5 && round % 5 == 0 { 4 } else { (v as u8) % 4 } }).collect();
            let c64 = cod64(STANDARD);
            let codaa: Vec<i32> = (0..=d).map(|k| if k < 3 { -1 } else if tb[k - 3..k].iter().all(|&b| b < 4) { c64[tb[k - 3] as usize * 16 + tb[k - 2] as usize * 4 + tb[k - 1] as usize] as i32 } else { RES_X as i32 }).collect();
            let (axe, bxs) = (d as i64 / 5, d as i64 * 4 / 5);
            let (ace, bcs) = (axe / 2, bxs + (d as i64 - bxs) / 2);
            let (mut don, mut acc, mut zstart, mut core_at) = (vec![NEG; d], vec![NEG; d], vec![-1i64; d], -1i64);
            for k in 0..d {
                let core = (k as i64) < ace || k as i64 >= bcs || (round % 4 == 0 && k == d / 2);
                if core { core_at = k as i64; } else { don[k] = sc(-60, 5); acc[k] = sc(-50, 12); zstart[k] = core_at + 1; }
            }
            let wall = if round % 3 == 1 { (d / 2, d / 2 + 20) } else { (0, 0) };
            for k in wall.0..wall.1 { don[k.min(d - 1)] = NEG; acc[k.min(d - 1)] = NEG; }
            let tab = Tables { lp, d, em, t: t7, codaa, tb, don, acc, zstart, cod64: c64, code: STANDARD };
            let gap: Vec<bool> = (0..=d as i64).map(|k| k >= axe && k < bxs).collect();
            let in_gap: Vec<bool> = (0..=d as i64).map(|k| k >= 3 && k - 3 >= axe && k - 3 < bxs).collect();
            let ok: Vec<bool> = (0..=d).map(|k| gap[k] || k % 3 == 0).collect();
            let wl: Vec<bool> = (0..=d).map(|k| k >= wall.0 && k < wall.1).collect();
            let bar: Vec<bool> = (0..=d as i64).map(|k| round % 4 == 1 && k >= axe + 9 && k < bxs - 9).collect();
            let (ra, rb) = (lp as i64 / 3 - 2, lp as i64 * 2 / 3 + 2);
            let (mut a, mut b) = (SpliceWork::default(), SpliceWork::default());
            a.prepare((lp + 1) * (d + 1), d);
            b.prepare((lp + 1) * (d + 1), d);
            kernel_body::<false>(&tab, &ok, &in_gap, &wl, &bar, &gap, ra, rb, -41.0, -20.0, stop > -100.0, &mut a);
            unsafe { kernel(&tab, &ok, &in_gap, &wl, &bar, &gap, ra, rb, -41.0, -20.0, stop > -100.0, &mut b) };
            for q in 0..(lp + 1) * (d + 1) {
                assert_eq!(a.ptr[q], b.ptr[q], "round {round} lp {lp} d {d} row {} column {}", q / (d + 1), q % (d + 1));
                if field(a.ptr[q], B_M, 2) > 1 { split += 1; assert_eq!(a.md[q], b.md[q], "round {round} donor at {q}"); }
            }
            assert!(a.last.iter().zip(&b.last).all(|(x, y)| x.to_bits() == y.to_bits()), "round {round} end scores");
            // and with idle workers taking tiles, in buffers that held something else
            if d < 1500 { continue; }
            shared += 1;
            let crew = Arc::new(Crew::new(4));
            let mut e = SpliceWork { crew: Some(crew.clone()), ..Default::default() };
            e.cols.grow((COLUMNS + EDGES) * (d + 1 + 2 * PAD), true);
            e.cols.iter_mut().for_each(|v| *v = f64::MAX);
            e.prepare((lp + 1) * (d + 1), d);
            std::thread::scope(|sc| {
                for _ in 0..3 { sc.spawn(|| crew.work(&mut Aligner::default(), |_| ())); }
                crew.work(&mut Aligner::default(), |_| unsafe { kernel(&tab, &ok, &in_gap, &wl, &bar, &gap, ra, rb, -41.0, -20.0, stop > -100.0, &mut e) });
            });
            for q in 0..(lp + 1) * (d + 1) {
                assert_eq!(a.ptr[q], e.ptr[q], "shared, round {round} lp {lp} d {d} row {} column {}", q / (d + 1), q % (d + 1));
                if field(a.ptr[q], B_M, 2) > 1 { assert_eq!(a.md[q], e.md[q], "shared, round {round} donor at {q}"); }
            }
            assert!(a.last.iter().zip(&e.last).all(|(x, y)| x.to_bits() == y.to_bits()), "shared, round {round} end scores");
        }
        assert!(split > 10_000, "split codons read: {split}");
        assert!(shared >= 10, "shared fills: {shared}");
    }
}