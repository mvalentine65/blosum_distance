//! Driver: chains in, the fill / refine / pseudo stages, the same output files
//! as the C bathfill (<prefix>.windows.tsv, .segments.tsv, .fills.tsv,
//! .exons.tsv, .chains.tsv, .junctions.tsv, .refined.tsv, .disablements.tsv,
//! .pseudo.tsv, .gff3) plus .acceptor.tsv, .cut.tsv and .rebase.tsv, genomic 1-based coordinates.

use super::chain::{add_exon, module_block, Window, sibling_mask, sort_exons, SRC_ALT, SRC_CUT, SRC_INPUT, SRC_LEAD, SRC_ORF, SRC_SIBFILL, SRC_TAIL, SRC_TRAIL, chain_junctions, chain_windows, load_genome, read_chains, write_chains, Chain, ChainExon, ChainOpts, GAP, KIND_NAME, SRC_NAME, SRC_SPLICE};
use super::crew::Crew;
use super::hmm::{read_hmms, Hmm};
use super::junction::{junction, junction_multi, Junction, JxStatus};
use super::sites::{acceptor_default, base, code, learn_acceptor, revcomp, site_scores, splice_scores, translate, AccTable, Code, SS3_LAST};
use super::module::{alt_row, alternatives, AltRow, copies, seq_copy, TAIL_DEBUG};
use super::orf::{exon_is_repeat, orf_window, translate_frame, Aligner, OrfCache, OrfOpts};
use super::lead::add_lead_exons;
use super::pseudo::Pseudo;
use super::refine::{junction_sites, start_upstream, JxSites, Refine};
use super::gate::{keep_against_reversal, keep_at_frameshift, keep_run_piece, lead_start_reach, past_stop, pays_intron, real_stop};
use super::gff::write_gff;
use super::score::{score_chain, score_chains, ExonScore};
use super::splice::{intron_charge, Params, DIS_FS, DIS_STOP, MIN_INTRON};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// a lone job of at least this cost (nt, or nt x nodes) is worth starting the other workers for
const LONG_JOB: i64 = 20_000;

/// Map f over 0..n on `threads` workers (each with its own aligner), costliest first; results in index order.
/// A worker with no job left helps with the long ones still running (see crew).
pub(super) fn par_map<T: Send, C: Fn(usize) -> i64, F: Fn(usize, &mut Aligner) -> T + Sync>(n: usize, threads: usize, cost: C, f: F) -> Vec<T> {
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(cost(i)));
    let next = AtomicUsize::new(0);
    let mut parts: Vec<Vec<(usize, T)>> = Vec::new();
    // one worker per thread even for fewer jobs, as they may be long ones
    let workers = if n < 2 && order.first().is_none_or(|&i| cost(i) < LONG_JOB) { n.max(1) } else { threads.max(1) };
    let crew = Arc::new(Crew::new(workers));
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..workers)
            .map(|_| sc.spawn(|| {
                let mut al = Aligner::default();
                al.sw.crew = (workers > 1).then(|| crew.clone());
                let mut got = Vec::new();
                crew.work(&mut al, |al| loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n { break; }
                    let i = order[i];
                    got.push((i, f(i, al)));
                });
                got
            }))
            .collect();
        for h in hs { parts.push(h.join().expect("exonfill worker panicked")); }
    });
    let mut all: Vec<(usize, T)> = parts.into_iter().flatten().collect();
    all.sort_by_key(|x| x.0);
    all.into_iter().map(|x| x.1).collect()
}

pub struct Opts {
    pub orf: OrfOpts,
    pub chain: ChainOpts,
    pub prm: Params,
    /// fill: bits a gap exon needs relative to log2 of its search space (gap x missing nodes x 3)
    pub fill_margin: f64,
    pub min_seg: i64,
    /// fill: a gap exon under min_seg still goes in at this length when it restores the frame (length not a
    /// multiple of 3, a path with no frameshift or stop); 0 turns it off
    pub short_frame_seg: i64,
    pub keep: usize,
    pub min_strict: i64,
    pub splice: bool,
    /// internal recovered exons with rev below this are dropped after refine (-inf: off)
    pub min_rev: f64,
    /// an ORF piece under this many bits is dropped when it meets a neighbour only across a strict frameshift (0: off)
    pub orf_fs_bits: f32,
    /// extend gene ends to the start codon and through the stop codon
    pub ends: bool,
    /// score stage: also BATH-style bits and rev for every exon (else frames and nodes only)
    pub score_full: bool,
    /// sites and disablements from the stop-free junction path when it scores within stop_margin and adds no
    /// frameshift; sites only from paths through both anchors (off: the C version)
    pub stop_sites: bool,
    /// half-bits the stop-free path may lose and still be used
    pub stop_margin: f64,
    /// merge two exons when their junction path is one exon with no disablement
    pub join: bool,
    /// further fill rounds for chains that just gained exons: their gaps, or past the end that grew (0: the C version)
    pub flank_rounds: usize,
    /// isoform chains for mutually exclusive alternatives of internal exons (off: the C version)
    pub module: bool,
    /// alternatives: least length ratio and node overlap of the larger span, tested on the
    /// aligned hit, or (alt_refined) on the refined exons after the hit passes a loose gate
    pub alt_size: f64,
    pub alt_nodes_large: f64,
    pub alt_refined: bool,
    /// refine scores the sites of junctions at an alternative exon (chain::has_alternative) as sites::lod gives
    /// them, with the intron and frameshift costs of that scale (splice::Params::exonerate_units)
    pub alt_site_units: bool,
    /// alternatives: a hit needs this share of the replaced exon's bits (0: off)
    pub alt_score_ratio: f64,
    /// alternatives: the score ratio is only applied when the replaced exon scores at least this many bits
    pub alt_min_exon_bits: f64,
    /// fill a row's gap with its own copy of an exon a sibling row has there (sibling_fill)
    pub sibfill: bool,
    /// refine: stop codon score on the junction path (BLOSUM62 '*' against a residue)
    pub refine_stop: f64,
    /// refine: frameshift score on the junction path (NaN: fspen)
    pub refine_fs: f64,
    /// split a recovered exon at a frameshift its junction path holds inside it
    pub split_fs: bool,
    /// give a row whose first exon opens on an acceptor the exon 1 found upstream (lead::add_lead_exons)
    pub lead: bool,
    /// score each ORF once for windows sharing a node slice, and align a gap junction several windows share once
    pub cache: bool,
    /// refine: align the intron interior beyond this many nt of each exon as intron only, when no model node lies
    /// between the exons (refine_band_cut); 0 aligns every junction whole
    pub refine_band: i64,
    /// a banded junction whose path moves either exon's end more than this many nt from its input coordinate, or
    /// gives no sites, is aligned whole again (an exon inside the walled intron may have taken it); -1 never
    pub refine_band_tol: i64,
    /// a row that gains an exon from a lead or trail window also has the gap next to that exon searched
    /// next round (the new gap between its old end and the new exon; its other gaps are not searched again); off: only that end
    pub end_gap: bool,
    /// rebase_tails also searches each N-terminal row's own ending with exonfill's window search (ORF pieces
    /// past the module, then the gap fill behind them), between the module and the next exon of the model; a clean ending that reaches
    /// the model's end on a stop codon is the row's own tail (the copy search stays as the fallback)
    pub tail_search: bool,
    /// a tail_search find must cover at least this fraction of the model nodes of
    /// the tail it replaces (0: no check); tail_own_only = a find is used by its own row only, not handed to the rows upstream
    pub tail_cover: f64,
    pub tail_own_only: bool,
    /// a banded junction whose path runs through an exon in the band (an exon the chain does not hold) is also
    /// aligned whole again (use with a refine_band_tol above 3, so that end moves within the tolerance no longer trigger it)
    pub refine_band_inner: bool,
    /// refine: a junction with model nodes missing, whose intron of at least refine_ends_min nt holds other modules, is
    /// aligned at the intron's ends (refine_band nt each) first, and kept so when no more than this many nodes stay
    /// unmatched (refine_ends_cut); -1: always whole
    pub refine_ends: i64,
    pub refine_ends_min: i64,
    /// ... and fewer than this many were missing between the exons
    pub refine_ends_miss: i64,
    /// refine's whole-intron junctions (model nodes missing between the exons) in introns of at least this
    /// many nt: the intron's stop-to-stop reading frames are scored against the missing nodes first, and each stretch with no
    /// piece scoring refine_seed_bits (refine_band nt kept at each end, refine_seed_pad nt around each piece) is aligned as intron only;
    /// no sites that way: aligned whole. 0: off
    pub refine_seed: i64,
    pub refine_seed_bits: f64,
    pub refine_seed_pad: i64,
    /// the same for the gap fill's junctions in gaps of at least this many nt (refine_seed_pad nt kept at each end). 0: off
    pub fill_seed: i64,
    pub fill_seed_bits: f64,
    /// frame rescue after the window search: a junction whose refined path runs through exons the row lacks, in a
    /// row that reads with stops, gets the exon set (refine's path exons; exons other rows of the model have in that intron; in introns
    /// <= RESCUE_SEARCH_NT every single AG..GT exon) that makes the row read with no stop and whose protein across the junction beats its
    /// added part reversed by rescue_hmm_margin (Forward bits of the model's own profile over the junction's nodes); every exon >=
    /// rescue_min_nt. Only rows whose model has no other intact row in the genome are rescued this way; rows with an intact sibling
    /// get only the second chance (rescue_fill). A broken row left unrescued is left as it is (merge notes its frame break).
    pub frame_rescue: bool,
    pub rescue_min_nt: i64,
    /// rescue_hmm = rows whose model has no other intact row in the genome (single-copy genes) are judged with the model's own profile;
    /// rescue_path_min_nt = refine's own path exons may be this short (the AG..GT scan keeps rescue_min_nt)
    pub rescue_hmm: bool,
    pub rescue_hmm_margin: f64,
    pub rescue_path_min_nt: i64,
    /// second chance: in a row that reads with stops, the gap fill's own exons for that row that were not kept (path
    /// below the fill bar, or removed by the reversal gate) are tried first, each alone and all of an intron's together, scored against
    /// the profile (rescue_hmm_margin); rows clean at the first rescue pass are judged again after the gates
    pub rescue_fill: bool,
    /// A second-chance exon is offered only when the intron it goes into is at most the ceiling for its length (pooled RefSeq
    /// arthropod calibration, lambda 7): < 70 nt 250; 70-89 600; 90-99 1,000; 100-119 1,500; 120-149 5,000; 150-199 15,000; >= 200 20,000
    pub threads: usize,
}

/// Defaults: frame rescue (profile, second chance), own-tail search, end gap, refine band tolerance 60 with the inner band, and
/// seeded refine (5 kb) and fill (20 kb) are on; each can be turned off by its option.
impl Default for Opts {
    fn default() -> Self {
        Opts {
            orf: OrfOpts { margin: 5, min_aa: 10, thr: 1.0, near: 100, revthr: 3.0, minm: 12, all: false, decoy: false, overlap: 0, anchored: false, rank: false, runs: true },
            chain: ChainOpts { min_gap: 10, max_gap: 1000, max_end: 250, flank: 15000, share: true, siblings: true, own: true },
            prm: Params::default(),
            fill_margin: -6.3, min_seg: 30, short_frame_seg: 24, keep: 30, min_strict: 2, splice: true, min_rev: 0.0, orf_fs_bits: 7.0, ends: true, score_full: false, stop_sites: true, stop_margin: f64::INFINITY, join: true, flank_rounds: 3, module: true, alt_size: 0.75, alt_nodes_large: 0.75, alt_refined: true, alt_site_units: true, alt_score_ratio: 0.15, alt_min_exon_bits: 10.0, sibfill: true, refine_stop: -4.0, refine_fs: f64::NAN, split_fs: true, lead: true, cache: true, refine_band: 1000, refine_band_tol: 60, end_gap: true, tail_search: true, tail_cover: 0.8, tail_own_only: true, refine_band_inner: true, refine_ends: 6, refine_ends_min: 5000, refine_ends_miss: 30, refine_seed: 5000, refine_seed_bits: 3.0, refine_seed_pad: 300, fill_seed: 20000, fill_seed_bits: 3.0, frame_rescue: true, rescue_min_nt: 30, rescue_hmm: true, rescue_hmm_margin: 4.0, rescue_path_min_nt: 12, rescue_fill: true,
            threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
        }
    }
}

impl Opts {
    fn set(&mut self, k: &str, v: f64) -> Result<(), String> {
        match k {
            "margin" => self.orf.margin = v as i64,
            "min_aa" => self.orf.min_aa = v as usize,
            "bits" => self.orf.thr = v as f32,
            "near" => self.orf.near = v as i64,
            "rev" => self.orf.revthr = v as f32,
            "orf_fs_bits" => self.orf_fs_bits = v as f32,
            "min_match" => self.orf.minm = v as i32,
            "all" => self.orf.all = v != 0.0,
            "decoy" => self.orf.decoy = v != 0.0,
            "overlap" => self.orf.overlap = v as i64,
            "anchored" => self.orf.anchored = v != 0.0,
            "rank" => self.orf.rank = v != 0.0,
            "runs" => self.orf.runs = v != 0.0,
            "min_gap" => self.chain.min_gap = v as i64,
            "max_gap" => self.chain.max_gap = v as i64,
            "max_end" => self.chain.max_end = v as i64,
            "flank" => self.chain.flank = v as i64,
            "share_flanks" => self.chain.share = v != 0.0,
            "sibling_mask" => self.chain.siblings = v != 0.0,
            "own_module" => self.chain.own = v != 0.0,
            "flank_rounds" => self.flank_rounds = v as usize,
            "module" => self.module = v != 0.0,
            "alt_size" => self.alt_size = v,
            "alt_nodes_large" => self.alt_nodes_large = v,
            "alt_refined" => self.alt_refined = v != 0.0,
            "alt_site_units" => self.alt_site_units = v != 0.0,
            "alt_score_ratio" => self.alt_score_ratio = v,
            "alt_min_exon_bits" => self.alt_min_exon_bits = v,
            "sibfill" => self.sibfill = v != 0.0,
            "fill_margin" => self.fill_margin = v,
            "min_seg" => self.min_seg = v as i64,
            "short_frame_seg" => self.short_frame_seg = v as i64,
            "ext" => self.prm.ext = v as i64,
            "w_in" => self.prm.w_in = v as i64,
            "slack" => self.prm.slack = v as i64,
            "stop" => self.prm.stop = v,
            "fspen" => self.prm.fs = v,
            "xsc" => self.prm.xsc = v,
            "keep" => self.keep = v as usize,
            "max_cells" => self.prm.max_cells = v as i64,
            "null_cut" => self.prm.null_cut = v as i64,
            "min_strict" => self.min_strict = v as i64,
            "nosplice" => self.splice = v == 0.0,
            "min_rev" => self.min_rev = v,
            "ends" => self.ends = v != 0.0,
            "score_full" => self.score_full = v != 0.0,
            "stop_sites" => self.stop_sites = v != 0.0,
            "stop_margin" => self.stop_margin = v,
            "join" => self.join = v != 0.0,
            "refine_stop" => self.refine_stop = v,
            "refine_fs" => self.refine_fs = v,
            "split_fs" => self.split_fs = v != 0.0,
            "lead" => self.lead = v != 0.0,
            "skip_open" => self.prm.skip_open = v,
            "gc_donor" => self.prm.gc_donor = v,
            "cpu" => self.threads = (v as usize).max(1),
            "cache" => self.cache = v != 0.0,
            "refine_band" => self.refine_band = v as i64,
            "refine_band_tol" => self.refine_band_tol = v as i64,
            "end_gap" => self.end_gap = v != 0.0,
            "tail_search" => self.tail_search = v != 0.0,
            "tail_cover" => self.tail_cover = v,
            "tail_own_only" => self.tail_own_only = v != 0.0,
            "refine_band_inner" => self.refine_band_inner = v != 0.0,
            "refine_ends" => self.refine_ends = v as i64,
            "refine_ends_min" => self.refine_ends_min = v as i64,
            "refine_ends_miss" => self.refine_ends_miss = v as i64,
            "refine_seed" => self.refine_seed = v as i64,
            "refine_seed_bits" => self.refine_seed_bits = v,
            "refine_seed_pad" => self.refine_seed_pad = v as i64,
            "fill_seed" => self.fill_seed = v as i64,
            "fill_seed_bits" => self.fill_seed_bits = v,
            "frame_rescue" => self.frame_rescue = v != 0.0,
            "rescue_min_nt" => self.rescue_min_nt = v as i64,
            "rescue_hmm" => self.rescue_hmm = v != 0.0,
            "rescue_hmm_margin" => self.rescue_hmm_margin = v,
            "rescue_path_min_nt" => self.rescue_path_min_nt = v as i64,
            "rescue_fill" => self.rescue_fill = v != 0.0,
            "table" => self.prm.code = code(v as u8).ok_or_else(|| format!("unknown NCBI table {v}"))?,
            _ => return Err(format!("unknown option '{k}'")),
        }
        Ok(())
    }
}

struct Out {
    files: HashMap<&'static str, String>,
}

impl Out {
    fn buf(&mut self, name: &'static str) -> &mut String { self.files.entry(name).or_default() }
    fn write(&self, prefix: &str) -> Result<(), String> {
        for (name, s) in &self.files {
            let path = if *name == "gff3" { format!("{prefix}.gff3") } else { format!("{prefix}.{name}.tsv") };
            std::fs::write(&path, s).map_err(|e| format!("{path}: {e}"))?;
        }
        Ok(())
    }
}

/// One window's output, assembled in window order afterwards.
#[derive(Default)]
struct WinOut {
    /// PROFILE 2026-12-01: seconds in the spliced fill and in the ORF search, and the window's kind and length
    t_fill: f64, t_orf: f64, kind: u8, wlen: i64,
    windows: String,
    segments: String,
    fills: String,
    exons: String,
    pend: Vec<(usize, ChainExon, u8)>, // chain, exon, window kind
}

/// seq (starting at genomic position start) with the mask range read as N
fn masked(seq: &[u8], start: i64, mask: Option<(i64, i64)>) -> Vec<u8> {
    let mut s = seq.to_vec();
    if let Some((a, b)) = mask {
        let (i, j) = ((a - start).max(0) as usize, ((b - start + 1).max(0) as usize).min(s.len()));
        if i < j { s[i..j].fill(b'N'); }
    }
    s
}

/// N-terminal (flank_only) rows get no gap windows: copy in a sibling's recovered exons from gaps sharing a flank. A
/// nested row searched its own gaps, so it lends its exons as a base row does.
fn copy_to_flank_rows(cs: &mut [Chain]) {
    let same = |x: &ChainExon, y: &ChainExon| x.start == y.start && x.end == y.end;
    let mut add: Vec<(usize, ChainExon)> = Vec::new();
    for (i, c) in cs.iter().enumerate() {
        if !c.flank_only { continue; }
        for s in cs.iter() {
            if (s.flank_only && !s.nested) || s.passive || s.model != c.model || s.scaffold != c.scaffold || s.strand != c.strand { continue; }
            for w in 1..c.ex.len() {
                let (a, b) = (&c.ex[w - 1], &c.ex[w]);
                if !s.ex.iter().any(|x| same(x, a) || same(x, b)) { continue; }
                let (lo, hi) = (a.end.min(b.end), a.start.max(b.start));
                for x in &s.ex {
                    if (x.src == SRC_SPLICE || x.src == SRC_ORF) && a.k2 < x.k2 && x.k1 < b.k1
                        && x.start - lo - 1 >= MIN_INTRON as i64 && hi - x.end - 1 >= MIN_INTRON as i64 {
                        add.push((i, *x));
                    }
                }
            }
        }
    }
    for (i, x) in add { add_exon(&mut cs[i], &x); }
}

/// fewest junctions the acceptor matrix is learned from, and the nt either side read for false sites
const LEARN_MIN: usize = 50;
const LEARN_FLANK: i64 = 60;
/// missing nodes (negative: shared) between the two exons of such a junction
const LEARN_GAP: (i64, i64) = (-5, 0);

/// The acceptor matrix of this genome: learned from every junction between search-stage exons whose
/// nodes meet, refined under the pooled matrix in a cache of its own (the run then refines them again
/// under the learned matrix); the pooled matrix when fewer than LEARN_MIN are found. Also the log rows.
/// All junctions, not a sample: a sample picked by position in the chain list moved with any change
/// to any row of the genome, and 300 junctions gave a noisy matrix.
fn learn_sites(cs: &[Chain], models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts)
               -> (AccTable, String) {
    let mut seen = HashSet::new();
    let mut tight: Vec<(usize, usize, usize)> = Vec::new();
    for (ci, ia, ib) in chain_junctions(cs) {
        let c = &cs[ci];
        let (a, b) = (&c.ex[ia], &c.ex[ib]);
        let gap = b.k1 - a.k2 - 1;
        if c.passive || a.src != SRC_INPUT || b.src != SRC_INPUT || gap < LEARN_GAP.0 || gap > LEARN_GAP.1 { continue; }
        if !genome.contains_key(&c.scaffold) || !mid.contains_key(&c.model) { continue; }
        if seen.insert(jx_key(c, a, b)) { tight.push((ci, ia, ib)); }
    }
    let pick = tight;
    let mut cache: HashMap<String, JxOut> = HashMap::new();
    refine_all(models, mid, o, cs, genome, true, false, &mut cache, None, Some(&pick));
    let (fl, last) = (LEARN_FLANK, SS3_LAST);
    let mut wins: Vec<Vec<u8>> = Vec::new();
    for &(ci, ia, ib) in &pick {
        let c = &cs[ci];
        let Some(r) = cache.get(&jx_key(c, &c.ex[ia], &c.ex[ib])) else { continue };
        let s = &r.sites;
        if !s.ok || !s.acc_site.eq_ignore_ascii_case(b"AG") || !s.don_site.eq_ignore_ascii_case(b"GT") { continue; }
        let sc = &genome[&c.scaffold];
        // the acceptor's G, and the window around it on the gene strand
        let (lo, hi) = if c.strand == b'-' { (s.acc_g - fl, s.acc_g + 1 + last + fl) } else { (s.acc_g - 1 - last - fl, s.acc_g + fl) };
        if lo < 1 || hi > sc.len() as i64 { continue; }
        let fwd = &sc[(lo - 1) as usize..hi as usize];
        let nt = if c.strand == b'-' { revcomp(fwd) } else { fwd.to_vec() };
        let w: Vec<u8> = nt.iter().map(|&x| base(x)).collect();
        if w[(fl + last - 1) as usize] == 0 && w[(fl + last) as usize] == 2 { wins.push(w); }
    }
    let (t, mut log) = match (wins.len() >= LEARN_MIN).then(|| learn_acceptor(&wins, fl as usize)).flatten() {
        Some(t) => (t, format!("# acceptor log-odds learned from {} junctions; position A C G T\n", wins.len())),
        None => (acceptor_default(), format!("# pooled acceptor log-odds kept: {} junctions, {} needed; position A C G T\n", wins.len(), LEARN_MIN)),
    };
    for (i, r) in t.iter().enumerate() {
        let _ = writeln!(log, "{}\t{:.2}\t{:.2}\t{:.2}\t{:.2}", i as i64 - last, r[0], r[1], r[2], r[3]);
    }
    (t, log)
}

/// splice score (donor + acceptor) an intron read through by an exon must reach
const CUT_SCORE: f64 = 12.0;
/// share of that intron's residues sitting on no model node
const CUT_FREE: f64 = 0.8;
/// nt of an intron an exon may have read through
const CUT_NT: (usize, usize) = (30, 250);
/// shortest exon tested, shortest piece a cut may leave
const CUT_EXON: i64 = 90;
const CUT_PIECE: usize = 30;
/// residues an exon must hold beyond the nodes it spans to be tested
const CUT_SURPLUS: i64 = 5;

/// The best in-frame GT/GC..AG pair inside exon e, when it scores CUT_SCORE and leaves two
/// pieces: (score, donor G, acceptor G) as offsets on the gene strand.
fn cut_sites(sc: &[u8], strand: u8, e: &ChainExon, acc: &AccTable) -> Option<(f64, usize, usize)> {
    let n = (e.end - e.start + 1) as usize;
    if e.start < 1 || e.end as usize > sc.len() { return None; }
    let fwd = &sc[(e.start - 1) as usize..e.end as usize];
    let nt = if strand == b'-' { revcomp(fwd) } else { fwd.to_vec() };
    let t: Vec<u8> = nt.iter().map(|&b| base(b)).collect();
    let (mut ss5, mut ss3) = (vec![0f64; n], vec![0f64; n]);
    splice_scores(&t, acc, &mut ss5, &mut ss3);
    let mut best: Option<(f64, usize, usize)> = None;
    for i in 3..n.saturating_sub(6) {
        if t[i] != 2 || (t[i + 1] != 3 && t[i + 1] != 1) || ss5[i] < 2.0 { continue; }
        // the acceptor's G at j: the stretch i..=j is a multiple of 3
        let mut j = i + CUT_NT.0 - 1;
        while j + 1 < n && j < i + CUT_NT.1 {
            if j >= 14 && t[j - 1] == 0 && t[j] == 2 && best.is_none_or(|b| ss5[i] + ss3[j] > b.0) { best = Some((ss5[i] + ss3[j], i, j)); }
            j += 3;
        }
    }
    best.filter(|&(s, i, j)| s >= CUT_SCORE && i >= CUT_PIECE && n - 1 - j >= CUT_PIECE)
}

/// Where exon e reads through an intron, at cut_sites' pair (s, i, j): (genomic stretch,
/// score, free share, nodes of the coding-first piece, nodes of the second), when the
/// residues between the sites sit off the model.
fn find_cut(strand: u8, e: &ChainExon, x: &ExonScore, (s, i, j): (f64, usize, usize)) -> Option<(i64, i64, f64, f64, (i64, i64), (i64, i64))> {
    if x.frame < 0 || x.nodes.is_empty() { return None; }
    let fr = x.frame as usize;
    let (r0, r1) = ((i - fr) / 3, ((j - fr) / 3 + 1).min(x.nodes.len()));
    if r1 <= r0 { return None; }
    let free = x.nodes[r0..r1].iter().filter(|&&k| k == 0).count() as f64 / (r1 - r0) as f64;
    if free < CUT_FREE { return None; }
    let span = |v: &[u32]| -> Option<(i64, i64)> {
        let (lo, hi) = (v.iter().filter(|&&k| k > 0).min()?, v.iter().filter(|&&k| k > 0).max()?);
        Some((*lo as i64, *hi as i64))
    };
    let (ka, kb) = (span(&x.nodes[..r0])?, span(&x.nodes[r1..])?);
    if kb.0 <= ka.0 || kb.1 <= ka.1 { return None; }
    let (lo, hi) = if strand == b'-' { (e.end - j as i64, e.end - i as i64) } else { (e.start + i as i64, e.start + j as i64) };
    Some((lo, hi, s, free, ka, kb))
}

/// Whether the genomic low piece of exon s..e cut at lo..hi is the one that stays: the longer,
/// or on a tie the coding-first one (the low piece on '+', the high one on '-').
fn keep_low(st: u8, s: i64, e: i64, lo: i64, hi: i64) -> bool {
    let (a, b) = (lo - s, e - hi);
    a > b || (a == b && st != b'-')
}

/// A search-stage exon that reads through a short in-frame intron (find_cut) is cut in two
/// in every chain that holds it: the longer piece stays, the other is a cut exon. Returns the log rows.
fn cut_read_through(cs: &mut [Chain], models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts) -> String {
    type Cut = (i64, i64, f64, f64, (i64, i64), (i64, i64));
    let key = |c: &Chain, e: &ChainExon| (c.model.clone(), c.scaffold.clone(), c.strand, e.start, e.end);
    // each exon with residues to spare is tested once, aligned on its own
    let mut seen = HashSet::new();
    let mut todo: Vec<(usize, usize)> = Vec::new();
    for (i, c) in cs.iter().enumerate() {
        if c.passive || !mid.contains_key(&c.model) || !genome.contains_key(&c.scaffold) { continue; }
        for (j, e) in c.ex.iter().enumerate() {
            let n = e.end - e.start + 1;
            if e.src == SRC_INPUT && n >= CUT_EXON && n / 3 - (e.k2 - e.k1 + 1) >= CUT_SURPLUS && seen.insert(key(c, e)) { todo.push((i, j)); }
        }
    }
    let found: Vec<Option<Cut>> = par_map(todo.len(), o.threads, |t| cs[todo[t].0].ex[todo[t].1].end - cs[todo[t].0].ex[todo[t].1].start, |t, al| {
        let (c, e) = (&cs[todo[t].0], &cs[todo[t].0].ex[todo[t].1]);
        let (hid, sc) = (mid[&c.model], &genome[&c.scaffold]);
        let site = cut_sites(sc, c.strand, e, &o.prm.acc)?;
        let one = Chain { ex: vec![*e], ..c.clone() };
        let es = score_chain(al, hid, &models[hid], o.prm.code, &one, &[(e.start, e.end)], sc, true, false, |_| false);
        find_cut(c.strand, e, &es[0], site)
    });
    let cuts: HashMap<(String, String, u8, i64, i64), Cut> = todo.iter().zip(found)
        .filter_map(|(&(i, j), k)| Some((key(&cs[i], &cs[i].ex[j]), k?))).collect();
    let mut rows: HashMap<(String, String, u8, i64, i64), usize> = HashMap::new();
    for c in cs.iter_mut().filter(|c| !c.passive) {
        let mut ex = Vec::with_capacity(c.ex.len() + 1);
        for e in &c.ex {
            let k = key(c, e);
            let Some(&(lo, hi, _, _, ka, kb)) = (e.src == SRC_INPUT).then(|| cuts.get(&k)).flatten() else { ex.push(*e); continue };
            *rows.entry(k).or_default() += 1;
            // the exon's own first and last node stay; the cut's two ends come from the alignment
            let (ka, kb) = ((e.k1.min(ka.1), ka.1), (kb.0, e.k2.max(kb.0)));
            // genomic low and high piece; the coding-first one takes ka
            let (kl, kh) = if c.strand == b'-' { (kb, ka) } else { (ka, kb) };
            let low = keep_low(c.strand, e.start, e.end, lo, hi);
            ex.push(ChainExon { start: e.start, end: lo - 1, k1: kl.0, k2: kl.1, src: if low { SRC_INPUT } else { SRC_CUT }, codon: e.codon, bits: 0.0, run: false, owes: false, five: 0 });
            ex.push(ChainExon { start: hi + 1, end: e.end, k1: kh.0, k2: kh.1, src: if low { SRC_CUT } else { SRC_INPUT }, codon: e.codon, bits: 0.0, run: false, owes: false, five: 0 });
        }
        c.ex = ex;
        sort_exons(&mut c.ex);
    }
    let mut keys: Vec<_> = cuts.iter().collect();
    keys.sort_by(|a, b| (&a.0.1, a.0.3).cmp(&(&b.0.1, b.0.3)));
    let mut log = String::new();
    for (k, &(lo, hi, s, free, ka, kb)) in keys {
        let kept = if keep_low(k.2, k.3, k.4, lo, hi) { (k.3, lo - 1) } else { (hi + 1, k.4) };
        let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.0}\t{:.2}\t{}-{}\t{}-{}\t{}\t{}-{}", k.0, k.1, k.2 as char, k.3, k.4, lo, hi, s, free,
                         ka.0, ka.1, kb.0, kb.1, rows.get(k).copied().unwrap_or(0), kept.0, kept.1);
    }
    log
}

/// tail exons, from the first, that need a copy for a rebase (or all of a shorter tail)
const TAIL_MIN: usize = 2;

/// Longest in-order run taking one copy per exon from the first on; ties to the higher total margin.
fn best_run(cand: &[Vec<(ChainExon, f32)>], plus: bool) -> Vec<(ChainExon, f32)> {
    let n = cand.len();
    if n == 0 { return Vec::new(); }
    // per copy: run length from it, its total margin, the next exon's copy
    let mut st: Vec<Vec<(usize, f32, Option<usize>)>> = cand.iter().map(|v| vec![(1, 0.0, None); v.len()]).collect();
    for j in (0..n).rev() {
        for i in 0..cand[j].len() {
            let (e, m) = &cand[j][i];
            let mut b = (1usize, *m, None);
            if j + 1 < n {
                for (k, (f, _)) in cand[j + 1].iter().enumerate() {
                    if if plus { f.start <= e.end } else { f.end >= e.start } { continue; }
                    let t = st[j + 1][k];
                    if t.0 + 1 > b.0 || (t.0 + 1 == b.0 && t.1 + m > b.1) { b = (t.0 + 1, t.1 + m, Some(k)); }
                }
            }
            st[j][i] = b;
        }
    }
    let rank = |i: usize| (st[0][i].0, st[0][i].1);
    let mut cur = (0..cand[0].len()).max_by(|&a, &b| rank(a).partial_cmp(&rank(b)).unwrap_or(std::cmp::Ordering::Equal));
    let (mut out, mut j) = (Vec::new(), 0);
    while let Some(i) = cur {
        out.push(cand[j][i]);
        cur = st[j][i].2;
        j += 1;
    }
    out
}

/// An N-terminal row: its own start exons, then a tail of a base row's exons.
struct TailRow {
    ci: usize,
    /// its own exons, before the tail
    own: usize,
    /// from its last own exon to the next clustered exon of the model
    lo: i64,
    hi: i64,
    /// larger: nearer the tail
    pos: i64,
}

/// A tail found again between an N-terminal row and the next N-terminal is that row's
/// own: it takes the copies and stops being an N-terminal row, and the N-terminal rows
/// upstream of it, which cannot splice past them, take them too. Returns the log rows.
fn rebase_tails(cs: &mut [Chain], models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts) -> (String, String) {
    let mut rows: Vec<TailRow> = Vec::new();
    let mut groups: HashMap<(String, String, u8, Vec<(i64, i64)>), Vec<usize>> = HashMap::new();
    let mut found: Vec<Option<Vec<(ChainExon, f32)>>> = {
        let key = |c: &Chain, e: &ChainExon| (c.model.clone(), c.scaffold.clone(), c.strand, e.start, e.end);
        let mut base: HashSet<(String, String, u8, i64, i64)> = HashSet::new();
        let mut taken: HashMap<(&str, u8), Vec<(i64, i64, &str)>> = HashMap::new();
        for c in cs.iter().filter(|c| !c.passive) {
            let v = taken.entry((c.scaffold.as_str(), c.strand)).or_default();
            for e in &c.ex {
                v.push((e.start, e.end, c.model.as_str()));
                if !c.flank_only { base.insert(key(c, e)); }
            }
        }
        for (ci, c) in cs.iter().enumerate() {
            // a row split over scaffolds (name@n) is left alone
            if !c.flank_only || c.passive || c.gene.contains('@') || !mid.contains_key(&c.model) || !genome.contains_key(&c.scaffold) { continue; }
            let own = c.ex.iter().take_while(|e| !base.contains(&key(c, e))).count();
            if own == 0 || own == c.ex.len() || c.ex[own..].iter().any(|e| !base.contains(&key(c, e))) { continue; }
            let plus = c.strand == b'+';
            let olo = c.ex[..own].iter().map(|e| e.start).min().unwrap();
            let ohi = c.ex[..own].iter().map(|e| e.end).max().unwrap();
            if c.ex[own..].iter().any(|e| if plus { e.start <= ohi } else { e.end >= olo }) { continue; }
            let near = taken[&(c.scaffold.as_str(), c.strand)].iter().filter(|x| x.2 == c.model);
            let (lo, hi) = if plus {
                (ohi + 1, near.filter(|x| x.0 > ohi).map(|x| x.0).min().unwrap_or(ohi + 1) - 1)
            } else {
                (near.filter(|x| x.1 < olo).map(|x| x.1).max().unwrap_or(olo - 1) + 1, olo - 1)
            };
            let tail: Vec<(i64, i64)> = c.ex[own..].iter().map(|e| (e.start, e.end)).collect();
            groups.entry((c.model.clone(), c.scaffold.clone(), c.strand, tail)).or_default().push(rows.len());
            rows.push(TailRow { ci, own, lo, hi, pos: if plus { ohi } else { -olo } });
        }
        // one tail exon at a time, for the rows that had a copy of every one before it, each reading frame on its own:
        // a row with a long stretch to search does not hold up the rest
        let dbg = std::env::var_os("EXONFILL_DEBUG_TAILS").is_some();
        let mut cand: Vec<Vec<Vec<(ChainExon, f32)>>> = vec![Vec::new(); rows.len()];
        let mut open: Vec<usize> = (0..rows.len()).collect();
        for n in 0.. {
            open.retain(|&i| cand[i].len() == n && rows[i].own + n < cs[rows[i].ci].ex.len());
            if open.is_empty() { break; }
            let got = par_map(3 * open.len(), o.threads, |t| rows[open[t / 3]].hi - rows[open[t / 3]].lo, |t, al| {
                let r = &rows[open[t / 3]];
                let c = &cs[r.ci];
                let x = &c.ex[r.own + n];
                let hid = mid[&c.model];
                if dbg { eprintln!("[tails] row {} {} {} search {}..{}: copies of tail exon {}-{} k{}-{}, frame {}", c.gene, c.scaffold, c.strand as char, r.lo, r.hi, x.start, x.end, x.k1, x.k2, t % 3); TAIL_DEBUG.with(|d| d.set(true)); }
                let mut v = copies(al, hid, &models[hid], o.prm.code, c.strand, x, &genome[&c.scaffold], r.lo, r.hi, o.alt_size, o.alt_nodes_large, t % 3..t % 3 + 1);
                TAIL_DEBUG.with(|d| d.set(false));
                let other = &taken[&(c.scaffold.as_str(), c.strand)];
                v.retain(|(e, _)| !other.iter().any(|y| e.start <= y.1 && y.0 <= e.end));
                v
            });
            for (t, v) in got.into_iter().enumerate().collect::<Vec<_>>().chunks(3).map(|f| (f[0].0 / 3, f.iter().flat_map(|x| x.1.iter().copied()).collect::<Vec<_>>())) {
                if !v.is_empty() { cand[open[t]].push(v); }
            }
        }
        rows.iter().zip(&cand).map(|(r, cand)| {
            let c = &cs[r.ci];
            let run = best_run(cand, c.strand == b'+');
            if dbg { eprintln!("[tails] row {}: run of {} copies (needs {})", c.gene, run.len(), TAIL_MIN.min(c.ex.len() - r.own)); }
            (!run.is_empty() && run.len() >= TAIL_MIN.min(c.ex.len() - r.own)).then_some(run)
        }).collect()
    };
    let mut probe_log = String::new();
    let mut from_probe = vec![false; rows.len()];
    if o.tail_search && !rows.is_empty() {
        let (pf, pl) = tail_probes(&rows, cs, models, mid, genome, o);
        probe_log = pl;
        for (i, f) in pf.into_iter().enumerate() { if f.is_some() { found[i] = f; from_probe[i] = true; } }
    }
    // from the row nearest the tail outward: a row takes its own find, else the nearest one downstream
    let mut plan: Vec<(usize, usize)> = Vec::new(); // row, owner row
    for idx in groups.values() {
        let mut idx = idx.clone();
        idx.sort_by_key(|&i| std::cmp::Reverse(rows[i].pos));
        let mut cur: Option<usize> = None;
        for i in idx {
            // tail_own_only: a probe's find stays with its own row; the rows upstream keep following rebase_tails' own finds
            if o.tail_own_only && from_probe[i] { plan.push((i, i)); continue; }
            if found[i].is_some() { cur = Some(i); }
            if let Some(oi) = cur { plan.push((i, oi)); }
        }
    }
    plan.sort();
    let mut log = String::new();
    for (i, oi) in plan {
        let (r, run) = (&rows[i], found[oi].as_ref().unwrap());
        let owner = cs[rows[oi].ci].gene.clone();
        let c = &mut cs[r.ci];
        let old: Vec<String> = c.ex[r.own..].iter().map(|e| format!("{}-{}", e.start, e.end)).collect();
        let new: Vec<String> = run.iter().map(|(e, m)| format!("{}-{}:{}-{}:{:.1}", e.start, e.end, e.k1, e.k2, m)).collect();
        let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c.gene, owner, c.scaffold, c.strand as char, r.lo, r.hi,
                         old.len(), run.len(), old.join(";"), new.join(";"));
        c.ex.truncate(r.own);
        c.ex.extend(run.iter().map(|(e, _)| ChainExon { src: SRC_TAIL, ..*e }));
        sort_exons(&mut c.ex);
        if i == oi { c.flank_only = false; }
        c.rebased = Some(owner);
    }
    (log, probe_log)
}

/// tail_search: each N-terminal row's own exons as a probe row, searched with exonfill's windows (ORF pieces,
/// gap fill, rounds; the gap behind a new end exon searched too) only within its stretch (TailRow lo..hi), then refined. A probe that
/// gained exons, reaches within 15 nodes of the model's end, reads with no frameshift or stop at its junctions and ends on a stop codon
/// is that row's own ending. Returns the finds (as rebase_tails' runs) and a log.
fn tail_probes(rows: &[TailRow], cs: &[Chain], models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts)
               -> (Vec<Option<Vec<(ChainExon, f32)>>>, String) {
    let mut probes: Vec<Chain> = rows.iter().enumerate().map(|(i, r)| {
        let c = &cs[r.ci];
        Chain { gene: format!("{}~tp{}", c.gene, i), model: c.model.clone(), scaffold: c.scaffold.clone(), strand: c.strand, klo: c.klo, khi: c.khi,
                flank_only: false, passive: false, imx: false, nested: false, learn: false, alt_of: None, rebased: None, ex: c.ex[..r.own].to_vec() }
    }).collect();
    let bounds: Vec<(i64, i64)> = rows.iter().map(|r| (r.lo, r.hi)).collect();
    probe_rounds(&mut probes, &bounds, models, mid, genome, o);
    let mut pc: HashMap<String, JxOut> = HashMap::new();
    let (rf, ps) = refine_all(models, mid, o, &probes, genome, true, true, &mut pc, None, None);
    let mut log = String::from("# row probe scaffold strand lo hi added(start-end:k1-k2:src) reach model_end frameshifts stops stop_codon colinear own_end tail_cover\n");
    let mut out = Vec::with_capacity(rows.len());
    for (i, r) in rows.iter().enumerate() {
        let (c, p) = (&cs[r.ci], &probes[i]);
        let own: HashSet<(i64, i64)> = c.ex[..r.own].iter().map(|e| (e.start, e.end)).collect();
        let added: Vec<ChainExon> = p.ex.iter().filter(|e| !own.contains(&(e.start, e.end))).copied().collect();
        let reach = p.ex.iter().map(|e| e.k2).max().unwrap_or(0);
        let n = p.ex.len();
        let stop = n > 0 && rf.ex[i][n - 1].stop_g != 0;
        let clean = ps[i].nfs == 0 && ps[i].nstop == 0;
        // exons in model order must also follow one another along the gene (no exon placed behind a later one)
        let plus = c.strand == b'+';
        let colinear = p.ex.windows(2).all(|w| if plus { w[1].start > w[0].end } else { w[1].end < w[0].start });
        // tail_cover: the find must cover most of the nodes of the tail it would replace
        let nodes = |v: &mut Vec<(i64, i64)>| -> Vec<(i64, i64)> { v.sort(); let mut m: Vec<(i64, i64)> = Vec::new();
            for &(a, b) in v.iter() { match m.last_mut() { Some(l) if a <= l.1 + 1 => l.1 = l.1.max(b), _ => m.push((a, b)) } } m };
        let old = nodes(&mut c.ex[r.own..].iter().map(|e| (e.k1, e.k2)).collect());
        let new = nodes(&mut added.iter().map(|e| (e.k1, e.k2)).collect());
        let old_n: i64 = old.iter().map(|x| x.1 - x.0 + 1).sum();
        let shared: i64 = old.iter().map(|x| new.iter().map(|y| (x.1.min(y.1) - x.0.max(y.0) + 1).max(0)).sum::<i64>()).sum();
        let cover = if old_n > 0 { shared as f64 / old_n as f64 } else { 1.0 };
        let ok = !added.is_empty() && reach >= c.khi - 15 && clean && stop && colinear && (o.tail_cover <= 0.0 || cover >= o.tail_cover);
        let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}", c.gene, p.gene, c.scaffold, c.strand as char, r.lo, r.hi,
                         added.iter().map(|e| format!("{}-{}:{}-{}:{}", e.start, e.end, e.k1, e.k2, SRC_NAME[e.src as usize])).collect::<Vec<_>>().join(";"),
                         reach, c.khi, ps[i].nfs, ps[i].nstop, stop as u8, colinear as u8, ok as u8, cover);
        out.push(ok.then(|| added.into_iter().map(|e| (e, 0.0f32)).collect()));
    }
    (out, log)
}

/// tail_search: the window rounds of run(), for probe rows only, each window clipped to its probe's stretch;
/// no ORF or junction caches; a row that grows at an end also gets the gap next to the new exon searched.
fn probe_rounds(cs: &mut [Chain], bounds: &[(i64, i64)], models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts) {
    let (mut only, mut newg): (Option<HashSet<(usize, u8)>>, Option<HashSet<(usize, i64, i64)>>) = (None, None);
    for _round in 0..=o.flank_rounds {
        let mut wins = chain_windows(cs, genome, &o.chain, only.as_ref(), newg.as_ref());
        for w in wins.iter_mut() { let (lo, hi) = bounds[w.ci]; w.gs = w.gs.max(lo); w.ge = w.ge.min(hi); w.also.retain(|&c2| bounds[c2] == bounds[w.ci]); }
        wins.retain(|w| w.ge - w.gs >= 30);
        if wins.is_empty() { break; }
        let csr: &[Chain] = cs;
        let win_cost = |i: usize| (wins[i].k2 - wins[i].k1 + 1).max(1) * (wins[i].ge - wins[i].gs + 1);
        let outs: Vec<WinOut> = par_map(wins.len(), o.threads, win_cost, |i, al| {
            let mut wo = WinOut::default();
            let w = &wins[i];
            let c = &csr[w.ci];
            let Some(&hid) = mid.get(&c.model) else { return wo };
            let hmm = &models[hid];
            let Some(sc) = genome.get(&c.scaffold) else { return wo };
            let wl = w.ge - w.gs + 1;
            let mut k1 = 1.max(w.k1);
            let mut k2 = (hmm.m as i64).min(w.k2);
            if k2 < k1 { k1 = 1.max((hmm.m as i64).min(k1)); k2 = k1; }
            let id = format!("p{i}");
            let lead = format!("{}\t{}\t{}", c.gene, c.scaffold, c.strand as char);
            let e = &c.ex[w.ia];
            let (alo, ahi) = if w.kind == GAP { (1, wl) } else if w.ge < e.start { (0, wl) } else { (1, 0) };
            let seg: Vec<u8> = masked(&sc[(w.gs - 1) as usize..w.ge as usize], w.gs, w.mask);
            let mut kept: Vec<ChainExon> = Vec::new();
            let plus = c.strand == b'+';
            let before = w.kind != GAP && (if plus { w.ge < e.start } else { w.gs > e.end });
            let start = before && lead_start_reach(e.k1 - 1)
                .is_some_and(|reach| start_upstream(o.prm.code, sc, plus, if plus { e.start } else { e.end }, reach).is_some());
            let joined = o.splice && w.kind == GAP && {
                let (a, b) = (c.ex[w.ia], c.ex[w.ib.unwrap()]);
                fill_gap(al, hid, hmm, o, c, &a, &b, sc, w.mask, &format!("q{i}"), w.ci, &mut wo, None)
            };
            orf_window(al, hid, hmm, o.prm.code, &o.orf, &id, &lead, w.gs - 1, c.strand, k1, k2, alo, ahi, &seg, start, joined, &mut wo.segments, &mut kept, None);
            for k in kept {
                wo.pend.push((w.ci, k, w.kind));
                for &c2 in &w.also { wo.pend.push((c2, k, w.kind)); }
            }
            wo
        });
        let pend: Vec<(usize, ChainExon, u8)> = outs.into_iter().flat_map(|wo| wo.pend).collect();
        let mut grew: HashSet<(usize, u8)> = HashSet::new();
        let mut new_gaps: HashSet<(usize, i64, i64)> = HashSet::new();
        for pass in 0..2 {
            for (ci, e, kind) in &pend {
                if (e.src == SRC_SPLICE) == (pass == 0) && add_exon(&mut cs[*ci], e) {
                    grew.insert((*ci, *kind));
                    if *kind != GAP { new_gaps.insert((*ci, e.start, e.end)); }
                }
            }
        }
        if grew.is_empty() { break; }
        only = Some(grew);
        newg = Some(new_gaps);
    }
}

/// missing nodes a gap needs before a sibling row's exon is looked for in it
const SIBFILL_MIN_NODES: i64 = 10;
/// nodes a sibling exon may reach past the gap's own
const SIBFILL_NODE_SLACK: i64 = 5;

/// A row's gap that a sibling row (same model and strand, sharing the exon on either side)
/// fills with an exon on the gap's nodes takes that exon's copy in the gap, found by the exon's
/// own residues (seq_copy). It keeps exons the model scores too weakly to fill the gap, and a
/// start row's own copy in place of the sibling's exon copy_to_flank_rows would give it.
/// Returns the log rows.
fn sibling_fill(cs: &mut [Chain], genome: &HashMap<String, Vec<u8>>, o: &Opts) -> String {
    let same = |x: &ChainExon, y: &ChainExon| x.start == y.start && x.end == y.end;
    let mut taken: HashMap<(&str, u8, &str), Vec<(i64, i64)>> = HashMap::new();
    for c in cs.iter().filter(|c| !c.passive) {
        taken.entry((c.scaffold.as_str(), c.strand, c.model.as_str())).or_default().extend(c.ex.iter().map(|e| (e.start, e.end)));
    }
    // (row, gap lo, gap hi, sibling, its exon, part of the gap past the other alternatives)
    let mut todo: Vec<(usize, i64, i64, usize, ChainExon, Option<(i64, i64)>)> = Vec::new();
    for (ci, c) in cs.iter().enumerate() {
        if c.passive || !genome.contains_key(&c.scaffold) { continue; }
        for j in 1..c.ex.len() {
            let (a, b) = (c.ex[j - 1], c.ex[j]);
            if b.k1 - a.k2 - 1 < SIBFILL_MIN_NODES { continue; }
            let (lo, hi) = if c.strand == b'+' { (a.end + 1, b.start - 1) } else { (b.end + 1, a.start - 1) };
            if hi - lo + 1 < 2 * MIN_INTRON as i64 { continue; }
            let sib = cs.iter().enumerate().filter(|&(si, s)| si != ci && !s.passive && s.model == c.model && s.scaffold == c.scaffold
                && s.strand == c.strand && s.ex.iter().any(|y| same(y, &a) || same(y, &b)))
                .flat_map(|(si, s)| s.ex.iter().map(move |x| (si, *x)))
                .filter(|(_, x)| x.k1 >= a.k2 + 1 - SIBFILL_NODE_SLACK && x.k2 <= b.k1 - 1 + SIBFILL_NODE_SLACK && !same(x, &a) && !same(x, &b))
                .max_by_key(|(_, x)| x.k2 - x.k1);
            if let Some((si, x)) = sib {
                // the row's own exon lies beside its unshared flank, before any other alternative
                let (sa, sb) = (cs[si].ex.iter().any(|y| same(y, &a)), cs[si].ex.iter().any(|y| same(y, &b)));
                let past = if o.chain.siblings { sibling_mask(cs, ci, &a, &b, lo, hi, true) } else { None }
                    .map(|(p, q)| if sa == sb { (p, q) } else if sb == (c.strand == b'+') { (p, hi) } else { (lo, q) });
                todo.push((ci, lo, hi, si, x, past));
            }
        }
    }
    let found: Vec<Option<(ChainExon, f32)>> = par_map(todo.len(), o.threads, |t| todo[t].2 - todo[t].1, |t, _| {
        let (ci, lo, hi, _, x, past) = todo[t];
        let c = &cs[ci];
        let mut tk = taken[&(c.scaffold.as_str(), c.strand, c.model.as_str())].clone();
        tk.extend(past);
        seq_copy(o.prm.code, c.strand, &x, &genome[&c.scaffold], lo, hi, &tk, o.alt_size)
            .filter(|(e, _)| !tk.iter().any(|&(s, f)| e.start <= f && s <= e.end))
    });
    let mut log = String::new();
    for ((ci, lo, hi, si, x, _), f) in todo.iter().zip(found) {
        let c = &cs[*ci];
        let got = f.as_ref().map_or("-".to_string(), |(e, m)| format!("{}-{}:{}-{}:{:.1}", e.start, e.end, e.k1, e.k2, m));
        let _ = writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}-{}:{}-{}\t{}", c.gene, c.scaffold, c.strand as char, lo, hi,
                         x.k2 - x.k1 + 1, cs[*si].gene, x.start, x.end, x.k1, x.k2, got);
        if let Some((e, _)) = f { add_exon(&mut cs[*ci], &e); }
    }
    log
}

/// nt between two exons, 0 when they touch or overlap
fn exon_gap(x: &ChainExon, y: &ChainExon) -> i64 {
    (y.start - x.end - 1).max(x.start - y.end - 1).max(0)
}

/// A recovered exon in a row's gap gives way to a sibling row's exon on the same nodes in
/// that gap lying nearer the row's own side of it (the flank the sibling does not share):
/// an alternative's first exon sits beside the rest of its own block. Returns the log rows.
fn nearest_copies(cs: &mut [Chain], size: f64) -> String {
    let same = |x: &ChainExon, y: &ChainExon| x.start == y.start && x.end == y.end;
    let mut plan: Vec<(usize, usize, ChainExon, usize, i64, i64)> = Vec::new(); // row, exon, copy, sibling, gap before, after
    for (ci, c) in cs.iter().enumerate() {
        if c.passive { continue; }
        for j in 1..c.ex.len().saturating_sub(1) {
            let (a, e, b) = (c.ex[j - 1], c.ex[j], c.ex[j + 1]);
            if e.src == SRC_INPUT || e.src == SRC_CUT { continue; }
            let (lo, hi) = (a.end.min(b.end), a.start.max(b.start));
            let mut best: Option<(i64, usize, ChainExon, i64)> = None;
            for (si, s) in cs.iter().enumerate() {
                if si == ci || s.passive || s.model != c.model || s.scaffold != c.scaffold || s.strand != c.strand { continue; }
                let (sa, sb) = (s.ex.iter().any(|y| same(y, &a)), s.ex.iter().any(|y| same(y, &b)));
                if sa == sb { continue; }
                let own = if sa { b } else { a };
                let mine = exon_gap(&e, &own);
                for y in &s.ex {
                    let ov = y.k2.min(e.k2) - y.k1.max(e.k1) + 1;
                    if same(y, &e) || y.start <= lo || y.end >= hi || 2 * ov < (y.k2 - y.k1).min(e.k2 - e.k1) + 1 { continue; }
                    if c.ex.iter().enumerate().any(|(k, x)| k != j && y.start <= x.end && x.start <= y.end) { continue; }
                    // a copy, not another version of the same exon: apart from it and of like length
                    let (ly, le) = ((y.end - y.start + 1) as f64, (e.end - e.start + 1) as f64);
                    if (y.start <= e.end && e.start <= y.end) || ly.min(le) < size * ly.max(le) { continue; }
                    let d = exon_gap(y, &own);
                    if d < mine && best.as_ref().map_or(true, |bb| d < bb.0) { best = Some((d, si, *y, mine)); }
                }
            }
            if let Some((d, si, y, mine)) = best { plan.push((ci, j, y, si, mine, d)); }
        }
    }
    let mut log = String::new();
    let mut touched = HashSet::new();
    for (ci, j, y, si, mine, d) in plan {
        let sib = cs[si].gene.clone();
        let c = &mut cs[ci];
        let e = c.ex[j];
        let _ = writeln!(log, "{}\t{}\t{}\t{}-{}:{}-{}\t{}-{}:{}-{}\t{}\t{}\t{}", c.gene, c.scaffold, c.strand as char,
                         e.start, e.end, e.k1, e.k2, y.start, y.end, y.k1, y.k2, sib, mine, d);
        c.ex[j] = ChainExon { src: SRC_SIBFILL, ..y };
        touched.insert(ci);
    }
    for ci in touched { sort_exons(&mut cs[ci].ex); }
    log
}

/// model nodes an intron skips before its sequence is tested as coding
const FAKE_CUT_SKIP: i64 = 5;

/// The path has an intron skipping FAKE_CUT_SKIP+ nodes whose sequence is a multiple of 3
/// and reads without a stop in the upstream exon's frame.
fn fake_cut(code: Code, jx: &Junction) -> bool {
    let dna = jx.dna();
    jx.res.exons.windows(2).any(|w| {
        let (x, y) = (&w[0], &w[1]);
        if x.nmatch == 0 || y.nmatch == 0 || y.kf - x.kl - 1 < FAKE_CUT_SKIP { return false; }
        let (lo, hi) = (x.hi + 1, y.lo - 1);
        let len = hi - lo + 1;
        if len < MIN_INTRON as i64 || len % 3 != 0 { return false; }
        let s = lo - y.phase.max(0) as i64;
        (0..(len + 2) / 3 + 1).all(|i| {
            let p = s + 3 * i;
            p < 0 || p as usize + 3 > dna.len() || p > hi || translate(code, &dna[p as usize..p as usize + 3]) != b'*'
        })
    })
}

/// A gap exon of `len` nt goes in at `min_seg`, or from `short_frame_seg` (0: never) when leaving it out would
/// break the frame between its neighbours (length not a multiple of 3) on a path with no frameshift or stop.
fn fill_seg_kept(min_seg: i64, short_frame_seg: i64, len: i64, clean: bool) -> bool {
    len >= min_seg || (short_frame_seg > 0 && len >= short_frame_seg && len % 3 != 0 && clean)
}

/// Which gap exons of a fill path go in, from each one's (length, usable: matches and not a repeat). An exon of `min_seg`
/// or more goes in alone. Adjacent usable exons each under `min_seg` form a run, judged together: leaving out part of a
/// run shifts the frame between its neighbours (Folsomia Dscam1: 23 + 25 nt, where the 25-nt exon went in alone). A run
/// goes in whole when its total passes the frame rule of `fill_seg_kept` (total >= `short_frame_seg`, not a multiple of 3,
/// clean path) or one of its exons would go in alone; otherwise none of it. A run of one is judged as before. Also returns
/// whether a run of two or more went in.
fn fill_exons_kept(min_seg: i64, short_frame_seg: i64, ex: &[(i64, bool)], clean: bool) -> (Vec<bool>, bool) {
    let mut take = vec![false; ex.len()];
    let mut multi = false;
    let mut i = 0;
    while i < ex.len() {
        let (len, usable) = ex[i];
        if !usable || len >= min_seg {
            take[i] = usable;
            i += 1;
            continue;
        }
        let j0 = i;
        while i < ex.len() && ex[i].1 && ex[i].0 < min_seg { i += 1; }
        let run = &ex[j0..i];
        let total: i64 = run.iter().map(|x| x.0).sum();
        let frame = short_frame_seg > 0 && clean && total >= short_frame_seg && total % 3 != 0;
        let go = frame || run.iter().any(|x| fill_seg_kept(min_seg, short_frame_seg, x.0, clean));
        if go {
            take[j0..i].iter_mut().for_each(|t| *t = true);
            multi |= run.len() > 1;
        }
    }
    (take, multi)
}

#[allow(clippy::too_many_arguments)]
/// True when a and b join on their own: one exon or one clean intron, no frameshift or
/// stop, and no model node skipped between them.
fn fill_gap(al: &mut Aligner, hid: usize, hmm: &Hmm, o: &Opts, c: &Chain, a: &ChainExon, b: &ChainExon, sc: &[u8],
            mask: Option<(i64, i64)>, jid: &str, ci: usize, wo: &mut WinOut, pre: Option<&Junction>) -> bool {
    let lo = a.start.min(b.start);
    let hi = a.end.max(b.end);
    let owned;
    let jx: &Junction = match pre {
        Some(j) => j,
        None => { owned = fill_junction(al, hid, hmm, o, c, a, b, sc, mask); &owned }
    };
    let st = c.strand as char;
    if jx.status != JxStatus::Ok {
        let _ = writeln!(wo.fills, "{}\t{}\t{}\t-\t-\t{}\t{}", c.gene, c.scaffold, st, jx.status.name(), jid);
        return false;
    }
    let res = &jx.res;
    // evidence in bits against log2 of the search space: gap searched (not masked) x missing nodes x 3 frames
    let e = (res.free - res.null) / 2.0;
    let masked = mask.map_or(0, |(x, y)| (y.min(hi) - x.max(lo) + 1).max(0));
    let space = (jx.gap - masked).max(1) * (b.k1 - a.k2 - 1).max(1) * 3;
    let need = (space as f64).log2() + o.fill_margin;
    let mut segs: Vec<String> = Vec::new();
    let clean = res.nfs == 0 && res.nstop == 0;
    let seg_ok = |len: i64| fill_seg_kept(o.min_seg, o.short_frame_seg, len, clean);
    for &(s0, s1) in &res.segs {
        if !seg_ok(s1 - s0 + 1) { continue; }
        let (p, q) = (lo - 1 + jx.pos(s0), lo - 1 + jx.pos(s1));
        segs.push(format!("{}-{}", p.min(q), p.max(q)));
    }
    let n = res.exons.len();
    let dna = jx.dna();
    // a short-period repeat (e.g. (TA)n read as IYIY) is not an exon
    let rep: Vec<bool> = res.exons.iter().enumerate().map(|(i, x)| e >= need && i > 0 && i + 1 < n
        && exon_is_repeat(o.prm.code, &dna[x.lo as usize..=x.hi as usize], hmm, x.kf, x.kl)).collect();
    let gaps: Vec<(i64, bool)> = (1..n.saturating_sub(1)).map(|i| (res.exons[i].hi - res.exons[i].lo + 1, res.exons[i].nmatch > 0 && !rep[i])).collect();
    let (take, multi) = fill_exons_kept(o.min_seg, o.short_frame_seg, &gaps, clean);
    // a run of short exons that goes in together counts as the path's long segment
    let kept = e >= need && (!segs.is_empty() || multi);
    let _ = writeln!(wo.fills, "{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c.gene, c.scaffold, st,
                     if segs.is_empty() { "-".to_string() } else { segs.join(";") }, e, need, res.free / 2.0, res.null / 2.0, jx.gap,
                     res.nmatch, res.kf, res.kl, res.nfs, res.nstop, res.nnonc, kept as i32, jid);
    for (i, x) in res.exons.iter().enumerate() {
        let role = if i == 0 { "A" } else if i == n - 1 { "B" } else { "gap" };
        let (p, q) = (lo - 1 + jx.pos(x.lo), lo - 1 + jx.pos(x.hi));
        let ac = if x.acc >= 0 { lo - 1 + jx.pos(x.acc) } else { 0 };
        let dn = if x.don >= 0 { lo - 1 + jx.pos(x.don) } else { 0 };
        let asite = if x.acc >= 1 { format!("{}{}", dna[x.acc as usize - 1] as char, dna[x.acc as usize] as char) } else { "--".into() };
        let dsite = if x.don >= 0 && x.don + 1 < jx.d { format!("{}{}", dna[x.don as usize] as char, dna[x.don as usize + 1] as char) } else { "--".into() };
        let kept = kept && !rep[i];
        let _ = writeln!(wo.exons, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c.gene, c.scaffold, st,
                         jid, i, role, p.min(q), p.max(q), ac, dn, asite, dsite, x.phase, x.nmatch, x.kf, x.kl, kept as i32);
        if kept && i > 0 && i < n - 1 && take[i - 1] {
            wo.pend.push((ci, ChainExon { start: p.min(q), end: p.max(q), k1: x.kf, k2: x.kl, src: SRC_SPLICE, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }, GAP));
        }
    }
    res.nfs == 0 && res.nstop == 0 && res.nnonc == 0 && (n == 1 || (n == 2 && res.exons[1].kf - res.exons[0].kl <= 1))
}

/// The gap junction fill_gap aligns: a and b through the gap, the mask read as N.
#[allow(clippy::too_many_arguments)]
fn fill_junction(al: &mut Aligner, hid: usize, hmm: &Hmm, o: &Opts, c: &Chain, a: &ChainExon, b: &ChainExon, sc: &[u8],
                 mask: Option<(i64, i64)>) -> Junction {
    let lo = a.start.min(b.start);
    let hi = a.end.max(b.end);
    let seq = masked(&sc[(lo - 1) as usize..hi as usize], lo, mask);
    let mut cuts: Vec<(i64, i64)> = mask.map(|(x, y)| (x - lo + 1, y - lo + 1)).into_iter().collect();
    // fill_seed: stretches of a long gap with nothing exon-like for the missing nodes align as intron only
    let (gs, ge) = (a.end.min(b.end) + 1, a.start.max(b.start) - 1);
    if o.fill_seed > 0 && ge - gs + 1 >= o.fill_seed {
        let (first, second) = if a.k1 <= b.k1 { (a, b) } else { (b, a) };
        let (mut k1, mut k2) = (first.k2 + 1 - 10, second.k1 - 1 + 10);
        if k2 - k1 < 20 { k1 -= 10; k2 += 10; }
        let m = hmm.m as i64;
        cuts.extend(seed_cut(al, hid, hmm, o.prm.code, sc, c.strand == b'+', gs, ge, k1.clamp(1, m) as usize, k2.clamp(1, m) as usize,
                             o.refine_seed_pad, o.refine_seed_pad, o.fill_seed_bits as f32)
            .into_iter().map(|(x, y)| (x - lo + 1, y - lo + 1)));
    }
    let jx = junction_multi(al, hid, hmm, &o.prm, o.keep, &seq, c.strand,
             a.k1, a.k2, a.start - lo + 1, a.end - lo + 1, b.k1, b.k2, b.start - lo + 1, b.end - lo + 1, &cuts);
    // CALIBRATION 2026-12-01 (EXONFILL_SEEDCAL=min gap nt): each inner exon of the fill path with the best scan piece within 300 nt
    if let Some(mg) = std::env::var("EXONFILL_SEEDCAL").ok().and_then(|v| v.parse::<i64>().ok()) {
        if jx.status == JxStatus::Ok && ge - gs + 1 >= mg && jx.res.exons.len() > 2 {
            let (first, second) = if a.k1 <= b.k1 { (a, b) } else { (b, a) };
            let (mut k1, mut k2) = (first.k2 + 1 - 10, second.k1 - 1 + 10);
            if k2 - k1 < 20 { k1 -= 10; k2 += 10; }
            let m = hmm.m as i64;
            let (k1, k2) = (k1.clamp(1, m) as usize, k2.clamp(1, m) as usize);
            let pcs = seed_pieces(al, hid, hmm, o.prm.code, sc, c.strand == b'+', gs, ge, k1, k2);
            let n = jx.res.exons.len();
            for x in &jx.res.exons[1..n - 1] {
                let (p, q) = (lo - 1 + jx.pos(x.lo), lo - 1 + jx.pos(x.hi));
                let (e0, e1) = (p.min(q), p.max(q));
                let best = |jn: bool| pcs.iter().filter(|t| t.3 == jn && t.0 - 300 <= e1 && t.1 + 300 >= e0).map(|t| t.2).fold(f32::NEG_INFINITY, f32::max);
                let own = pcs.iter().filter(|t| !t.3 && t.0 <= e0 && t.1 >= e1).map(|t| t.2).fold(f32::NEG_INFINITY, f32::max);
                eprintln!("[seedcal]\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{}", c.gene, c.scaffold, c.strand as char, e0, e1, gs, ge,
                          k2 - k1 + 1, x.nmatch, x.kl - x.kf + 1, best(false), best(true), own, b.k1 - a.k2 - 1);
            }
        }
    }
    jx
}

/// CALIBRATION 2026-12-01: every scan piece of gap gs..ge (stop-to-stop, and neighbours joined across one stop), genomic extents,
/// Forward bits against nodes k1..k2, joined flag
#[allow(clippy::too_many_arguments)]
fn seed_pieces(al: &mut Aligner, hid: usize, hmm: &Hmm, code: Code, sc: &[u8], plus: bool, gs: i64, ge: i64, k1: usize, k2: usize) -> Vec<(i64, i64, f32, bool)> {
    let g = &sc[(gs - 1) as usize..ge as usize];
    let nt: Vec<u8> = if plus { g.to_vec() } else { revcomp(g) };
    al.set(hid, hmm, k1, k2);
    let mut out = Vec::new();
    for f in 0..3usize {
        let mut aa = translate_frame(code, &nt, f);
        let mut orfs: Vec<(usize, usize)> = Vec::new();
        let mut start = 0usize;
        for q in 0..=aa.len() { if q == aa.len() || aa[q] == b'*' { orfs.push((start, q)); start = q + 1; } }
        for x in aa.iter_mut() { if *x == b'*' { *x = b'X'; } }
        let mut put = |s0: usize, q: usize, jn: bool, al: &mut Aligner| {
            if q - s0 < 8 { return; }
            let (x0, x1) = ((f + 3 * s0) as i64, (f + 3 * q) as i64 - 1);
            let gp = |x: i64| if plus { gs + x } else { ge - x };
            out.push((gp(x0).min(gp(x1)), gp(x0).max(gp(x1)), al.fwd_bits(&aa[s0..q]), jn));
        };
        for &(s0, q) in &orfs { put(s0, q, false, al); }
        for w in orfs.windows(2) { if w[1].1 - w[0].0 <= 200 { put(w[0].0, w[1].1, true, al); } }
    }
    out
}

/// What fixes a gap window's fill junction: the model, strand, both exons and the mask.
type FillKey = (String, String, u8, [i64; 8], Option<(i64, i64)>);

fn fill_key(c: &Chain, a: &ChainExon, b: &ChainExon, mask: Option<(i64, i64)>) -> FillKey {
    (c.model.clone(), c.scaffold.clone(), c.strand, [a.start, a.end, a.k1, a.k2, b.start, b.end, b.k1, b.k2], mask)
}

/// Windows that overlap another window of the same model, scaffold, strand and nodes: their ORFs repeat.
fn overlapping_windows(wins: &[Window], cs: &[Chain]) -> Vec<bool> {
    let mut by: HashMap<(&str, &str, u8, i64, i64), Vec<usize>> = HashMap::new();
    for (i, w) in wins.iter().enumerate() {
        let c = &cs[w.ci];
        by.entry((c.model.as_str(), c.scaffold.as_str(), c.strand, w.k1, w.k2)).or_default().push(i);
    }
    let mut out = vec![false; wins.len()];
    for v in by.values_mut() {
        v.sort_by_key(|&i| wins[i].gs);
        let (mut reach, mut owner) = (i64::MIN, None);
        for &i in v.iter() {
            if wins[i].gs <= reach {
                out[i] = true;
                if let Some(j) = owner { out[j] = true; }
            }
            if wins[i].ge > reach { reach = wins[i].ge; owner = Some(i); }
        }
    }
    out
}

/// One distinct junction's refine/pseudo result.
/// One refined junction, reusable across refine passes (rows are formatted
/// per pass, since exon indices change when exons are dropped).
/// nt each part of an exon split at a frameshift must hold
const SPLIT_NT: i64 = 15;

struct JxOut {
    sites: JxSites,
    pseudo: Pseudo,
    status: &'static str,
    gap: i64,
    dis: Vec<(usize, i64, i64, bool)>, // kind, genomic position, length, tight
    /// permissive path score minus the stop-free path's (NaN: not aligned)
    stopfree: f64,
    /// model nodes between the anchors that no exon of the path matches
    left: i64,
}

/// A lead or trail exon's junction: its sites as the search found them, with no model nodes to align.
fn lead_junction(c: &Chain, a: &ChainExon, b: &ChainExon, sc: &[u8]) -> JxOut {
    let plus = c.strand == b'+';
    let (don_g, acc_g) = if plus { (a.end, b.start) } else { (a.start, b.end) };
    let acc_g = if a.five != 0 { a.five } else { acc_g };
    let don_g = if b.src == SRC_TRAIL && b.five != 0 { b.five } else { don_g };
    // bases of the split codon before the intron
    let phase = if b.src == SRC_TRAIL { (if plus { acc_g - b.codon } else { b.codon - acc_g }).rem_euclid(3) as i32 } else { ((a.end - a.start + 1) % 3) as i32 };
    let on = |p: i64| -> u8 {
        let x = sc[(p - 1) as usize].to_ascii_uppercase();
        if plus { x } else { match x { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', _ => b'N' } }
    };
    let d = if plus { 1 } else { -1 };
    let sites = JxSites { ok: true, don_g, acc_g, don_site: [on(don_g + d), on(don_g + 2 * d)], acc_site: [on(acc_g - 2 * d), on(acc_g - d)],
                          phase, n_inner: 0, inner: Vec::new(), joined: false };
    JxOut { sites, pseudo: Pseudo::default(), status: "lead", gap: (acc_g - don_g).abs() - 1, dis: Vec::new(), stopfree: f64::NAN, left: 0 }
}

/// The junction's two exons meet across a strict in-frame stop, with no room for an intron and no frameshift.
fn stop_only(r: &JxOut) -> bool {
    r.gap < MIN_INTRON as i64 && r.dis.iter().any(|x| x.0 == DIS_STOP as usize && x.3) && !r.dis.iter().any(|x| x.0 == DIS_FS as usize)
}

/// The read-through path holds a stop inside one of the junction's own hits (an input exon), and the
/// hit's residues past it, toward the junction, still match model nodes (gate::real_stop).
#[allow(clippy::too_many_arguments)]
fn stop_in_hit(al: &mut Aligner, hid: usize, hmm: &Hmm, code: Code, c: &Chain, a: &ChainExon, b: &ChainExon,
               jx: &Junction, lo: i64, sc: &[u8]) -> bool {
    let stops: Vec<i64> = jx.res.dis.iter().filter(|d| d.kind == DIS_STOP).map(|d| lo - 1 + jx.pos(d.pos)).collect();
    for (e, up) in [(a, true), (b, false)] {
        if e.src != SRC_INPUT || !stops.iter().any(|&g| g >= e.start && g <= e.end) { continue; }
        let one = Chain { ex: vec![*e], ..c.clone() };
        let es = score_chain(al, hid, hmm, code, &one, &[(e.start, e.end)], sc, true, false, |_| false).swap_remove(0);
        if es.frame < 0 { continue; }
        for &s0 in &es.stops {
            if !stops.iter().any(|&g| (g - s0).abs() <= 2) { continue; }
            let k = (((if c.strand == b'-' { e.end - s0 } else { s0 - e.start }) - es.frame) / 3) as usize;
            // residues between the stop and the exon's edge at the junction
            let tail = if up { &es.nodes[(k + 1).min(es.nodes.len())..] } else { &es.nodes[..k.min(es.nodes.len())] };
            if real_stop(tail.len(), tail.iter().filter(|&&n| n > 0).count()) { return true; }
        }
    }
    false
}

/// The gap gs..ge (genomic) between exons a and b, less f nt at each end, to align as intron only: when no model
/// node lies between a and b and the gap leaves room for a wall; `None` otherwise (and when f is 0).
pub(crate) fn refine_band_cut(a: &ChainExon, b: &ChainExon, gs: i64, ge: i64, f: i64) -> Option<(i64, i64)> {
    let (first, second) = if a.k1 <= b.k1 { (a, b) } else { (b, a) };
    if f <= 0 || second.k1 - first.k2 - 1 > 0 || ge - gs + 1 <= 2 * f + 200 { return None; }
    Some((gs + f, ge - f))
}

/// The gap gs..ge between exons a and b, less refine_band nt at each end, to align as intron only first, though model nodes
/// are missing: when other modules lie in the gap (sib, their block), so that rebase_tails has already searched from this module
/// to the next. A whole search there tends to fit those nodes with a short stretch that is no exon, and moves the sites to suit it.
fn refine_ends_cut(a: &ChainExon, b: &ChainExon, gs: i64, ge: i64, sib: Option<(i64, i64)>, o: &Opts) -> Option<(i64, i64)> {
    let (f, miss, (x, y)) = (o.refine_band, a.k1.max(b.k1) - a.k2.min(b.k2) - 1, sib?);
    if o.refine_ends < 0 || f <= 0 || miss <= 0 || miss >= o.refine_ends_miss || x <= gs || y >= ge
        || ge - gs + 1 < o.refine_ends_min.max(2 * f + 201) { return None; }
    Some((x.min(gs + f), y.max(ge - f)))
}

fn jx_key(c: &Chain, a: &ChainExon, b: &ChainExon) -> String {
    format!("{}|{}|{}|{}|{}|{}|{}", c.model, c.scaffold, c.strand as char, a.start, a.end, b.start, b.end)
}

/// Refine every junction of the chains, or only those of `subset`. Junctions already
/// in `cache` are not aligned again. Rows go to `out` when given.
#[allow(clippy::too_many_arguments)]
fn refine_all(models: &[Hmm], mid: &HashMap<String, usize>, o: &Opts, cs: &[Chain], genome: &HashMap<String, Vec<u8>>,
              _do_refine: bool, do_pseudo: bool, cache: &mut HashMap<String, JxOut>, out: Option<&mut Out>,
              subset: Option<&[(usize, usize, usize)]>) -> (Refine, Vec<Pseudo>) {
    let mut prm = o.prm;
    prm.stop = o.refine_stop; if !o.refine_fs.is_nan() { prm.fs = o.refine_fs; } prm.xsc = 0.0; prm.null_run = false; prm.min_gap_nt = 0; // annotate
    // stop-free path for splice sites (inserts may not hold stops either)
    let mut bar = prm;
    bar.stop = -1000.0;
    const DIS: [&str; 3] = ["fs", "stop", "noncanonical"];
    // distinct junctions, in order of first appearance
    let pairs = subset.map_or_else(|| chain_junctions(cs), |x| x.to_vec());
    let mut seen: HashMap<String, usize> = HashMap::new();
    let mut uniq: Vec<(usize, usize, usize, String)> = Vec::new();
    let mut which: Vec<Option<usize>> = Vec::with_capacity(pairs.len());
    for &(ci, ia, ib) in &pairs {
        let c = &cs[ci];
        let (a, b) = (&c.ex[ia], &c.ex[ib]);
        if !genome.contains_key(&c.scaffold) || !mid.contains_key(&c.model) { which.push(None); continue; }
        let key = jx_key(c, a, b);
        let n = uniq.len();
        let idx = *seen.entry(key.clone()).or_insert(n);
        if idx == n { uniq.push((ci, ia, ib, key)); }
        which.push(Some(idx));
    }
    let todo: Vec<usize> = (0..uniq.len()).filter(|&i| !cache.contains_key(&uniq[i].3)).collect();
    // the DP grid is nodes x locus length
    let jx_cost = |t: usize| {
        let (ci, ia, ib, _) = &uniq[todo[t]];
        let (a, b) = (&cs[*ci].ex[*ia], &cs[*ci].ex[*ib]);
        (b.k2 - a.k1 + 1).max(1) * (a.end.max(b.end) - a.start.min(b.start) + 1)
    };
    // PROFILE 2026-12-01 (fork only, EXONFILL_PROFILE): per junction: seconds, aligner calls, how it was aligned
    let prof_on = std::env::var_os("EXONFILL_PROFILE").is_some();
    let prof: Vec<std::sync::Mutex<(f64, u32, &'static str)>> = (0..todo.len()).map(|_| std::sync::Mutex::new((0.0, 0, ""))).collect();
    let res: Vec<JxOut> = par_map(todo.len(), o.threads, jx_cost, |t, al| {
        let t_start = std::time::Instant::now();
        let calls = std::cell::Cell::new(0u32);
        let how = std::cell::Cell::new("whole");
        let out = (|| -> JxOut {
        let (ci, ia, ib, _) = &uniq[todo[t]];
        let c = &cs[*ci];
        let (a, b) = (&c.ex[*ia], &c.ex[*ib]);
        let sc = &genome[&c.scaffold];
        if a.src == SRC_LEAD || b.src == SRC_TRAIL { return lead_junction(c, a, b, sc); }
        let hid = mid[&c.model];
        let lo = a.start.min(b.start);
        let hi = a.end.max(b.end);
        let seq = &sc[(lo - 1) as usize..hi as usize];
        // other isoforms' alternatives to a or b in the gap are aligned as intron only
        let (gs, ge) = (a.end.min(b.end) + 1, a.start.max(b.start) - 1);
        let sib = if o.chain.siblings { sibling_mask(cs, *ci, a, b, gs, ge, true) } else { None };
        // alternative exons (mutually exclusive ones, alternative first or last ones) keep the site units of before the
        // half-bit scale: at fly Dscam1 exon 6 and Ostrinia Dscam1 exon 9 the full scale moved a site onto a stronger one
        // that is not used, or dropped the exon, while it moves few introns elsewhere (alt_site_units)
        let alt_units = o.alt_site_units && (super::chain::has_alternative(cs, *ci, a) || super::chain::has_alternative(cs, *ci, b));
        let (prm, bar) = if alt_units { (prm.exonerate_units(), bar.exonerate_units()) } else { (prm, bar) };
        let local = |x: Option<(i64, i64)>| x.map(|(x, y)| (x - lo + 1, y - lo + 1));
        // the whole junction for one intron-only block (the sibling mask, the band or both)
        let solve = |al: &mut Aligner, cut: &[(i64, i64)]| -> JxOut {
            let run = |al: &mut Aligner, p: &Params| { calls.set(calls.get() + 1); junction_multi(al, hid, &models[hid], p, o.keep, seq, c.strand,
                                                              a.k1, a.k2, a.start - lo + 1, a.end - lo + 1, b.k1, b.k2, b.start - lo + 1, b.end - lo + 1, cut) };
            let jx = run(al, &prm);
            // a permissive path with no stop is also the best stop-free one
            let has_stop = jx.status == JxStatus::Ok && jx.res.dis.iter().any(|d| d.kind == DIS_STOP);
            let jb = (o.stop_sites && has_stop).then(|| run(al, &bar)).filter(|b| b.status == JxStatus::Ok);
            let stopfree = jb.as_ref().map_or(f64::NAN, |b| jx.res.free - b.res.free);
            // the stop-free path gives sites and disablements unless avoiding the
            // stops costs at least stop_margin; then the stops are real
            // nor when it trades the stops for more frameshifts
            // nor when a stop lies inside a hit whose residues past it stay on the model
            let in_hit = jb.is_some() && stop_in_hit(al, hid, &models[hid], o.prm.code, c, a, b, &jx, lo, sc);
            let pj = match &jb { Some(b) if stopfree < o.stop_margin && b.res.nfs <= jx.res.nfs && !in_hit => b, _ => &jx };
            // a node-skipping intron over clean in-frame sequence is more likely a divergent
            // stretch of the exon: realign the junction without node-skipping introns
            // hits that abut across skipped nodes leave no room for an intron: the species
            // lacks those nodes, and a skipping intron there cuts the exon (a frameshift may remain)
            let abut = pj.status == JxStatus::Ok && pj.gap < MIN_INTRON as i64 && b.k1 - a.k2 - 1 >= FAKE_CUT_SKIP
                && pj.res.exons.windows(2).any(|w| w[1].nmatch > 0 && w[0].nmatch > 0 && w[1].kf - w[0].kl - 1 >= FAKE_CUT_SKIP);
            let jc = (pj.status == JxStatus::Ok && (abut || fake_cut(o.prm.code, pj))).then(|| {
                let mut p2 = if std::ptr::eq(pj, &jx) { prm } else { bar };
                p2.skip_open = -1.0e6;
                run(al, &p2)
            }).filter(|c| c.status == JxStatus::Ok && (abut || c.res.nfs <= pj.res.nfs) && c.res.nstop <= pj.res.nstop);
            let pj = jc.as_ref().unwrap_or(pj);
            let sites = junction_sites(pj, lo, o.stop_sites);
            let (mut pseudo, mut dis) = (Pseudo::default(), Vec::new());
            if pj.status == JxStatus::Ok {
                pseudo = Pseudo::count(&pj.res);
                dis = pj.res.dis.iter().map(|d| (d.kind as usize, lo - 1 + pj.pos(d.pos), d.n as i64, d.tight)).collect();
            }
            let left = pj.res.exons.windows(2).map(|w| (w[1].kf - w[0].kl - 1).max(0)).sum();
            JxOut { sites, pseudo, status: jx.status.name(), gap: jx.gap, dis, stopfree, left }
        };
        // the junction through the whole intron
        let full = |al: &mut Aligner| -> JxOut {
            // refine_seed: wall off every stretch of the intron with nothing exon-like in it
            if o.refine_seed > 0 && sib.is_none() && ge - gs + 1 >= o.refine_seed {
                let (first, second) = if a.k1 <= b.k1 { (a, b) } else { (b, a) };
                let m = models[hid].m as i64;
                let (mut k1, mut k2) = (first.k2 + 1 - 10, second.k1 - 1 + 10);
                if k2 - k1 < 20 { k1 -= 10; k2 += 10; }
                let (k1, k2) = (k1.clamp(1, m), k2.clamp(1, m));
                let cuts = seed_cut(al, hid, &models[hid], o.prm.code, sc, c.strand == b'+', gs, ge, k1 as usize, k2 as usize,
                                    o.refine_band.max(1), o.refine_seed_pad, o.refine_seed_bits as f32);
                if !cuts.is_empty() {
                    let cuts: Vec<(i64, i64)> = cuts.into_iter().map(|(x, y)| (x - lo + 1, y - lo + 1)).collect();
                    how.set("seeded");
                    let r = solve(al, &cuts);
                    if r.sites.ok { return r; }
                    how.set("seeded, then whole");
                }
            }
            solve(al, local(sib).as_slice())
        };
        // a long intron with no exon missing between a and b: only its ends hold the sites
        let Some(bd) = refine_band_cut(a, b, gs, ge, o.refine_band) else {
            // refine_ends: first only the intron's ends; when they place both sites and leave too few nodes for an exon, that is the junction
            if let Some(bd) = refine_ends_cut(a, b, gs, ge, sib, o) {
                how.set("ends");
                let r = solve(al, local(Some(bd)).as_slice());
                let room = 3 * (a.k1.max(b.k1) - a.k2.min(b.k2) - 1) + o.refine_band_tol.max(0);
                let (don_in, acc_in) = if c.strand == b'+' { (a.end, b.start) } else { (a.start, b.end) };
                let near = r.sites.ok && r.sites.n_inner == 0 && (r.sites.don_g - don_in).abs() <= room && (r.sites.acc_g - acc_in).abs() <= room;
                if near && r.left <= o.refine_ends { return r; }
                how.set("ends, then whole");
            }
            return full(al);
        };
        how.set("band");
        let r = solve(al, local(Some(sib.map_or(bd, |x| (x.0.min(bd.0), x.1.max(bd.1))))).as_slice());
        if o.refine_band_tol >= 0 {
            let (don_in, acc_in) = if c.strand == b'+' { (a.end, b.start) } else { (a.start, b.end) };
            if !r.sites.ok || (r.sites.don_g - don_in).abs() > o.refine_band_tol || (r.sites.acc_g - acc_in).abs() > o.refine_band_tol
                || (o.refine_band_inner && r.sites.n_inner > 0) {
                how.set("band, then whole");
                let w = solve(al, local(sib).as_slice());
                // PROFILE 2026-12-01 (EXONFILL_BANDSTATS): what the whole realignment changed
                if std::env::var_os("EXONFILL_BANDSTATS").is_some() {
                    let same = r.sites.ok == w.sites.ok && r.sites.don_g == w.sites.don_g && r.sites.acc_g == w.sites.acc_g && r.sites.n_inner == w.sites.n_inner
                        && r.sites.phase == w.sites.phase && r.dis.len() == w.dis.len();
                    eprintln!("[bandstats]\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c.gene, ia, ib, (ge - gs + 1).max(0), r.sites.ok as u8,
                              if r.sites.ok { (r.sites.don_g - don_in).abs() } else { -1 }, if r.sites.ok { (r.sites.acc_g - acc_in).abs() } else { -1 },
                              w.sites.ok as u8, w.sites.n_inner, if w.sites.ok { ((w.sites.don_g - don_in).abs()).max((w.sites.acc_g - acc_in).abs()) } else { -1 }, same as u8);
                    if !same { eprintln!("[bandinner]\t{}\t{}\t{}\t{}\t{}\t{}", c.gene, c.scaffold, c.strand as char, w.sites.don_g, w.sites.acc_g,
                                         w.sites.inner.iter().map(|x| format!("{}-{}", x.0, x.1)).collect::<Vec<_>>().join(";")); }
                }
                return w;
            }
        }
        r
        })();
        if prof_on { *prof[t].lock().unwrap() = (t_start.elapsed().as_secs_f64(), calls.get(), how.get()); }
        out
    });
    if prof_on && !todo.is_empty() {
        let rows: Vec<(f64, u32, &str, usize)> = prof.iter().enumerate().map(|(t, m)| { let x = *m.lock().unwrap(); (x.0, x.1, x.2, t) }).collect();
        let tot: f64 = rows.iter().map(|x| x.0).sum();
        let gap_of = |t: usize| { let (ci, ia, ib, _) = &uniq[todo[t]]; let (a, b) = (&cs[*ci].ex[*ia], &cs[*ci].ex[*ib]); (a.start.max(b.start) - a.end.min(b.end) - 1).max(0) };
        let nodes_of = |t: usize| { let (ci, ia, ib, _) = &uniq[todo[t]]; let (a, b) = (&cs[*ci].ex[*ia], &cs[*ci].ex[*ib]); b.k2 - a.k1 + 1 };
        eprintln!("[exonfill-prof] refine: {} junctions aligned, {:.1} CPU-s; aligner calls {}", rows.len(), tot, rows.iter().map(|x| x.1 as u64).sum::<u64>());
        for how in ["whole", "band", "band, then whole", "seeded", "seeded, then whole", "ends", "ends, then whole"] {
            let v: Vec<&(f64, u32, &str, usize)> = rows.iter().filter(|x| x.2 == how).collect();
            eprintln!("[exonfill-prof]   {:18} {:>6} junctions {:>8.1} CPU-s", how, v.len(), v.iter().map(|x| x.0).sum::<f64>());
        }
        for (lo, hi) in [(0i64, 100i64), (100, 1000), (1000, 5000), (5000, 20000), (20000, 100000), (100000, i64::MAX)] {
            let v: Vec<&(f64, u32, &str, usize)> = rows.iter().filter(|x| { let g = gap_of(x.3); g >= lo && g < hi }).collect();
            eprintln!("[exonfill-prof]   intron {:>6}-{:<10} {:>6} junctions {:>8.1} CPU-s (calls {})", lo, if hi == i64::MAX { "".to_string() } else { hi.to_string() }, v.len(), v.iter().map(|x| x.0).sum::<f64>(), v.iter().map(|x| x.1 as u64).sum::<u64>());
        }
        let mut top: Vec<&(f64, u32, &str, usize)> = rows.iter().collect();
        top.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        for x in top.iter().take(8) {
            let (ci, ia, ib, _) = &uniq[todo[x.3]];
            eprintln!("[exonfill-prof]   slowest: {} {}-{} intron {} nt, nodes {}, {:.2}s, {} calls, {}", cs[*ci].gene, ia, ib, gap_of(x.3), nodes_of(x.3), x.0, x.1, x.2);
        }
    }
    for (t, r) in todo.iter().zip(res) { cache.insert(uniq[*t].3.clone(), r); }
    let mut rf = Refine::new(cs);
    let mut ps = vec![Pseudo::default(); cs.len()];
    for (n, &(ci, ia, ib)) in pairs.iter().enumerate() {
        let Some(idx) = which[n] else { continue };
        let r = &cache[&uniq[idx].3];
        rf.add(ci, ia, ib, &r.sites);
        ps[ci].merge(&r.pseudo);
    }
    if o.ends && subset.is_none() {
        rf.extend_ends(o.prm.code, cs, genome, |c| mid.get(&c.model).map(|&h| models[h].m));
    }
    let Some(out) = out else { return (rf, ps) };
    let mut written = vec![false; uniq.len()];
    for (n, &(ci, ia, ib)) in pairs.iter().enumerate() {
        let Some(idx) = which[n] else { continue };
        let (c, r) = (&cs[ci], &cache[&uniq[idx].3]);
        // every chain with the junction lists its disablements
        if do_pseudo {
            for &(kind, pos, len, tight) in &r.dis {
                let _ = writeln!(out.buf("disablements"), "{}\t{}\t{}\tx{}\t{}\t{}\t{}\t{}", c.gene, c.scaffold, c.strand as char, idx,
                                 DIS[kind], pos, len, tight as i32);
            }
        }
        if written[idx] { continue; }
        written[idx] = true;
        let _ = write!(out.buf("junctions"), "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tx{}\n", c.gene, c.scaffold, c.strand as char, ia, ib,
                       r.status, r.gap, r.sites.n_inner, String::from_utf8_lossy(&r.sites.acc_site),
                       String::from_utf8_lossy(&r.sites.don_site), r.sites.phase, idx);
        if o.stop_sites && !r.stopfree.is_nan() {
            let _ = writeln!(out.buf("stopfree"), "{}\t{}\t{}\tx{}\t{:.2}", c.gene, c.scaffold, c.strand as char, idx, r.stopfree);
        }
    }
    if do_pseudo {
        for (i, c) in cs.iter().enumerate() {
            if c.ex.len() > 1 { let s = ps[i].row(c, o.min_strict); out.buf("pseudo").push_str(&s); }
        }
    }
    (rf, ps)
}

/// One isoform chain per mutually exclusive alternative of an internal exon of
/// a base chain (not an IMX row, which shares its base's alternatives): the
/// chain with that exon swapped. Each exon trio is searched once; an
/// alternative already on some chain is not one.
/// alt_refined: length ratio a hit needs to be refined at all
const ALT_LOOSE_SIZE: f64 = 0.5;

/// alt_refined: an alternative chain stays when its refined alternative exon holds no
/// in-frame stop and it and the refined exon it replaces meet alt_size and
/// alt_nodes_large (residues and node ranges from the score stage). Returns a keep
/// flag per chain and a line per chain dropped for a stop (alt_scores).
fn alt_keep(cs: &[Chain], es: &[Vec<ExonScore>], o: &Opts) -> (Vec<bool>, String) {
    let mut log = String::new();
    let idx: HashMap<&str, usize> = cs.iter().enumerate().map(|(i, c)| (c.gene.as_str(), i)).collect();
    let nodes = |x: &ExonScore| {
        let v: Vec<u32> = x.nodes.iter().copied().filter(|&n| n > 0).collect();
        (!v.is_empty()).then(|| (*v.iter().min().unwrap() as i64, *v.iter().max().unwrap() as i64))
    };
    let keep = cs.iter().enumerate().map(|(i, c)| {
        let Some(tag) = &c.alt_of else { return true };
        let Some((par, span)) = tag.rsplit_once(':') else { return true };
        let Some((xs, xe)) = span.split_once('-').and_then(|(a, b)| Some((a.parse::<i64>().ok()?, b.parse::<i64>().ok()?))) else { return true };
        let (Some(&pi), Some(j)) = (idx.get(par), c.ex.iter().position(|e| e.src == SRC_ALT)) else { return true };
        let Some(k) = cs[pi].ex.iter().position(|e| e.start <= xe && xs <= e.end) else { return true };
        let (a, x) = (&es[i][j], &es[pi][k]);
        if !a.stops.is_empty() {
            let e = c.ex[j];
            let _ = writeln!(log, "{}\t{}\t{}\t{xs}\t{xe}\t{}\t{}\t{}\trefined_stop", c.gene, c.scaffold, c.strand as char, e.start, e.end, a.stops.len());
            return false;
        }
        let (Some((a1, a2)), Some((x1, x2))) = (nodes(a), nodes(x)) else { return false };
        let ratio = a.aa.min(x.aa) as f64 / a.aa.max(x.aa).max(1) as f64;
        let ov = (a2.min(x2) - a1.max(x1) + 1).max(0) as f64;
        let larger = ((a2 - a1).max(x2 - x1) + 1) as f64;
        ratio >= o.alt_size && ov >= o.alt_nodes_large * larger
    }).collect();
    (keep, log)
}

/// Adds the alternative chains; returns the stop gate's log (alt_scores).
fn add_alternatives(cs: &mut Vec<Chain>, models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts) -> String {
    let mut todo: Vec<(usize, usize)> = Vec::new();
    // rows of one array share exons: an exon is searched for once for all of them
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut at: HashMap<(usize, &str, u8, [i64; 4]), usize> = HashMap::new();
    for (ci, c) in cs.iter().enumerate() {
        if c.passive || c.imx || c.alt_of.is_some() || !genome.contains_key(&c.scaffold) { continue; }
        let Some(&hid) = mid.get(&c.model) else { continue };
        for j in 1..c.ex.len().saturating_sub(1) {
            let x = &c.ex[j];
            let g = *at.entry((hid, &c.scaffold, c.strand, [x.start, x.end, x.k1, x.k2])).or_insert_with(|| { groups.push(Vec::new()); groups.len() - 1 });
            groups[g].push(todo.len());
            todo.push((ci, j));
        }
    }
    drop(at);
    let trio_cost = |t: usize| {
        let (ci, j) = todo[t];
        let (p, n) = (&cs[ci].ex[j - 1], &cs[ci].ex[j + 1]);
        p.end.max(n.end) - p.start.min(n.start) + 1
    };
    let done: Vec<Vec<(Vec<ChainExon>, String)>> = par_map(groups.len(), o.threads, |g| groups[g].iter().map(|&t| trio_cost(t)).max().unwrap_or(0), |g, al| {
        // with the refined test the hit only passes a loose gate here
        let (size, large) = if o.alt_refined { (ALT_LOOSE_SIZE, 0.0) } else { (o.alt_size, o.alt_nodes_large) };
        let rows: Vec<AltRow> = groups[g].iter().map(|&t| {
            let (ci, j) = todo[t];
            let c = &cs[ci];
            // other modules in either intron (siblings sharing p cover n, siblings sharing n cover p) end its scan
            let (p, x, n) = (&c.ex[j - 1], &c.ex[j], &c.ex[j + 1]);
            let gap = |u: &ChainExon, v: &ChainExon| (u.end.min(v.end) + 1, u.start.max(v.start) - 1);
            let stop = if o.chain.siblings {
                let ((ps, pe), (ns, ne)) = (gap(p, x), gap(x, n));
                [module_block(cs, ci, p, ps, pe, |y| y.k2 >= n.k1), module_block(cs, ci, n, ns, ne, |y| y.k1 <= p.k2)]
            } else { [None, None] };
            alt_row(c, j, stop)
        }).collect();
        let (ci, j) = todo[groups[g][0]];
        let c = &cs[ci];
        let hid = mid[&c.model];
        alternatives(al, hid, &models[hid], o.prm.code, &c.ex[j], c.strand, &rows, &genome[&c.scaffold], size, large,
                     o.alt_score_ratio as f32, o.alt_min_exon_bits as f32)
    });
    let mut found: Vec<(Vec<ChainExon>, String)> = vec![Default::default(); todo.len()];
    for (g, res) in groups.iter().zip(done) {
        for (&t, r) in g.iter().zip(res) { found[t] = r; }
    }
    let mut log = String::from("# gene scaffold strand exon_start exon_end start end stops bits exon_bits ratio kept (hits; refined exons dropped for stops are listed as refined_stop)\n");
    let mut taken: HashMap<(String, u8), Vec<(i64, i64)>> = HashMap::new();
    for c in cs.iter().filter(|c| !c.passive) {
        let v = taken.entry((c.scaffold.clone(), c.strand)).or_default();
        v.extend(c.ex.iter().map(|e| (e.start, e.end)));
    }
    let mut new: Vec<Chain> = Vec::new();
    let mut count: HashMap<usize, usize> = HashMap::new();
    for ((ci, j), (alts, lines)) in todo.iter().zip(found) {
        log.push_str(&lines);
        for e in alts {
            let v = taken.entry((cs[*ci].scaffold.clone(), cs[*ci].strand)).or_default();
            if v.iter().any(|&(a, b)| e.start <= b && a <= e.end) { continue; }
            v.push((e.start, e.end));
            let c = &cs[*ci];
            let n = count.entry(*ci).or_default();
            *n += 1;
            let mut alt = c.clone();
            alt.gene = format!("{}~m{}", c.gene, n);
            alt.alt_of = Some(format!("{}:{}-{}", c.gene, c.ex[*j].start, c.ex[*j].end));
            alt.rebased = None;
            alt.ex[*j] = e;
            // An N-terminal row's recovered start pieces belong to the exon being
            // replaced, not to its alternative, which starts the row itself.
            if c.flank_only && c.ex[..*j].iter().all(|x| x.src != SRC_INPUT) {
                alt.ex.drain(..*j);
            }
            new.push(alt);
        }
    }
    cs.extend(new);
    log
}

/// Where the genome comes from: a FASTA path (plain or .gz), or sequences by name.
pub enum GenomeSrc {
    Path(String),
    Seqs(HashMap<String, Vec<u8>>),
}

pub fn run(models_path: &str, chains_path: &str, genome_src: GenomeSrc, prefix: &str, o: &mut Opts, stages: &str) -> Result<(), String> {
    let mut cs = read_chains(chains_path)?;
    let (models, genome) = std::thread::scope(|sc| {
        let m = sc.spawn(|| read_hmms(models_path, o.threads));
        let g = match genome_src {
            GenomeSrc::Path(p) => load_genome(&p, &cs),
            GenomeSrc::Seqs(g) => Ok(g),
        };
        (m.join().expect("model reader panicked"), g)
    });
    let (models, genome) = (models?, genome?);
    let mut mid: HashMap<String, usize> = HashMap::new();
    for (i, h) in models.iter().enumerate() { mid.entry(h.name.clone()).or_insert(i); }
    let (do_fill, do_refine, do_pseudo) = (stages.contains("fill"), stages.contains("refine"), stages.contains("pseudo"));
    let do_score = stages.contains("score");
    let do_splice = do_fill && o.splice;
    let mut out = Out { files: HashMap::new() };
    if do_fill { out.buf("windows"); out.buf("segments"); }
    if do_splice { out.buf("fills"); out.buf("exons"); }
    if do_fill { out.buf("dropped"); }
    if do_refine || do_pseudo { out.buf("junctions"); }
    if do_refine { out.buf("refined"); }
    if do_pseudo { out.buf("disablements"); out.buf("pseudo"); }
    if do_score { out.buf("exonscores"); }

    // EXONFILL_TIMES set: each stage's wall time to stderr (prototype instrumentation)
    let tm = std::env::var_os("EXONFILL_TIMES").is_some();
    let mut t0 = std::time::Instant::now();
    let mut lap = |name: &str| { if tm { eprintln!("[exonfill-time] {name}: {:.2}s", t0.elapsed().as_secs_f64()); } t0 = std::time::Instant::now(); };
    let mut cache: HashMap<String, JxOut> = HashMap::new();
    // frame_rescue: exons the rescue added (row, start, end): the gates leave them alone
    let mut rescued: HashSet<(String, i64, i64)> = HashSet::new();
    // rows the rescue already judged (the second pass takes only rows new since the first)
    let mut rescue_seen: HashSet<String> = HashSet::new();
    if do_fill || do_refine {
        let (t, log) = learn_sites(&cs, &models, &mid, &genome, o);
        o.prm.acc = t;
        out.buf("acceptor").push_str(&log);
    }
    cs.retain(|c| !c.learn);
    lap("learn_sites");
    let o: &Opts = o;
    if do_fill {
        let s = cut_read_through(&mut cs, &models, &mid, &genome, o);
        out.buf("cut").push_str("# model scaffold strand start end intron_start intron_end score free nodes_first nodes_second rows kept\n");
        out.buf("cut").push_str(&s);
    }
    lap("cut_read_through");
    if do_fill {
        let (s, probe_log) = rebase_tails(&mut cs, &models, &mid, &genome, o);
        out.buf("rebase").push_str("# row owner scaffold strand lo hi tail found replaced copies(start-end:k1-k2:margin)\n");
        out.buf("rebase").push_str(&s);
        if o.tail_search { out.buf("tailprobe").push_str(&probe_log); }
    }
    lap("rebase_tails");
    if do_fill {
        // a chain that gains exons is searched again: its gaps, or past the end that grew
        let (mut base, mut only): (usize, Option<HashSet<(usize, u8)>>) = (0, None);
        let mut newg: Option<HashSet<(usize, i64, i64)>> = None;
        let orf_cache = o.cache.then(OrfCache::default);
        // gap junctions by what fixes them, each aligned once by the first window that needs it, kept across rounds
        let mut fills: HashMap<FillKey, std::sync::OnceLock<Junction>> = HashMap::new();
        for _round in 0..=o.flank_rounds {
            let wins = chain_windows(&cs, &genome, &o.chain, only.as_ref(), newg.as_ref());
            if wins.is_empty() { break; }
            lap("round: chain_windows");
            let shared = if o.cache { overlapping_windows(&wins, &cs) } else { Vec::new() };
            if o.cache && do_splice {
                for w in &wins {
                    let c = &cs[w.ci];
                    if w.kind == GAP && w.ge - w.gs >= 30 && mid.contains_key(&c.model) {
                        fills.entry(fill_key(c, &c.ex[w.ia], &c.ex[w.ib.unwrap()], w.mask)).or_default();
                    }
                }
            }
            let fr = &fills;
            if tm { eprintln!("[exonfill-time]   windows {} (gap {}), ORF-cache windows {}, junction keys {} ({} aligned already)", wins.len(),
                              wins.iter().filter(|w| w.kind == GAP).count(), shared.iter().filter(|&&x| x).count(), fr.len(),
                              fr.values().filter(|c| c.get().is_some()).count()); }
            lap("round: overlap marks + junction keys");
            let win_cost = |i: usize| (wins[i].k2 - wins[i].k1 + 1).max(1) * (wins[i].ge - wins[i].gs + 1);
            let outs: Vec<WinOut> = par_map(wins.len(), o.threads, win_cost, |i, al| {
                let mut wo = WinOut::default();
                let w = &wins[i];
                let c = &cs[w.ci];
                let Some(&hid) = mid.get(&c.model) else { return wo };
                let hmm = &models[hid];
                if w.ge - w.gs < 30 { return wo; }
                let sc = &genome[&c.scaffold];
                let wl = w.ge - w.gs + 1;
                let mut k1 = 1.max(w.k1);
                let mut k2 = (hmm.m as i64).min(w.k2);
                if k2 < k1 { k1 = 1.max((hmm.m as i64).min(k1)); k2 = k1; }
                let id = format!("w{}", base + i);
                let lead = format!("{}\t{}\t{}", c.gene, c.scaffold, c.strand as char);
                let _ = writeln!(wo.windows, "{id}\t{}\t{}\t{}\t{}\t{}\t{k1}\t{k2}\t{}\t{}", KIND_NAME[w.kind as usize], c.gene, c.model,
                                 c.scaffold, c.strand as char, w.gs, w.ge);
                let e = &c.ex[w.ia];
                let (alo, ahi) = if w.kind == GAP { (1, wl) } else if w.ge < e.start { (0, wl) } else { (1, 0) };
                // a gap part that belongs to other isoforms reads as N
                let seg: Vec<u8> = masked(&sc[(w.gs - 1) as usize..w.ge as usize], w.gs, w.mask);
                let mut kept: Vec<ChainExon> = Vec::new();
                // before the row's first exon: does that exon read back to a start codon of its own
                let plus = c.strand == b'+';
                let before = w.kind != GAP && (if plus { w.ge < e.start } else { w.gs > e.end });
                let start = before && lead_start_reach(e.k1 - 1)
                    .is_some_and(|reach| start_upstream(o.prm.code, sc, plus, if plus { e.start } else { e.end }, reach).is_some());
                // the gap's two exons aligned to each other: the exons between them, and whether they join on their own
                let tf0 = std::time::Instant::now();
                let joined = do_splice && w.kind == GAP && {
                    let jid = format!("j{}", base + i);
                    let (a, b) = (c.ex[w.ia], c.ex[w.ib.unwrap()]);
                    // the first window to need this junction aligns it; the others wait for it and read it
                    let pj = if o.cache {
                        fr.get(&fill_key(c, &a, &b, w.mask)).map(|cell| cell.get_or_init(|| {
                            let mut j = fill_junction(al, hid, hmm, o, c, &a, &b, sc, w.mask);
                            if j.status != JxStatus::Ok { j.s = Vec::new(); } // only Ok paths read the sequence
                            j
                        }))
                    } else { None };
                    fill_gap(al, hid, hmm, o, c, &a, &b, sc, w.mask, &jid, w.ci, &mut wo, pj)
                };
                wo.t_fill = tf0.elapsed().as_secs_f64();
                let to0 = std::time::Instant::now();
                let oc = if shared.get(i).copied().unwrap_or(false) { orf_cache.as_ref() } else { None };
                orf_window(al, hid, hmm, o.prm.code, &o.orf, &id, &lead, w.gs - 1, c.strand, k1, k2, alo, ahi, &seg, start, joined, &mut wo.segments, &mut kept, oc);
                wo.t_orf = to0.elapsed().as_secs_f64(); wo.kind = w.kind; wo.wlen = w.ge - w.gs + 1;
                for k in kept {
                    wo.pend.push((w.ci, k, w.kind));
                    for &c2 in &w.also { wo.pend.push((c2, k, w.kind)); }
                }
                wo
            });
            lap("round: window search");
            if let (true, Some(c)) = (tm, orf_cache.as_ref()) { eprintln!("[exonfill-time]   ORF cache hits {} misses {}", c.hits(), c.misses()); }
            if std::env::var_os("EXONFILL_PROFILE").is_some() {
                for (kind, name) in [(GAP, "gap"), (1u8, "lead"), (2u8, "trail")] {
                    let v: Vec<&WinOut> = outs.iter().filter(|w| w.kind == kind && w.wlen > 0).collect();
                    eprintln!("[exonfill-prof] window search {:5}: {:>5} windows, spliced fill {:>7.1} CPU-s, ORF search {:>7.1} CPU-s, window nt median {}",
                              name, v.len(), v.iter().map(|w| w.t_fill).sum::<f64>(), v.iter().map(|w| w.t_orf).sum::<f64>(),
                              { let mut l: Vec<i64> = v.iter().map(|w| w.wlen).collect(); l.sort(); l.get(l.len() / 2).copied().unwrap_or(0) });
                }
                let mut top: Vec<&WinOut> = outs.iter().collect();
                top.sort_by(|a, b| (b.t_fill + b.t_orf).partial_cmp(&(a.t_fill + a.t_orf)).unwrap());
                for w in top.iter().take(5) { eprintln!("[exonfill-prof]   slowest window: {} kind {} {} nt, fill {:.2}s, ORF {:.2}s", w.windows.split('\t').nth(2).unwrap_or(""), w.kind, w.wlen, w.t_fill, w.t_orf); }
            }
            let mut pend: Vec<(usize, ChainExon, u8)> = Vec::new();
            for wo in outs {
                out.buf("windows").push_str(&wo.windows);
                out.buf("segments").push_str(&wo.segments);
                if do_splice { out.buf("fills").push_str(&wo.fills); out.buf("exons").push_str(&wo.exons); }
                pend.extend(wo.pend);
            }
            let mut grew: HashSet<(usize, u8)> = HashSet::new();
            let mut new_gaps: HashSet<(usize, i64, i64)> = HashSet::new();
            for pass in 0..2 {
                for (ci, e, kind) in &pend {
                    if (e.src == SRC_SPLICE) == (pass == 0) && add_exon(&mut cs[*ci], e) {
                        grew.insert((*ci, *kind));
                        // an exon found past a row end leaves a gap behind it: search the row's gaps too
                        if o.end_gap && *kind != GAP { new_gaps.insert((*ci, e.start, e.end)); }
                    }
                }
            }
            base += wins.len();
            if grew.is_empty() { break; }
            only = Some(grew);
            newg = Some(new_gaps);
        }
        lap("round tail");
        // before copy_to_flank_rows, so a start row takes its own copy rather than its sibling's exon
        if o.sibfill {
            let s = sibling_fill(&mut cs, &genome, o);
            out.buf("sibfill").push_str("# row scaffold strand gap_lo gap_hi nodes sibling sibling_exon found(start-end:k1-k2:margin)\n");
            out.buf("sibfill").push_str(&s);
            let s = nearest_copies(&mut cs, o.alt_size);
            out.buf("nearest").push_str("# row scaffold strand replaced(start-end:k1-k2) by(start-end:k1-k2) sibling own_side_nt_before own_side_nt_after\n");
            out.buf("nearest").push_str(&s);
        }
        copy_to_flank_rows(&mut cs);
        if do_refine && o.frame_rescue {
            let fc = if o.rescue_fill { fill_cands(&mut out) } else { HashMap::new() };
            let s = frame_rescue(&mut cs, &models, &mid, &genome, o, &mut cache, &mut rescued, &mut rescue_seen, &fc);
            out.buf("rescue").push_str("# row scaffold strand junction(i-j) intron candidates clean chosen(start-end:nt) score reversed margin verdict\n");
            out.buf("rescue").push_str(&s);
        }
        lap("sibling_fill + nearest + copy_to_flank");
    }
    // pieces each row's runs hold; a run that loses one goes whole
    let runs: Vec<usize> = cs.iter().map(|c| c.ex.iter().filter(|e| e.run).count()).collect();
    if do_fill && do_refine && o.min_rev.is_finite() {
        // drop internal recovered exons that fit their chain, at refined
        // boundaries, no better than reversed; then refine the new junctions
        let (rf0, _) = refine_all(&models, &mid, o, &cs, &genome, true, false, &mut cache, None, None);
        let test = |i: usize, j: usize| {
            let c = &cs[i];
            j > 0 && j + 1 < c.ex.len() && c.ex[j].src != SRC_INPUT && c.ex[j].src != SRC_CUT && !rescued.contains(&(c.gene.clone(), c.ex[j].start, c.ex[j].end))
        };
        let gated = score_chains(cs.len(), o.threads, o.prm.code, false, false, &models, |_| 0, |i| {
            let c = &cs[i];
            if !(0..c.ex.len()).any(|j| test(i, j)) { return None; }
            let (&hid, sc) = (mid.get(&c.model)?, genome.get(&c.scaffold)?);
            Some((hid, c, (0..c.ex.len()).map(|j| rf0.span(c, i, j)).collect(), sc))
        }, test);
        let d = out.buf("dropped");
        for (c, v) in cs.iter_mut().zip(&gated) {
            if v.is_empty() { continue; }
            let mut j = 0;
            c.ex.retain(|e| {
                let r = v[j].rev;
                j += 1;
                let drop = !keep_against_reversal(r, o.min_rev);
                if drop {
                    let _ = writeln!(d, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}", c.gene, c.scaffold, c.strand as char, e.start, e.end,
                                     e.k1, e.k2, SRC_NAME[e.src as usize], r);
                }
                !drop
            });
        }
    }
    lap("reversal gate");
    if do_fill && do_refine {
        // a weak ORF piece next to an exon in another frame is intron read as exon: the junction
        // comes out a strict frameshift where the gene has a splice site. The piece goes, as
        // does a last ORF piece the search read on past the gene's stop codon.
        refine_all(&models, &mid, o, &cs, &genome, true, false, &mut cache, None, None);
        let d = out.buf("dropped");
        for (c, &held) in cs.iter_mut().zip(&runs) {
            let n = c.ex.len();
            let whole = c.ex.iter().filter(|e| e.run).count() == held;
            let fs = |a: &ChainExon, b: &ChainExon| cache.get(&jx_key(c, a, b))
                .is_some_and(|r| r.dis.iter().any(|x| x.0 == DIS_FS as usize && x.3));
            // spliced or one exon with its neighbour, nothing disabling on the way
            let clean = |a: &ChainExon, b: &ChainExon| cache.get(&jx_key(c, a, b)).is_some_and(|r| {
                r.dis.is_empty() && (r.sites.joined || (r.sites.ok && r.sites.acc_site == *b"AG" && (r.sites.don_site == *b"GT" || r.sites.don_site == *b"GC")))
            });
            // a piece that owes its intron is charged what the spliced search asks for the one to the next exon
            let pays = |j: usize| {
                let e = &c.ex[j];
                let Some(sq) = genome.get(&c.scaffold).filter(|_| e.owes && j + 1 < n) else { return true };
                let s = cache.get(&jx_key(c, e, &c.ex[j + 1])).map(|r| r.sites.clone()).unwrap_or_default();
                if s.joined { return true; }
                let (ss5, ss3) = if s.ok { site_scores(sq, c.strand == b'+', s.don_g, s.acc_g, &o.prm.acc) } else { (0.0, 0.0) };
                pays_intron(e.bits, intron_charge(&o.prm, ss5, ss3, s.don_site, s.acc_site))
            };
            // the last piece that does not pay goes, with the pieces found from it
            let unpaid = (0..n).rev().find(|&j| !pays(j));
            let orphan = |j: usize| unpaid.is_some_and(|u| j <= u) && c.ex[j].src != SRC_INPUT && c.ex[j].src != SRC_CUT && !rescued.contains(&(c.gene.clone(), c.ex[j].start, c.ex[j].end));
            // one piece of a row's run that fails takes the run with it
            let run_gone = (0..n).any(|j| {
                let e = &c.ex[j];
                e.run && (orphan(j) || !keep_run_piece((j == 0 || clean(&c.ex[j - 1], e)) && (j + 1 == n || clean(e, &c.ex[j + 1])), whole))
            });
            let read_past = |a: &ChainExon, b: &ChainExon| cache.get(&jx_key(c, a, b)).is_some_and(stop_only);
            let row_nt: i64 = c.ex.iter().map(|e| e.end - e.start + 1).sum();
            let stop_gone = n > 1 && c.ex[n - 1].src == SRC_ORF && read_past(&c.ex[n - 2], &c.ex[n - 1])
                && past_stop(c.ex[n - 1].end - c.ex[n - 1].start + 1, row_nt);
            let gone: Vec<bool> = (0..n).map(|j| {
                let e = &c.ex[j];
                orphan(j) || (e.run && run_gone) || (j + 1 == n && stop_gone)
                    || (o.orf_fs_bits > 0.0 && e.src == SRC_ORF && !keep_at_frameshift(e.bits, o.orf_fs_bits)
                        && ((j > 0 && fs(&c.ex[j - 1], e)) || (j + 1 < n && fs(e, &c.ex[j + 1]))))
            }).collect();
            if !gone.contains(&true) { continue; }
            for (j, e) in c.ex.iter().enumerate().filter(|x| gone[x.0]) {
                let why = if orphan(j) { "intron" } else if e.run && run_gone { "run" } else if j + 1 == n && stop_gone { "stop" } else { "fs" };
                let _ = writeln!(d, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}", c.gene, c.scaffold, c.strand as char, e.start, e.end, e.k1, e.k2, why, e.bits);
            }
            let mut j = 0;
            c.ex.retain(|_| { j += 1; !gone[j - 1] });
        }
    }
    lap("frameshift/run gate");
    if do_fill && do_refine && o.split_fs {
        // a recovered exon whose junction path crosses a frameshift inside it holds two reading
        // frames; as one exon its second part is translated off frame. It becomes two exons there.
        let (rf1, _) = refine_all(&models, &mid, o, &cs, &genome, true, false, &mut cache, None, None);
        for i in 0..cs.len() {
            let c = &cs[i];
            let (n, plus) = (c.ex.len(), c.strand == b'+');
            let Some(m) = mid.get(&c.model).map(|&h| models[h].m as i64) else { continue };
            let mut ex: Vec<ChainExon> = Vec::with_capacity(n);
            for j in 0..n {
                let e = c.ex[j];
                if e.src != SRC_ORF && e.src != SRC_SPLICE { ex.push(e); continue; }
                let (s, t) = rf1.span(c, i, j);
                let (lo, hi) = (s.min(e.start), t.max(e.end));
                // frameshifts of the junctions either side, as offsets of the first base skipped and the base after
                let mut cuts: Vec<(i64, i64)> = Vec::new();
                for (a, b) in [(j.wrapping_sub(1), j), (j, j + 1)] {
                    if a >= n || b >= n { continue; }
                    let Some(r) = cache.get(&jx_key(c, &c.ex[a], &c.ex[b])) else { continue };
                    cuts.extend(r.dis.iter().filter(|x| x.0 == DIS_FS as usize && x.1 >= lo && x.1 <= hi)
                        .map(|x| if plus { (x.1 - lo, x.1 - lo + x.2) } else { (hi - x.1, hi - x.1 + x.2) }));
                }
                cuts.sort();
                cuts.dedup();
                // parts in coding order, as offsets from the exon's first base; a part under SPLIT_NT stays with its neighbour
                let len = hi - lo + 1;
                let (mut parts, mut from) = (Vec::new(), 0i64);
                for &(a, b) in &cuts {
                    if a - from >= SPLIT_NT && len - b >= SPLIT_NT { parts.push((from, a - 1)); from = b; }
                }
                if parts.is_empty() { ex.push(e); continue; }
                parts.push((from, len - 1));
                let mut k = e.k1;
                for (p, &(a, b)) in parts.iter().enumerate() {
                    let (gs, ge) = if plus { (lo + a, lo + b) } else { (hi - b, hi - a) };
                    let k2 = if p + 1 == parts.len() { (k + (b - a + 1) / 3 - 1).max(e.k2) } else { k + (b - a + 1) / 3 - 1 };
                    // a part after a frameshift starts on a codon
                    let codon = if p == 0 { e.codon } else if plus { gs } else { ge };
                    ex.push(ChainExon { start: gs, end: ge, k1: k.min(m), k2: k2.min(m).max(k.min(m)), codon, ..e });
                    k = k2 + 1;
                }
            }
            if ex.len() != n { cs[i].ex = ex; }
        }
    }
    lap("split_fs");
    if do_fill && o.module {
        let s = add_alternatives(&mut cs, &models, &mid, &genome, o);
        out.buf("alt_scores").push_str(&s);
        if do_refine && o.frame_rescue {
            // the alternative rows are new: rescue them too (rows already clean are skipped)
            let fc = if o.rescue_fill { fill_cands(&mut out) } else { HashMap::new() };
            let s = frame_rescue(&mut cs, &models, &mid, &genome, o, &mut cache, &mut rescued, &mut rescue_seen, &fc);
            out.buf("rescue").push_str(&s.lines().filter(|l| !l.is_empty()).map(|l| format!("{l}\tafter alternatives\n")).collect::<String>());
        }
    }
    lap("add_alternatives");
    let (mut starts, mut stops): (HashMap<String, i64>, HashMap<String, i64>) = (HashMap::new(), HashMap::new());
    if do_refine && o.lead {
        // the refined first exons say which rows open on an acceptor; their junctions stay cached
        let (r, _) = refine_all(&models, &mid, o, &cs, &genome, true, false, &mut cache, None, None);
        let refs = super::ref_lead::read_refs(&format!("{chains_path}.refs"));
        let (s, at, to) = add_lead_exons(&mut cs, &r, &genome, o.prm.code, &o.prm.acc, &refs, &mid.iter().map(|(k, &h)| (k.clone(), models[h].m)).collect(), o.threads);
        out.buf("lead").push_str("# gene scaffold strand start end donor acceptor intron margin(references) bits identity\n");
        (starts, stops) = (at, to);
        out.buf("lead").push_str(&s);
    }
    lap("lead exons");
    let (mut rf, ps) = if do_refine || do_pseudo {
        let (mut r, p) = refine_all(&models, &mid, o, &cs, &genome, do_refine, do_pseudo, &mut cache, Some(&mut out), None);
        // starts the references chose inside a first exon
        for (i, c) in cs.iter().enumerate() { if let Some(&g) = starts.get(&c.gene) { r.ex[i][0].start_g = g; } }
        for (i, c) in cs.iter().enumerate() { if let (Some(&g), Some(e)) = (stops.get(&c.gene), r.ex[i].last_mut()) { e.stop_g = g; } }
        (Some(r), Some(p))
    } else { (None, None) };
    lap("final refine + pseudo");
    if let (true, true, Some(r)) = (do_refine, o.join, rf.as_mut()) {
        let s = r.apply_joins(&mut cs, &genome);
        out.buf("joins").push_str(&s);
    }
    let mut ps = ps;
    lap("joins");
    let mut es: Option<Vec<Vec<ExonScore>>> = do_score.then(|| {
        let rf = if do_refine { rf.as_ref() } else { None };
        score_chains(cs.len(), o.threads, o.prm.code, true, o.score_full, &models, |i| cs[i].ex.len(), |i| {
            let c = &cs[i];
            let (&hid, sc) = (mid.get(&c.model)?, genome.get(&c.scaffold)?);
            let spans = (0..c.ex.len())
                .map(|j| match rf { Some(r) => r.span(c, i, j), None => (c.ex[j].start, c.ex[j].end) })
                .collect();
            (!c.ex.is_empty()).then_some((hid, c, spans, sc))
        }, |_, _| o.score_full)
    });
    lap("score");
    // alternatives judged on their refined exons: failing chains go before anything is written
    if let (true, Some(v)) = (o.module && o.alt_refined, es.as_ref()) {
        let (keep, log) = alt_keep(&cs, v, o);
        out.buf("alt_scores").push_str(&log);
        if keep.iter().any(|&k| !k) {
            let mut it = keep.iter();
            cs.retain(|_| *it.next().unwrap());
            if let Some(r) = rf.as_mut() {
                let mut it = keep.iter();
                r.ex.retain(|_| *it.next().unwrap());
                let mut it = keep.iter();
                r.join.retain(|_| *it.next().unwrap());
            }
            if let Some(p) = ps.as_mut() { let mut it = keep.iter(); p.retain(|_| *it.next().unwrap()); }
            if let Some(v) = es.as_mut() { let mut it = keep.iter(); v.retain(|_| *it.next().unwrap()); }
        }
    }
    lap("alt_keep");
    if do_fill { out.buf("chains").push_str(&write_chains(&cs)); }
    if let (true, Some(r)) = (do_refine, rf.as_ref()) { let s = r.write(&cs); out.buf("refined").push_str(&s); }
    let rf = if do_refine { rf.as_ref() } else { None };
    if let Some(v) = es.as_ref() {
        let b = out.buf("exonscores");
        b.push_str("# gene exon scaffold strand start end k1 k2 source frame aa bits rev nodes stops\n");
        for (c, v) in cs.iter().zip(v.iter()) {
            for (j, (e, x)) in c.ex.iter().zip(v).enumerate() {
                let _ = writeln!(b, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}", c.gene, j + 1, c.scaffold, c.strand as char,
                                 e.start, e.end, e.k1, e.k2, SRC_NAME[e.src as usize], x.frame, x.aa, x.bits, x.rev,
                                 x.nodes.iter().map(|n| n.to_string()).collect::<Vec<_>>().join(","),
                                 x.stops.iter().map(|n| n.to_string()).collect::<Vec<_>>().join(","));
            }
        }
    }
    let g = write_gff(&cs, rf, if do_pseudo { ps.as_deref() } else { None }, es.as_deref(), o.min_strict);
    out.buf("gff3").push_str(&g);
    lap("write");
    out.write(prefix)
}

/// exonfill_model_cols(models, threads): {model name: 0-based MSA column (MAP) of each match node}.
#[pyfunction]
#[pyo3(signature = (models, threads=1))]
pub fn exonfill_model_cols(py: Python<'_>, models: &str, threads: usize) -> PyResult<HashMap<String, Vec<i64>>> {
    let hs = py.detach(|| read_hmms(models, threads.max(1))).map_err(PyRuntimeError::new_err)?;
    Ok(hs.into_iter().map(|h| (h.name, h.map[1..].iter().map(|&c| c as i64 - 1).collect())).collect())
}

/// exonfill_run(models, chains, genome, prefix, opts=None, stages="fill,refine,pseudo,score");
/// genome is a FASTA path or a dict of scaffold sequences.
#[pyfunction]
#[pyo3(signature = (models, chains, genome, prefix, opts=None, stages="fill,refine,pseudo,score"))]
pub fn exonfill_run(py: Python<'_>, models: &str, chains: &str, genome: &Bound<'_, PyAny>, prefix: &str,
                    opts: Option<HashMap<String, f64>>, stages: &str) -> PyResult<()> {
    let mut o = Opts::default();
    for (k, v) in opts.unwrap_or_default() { o.set(&k, v).map_err(PyRuntimeError::new_err)?; }
    // genome: FASTA path, {scaffold: sequence}, or {scaffold: (length, [(start, sequence), ...])}
    // for scaffolds only partly needed: the rest reads as N (zero bytes, never touched)
    let src = match genome.extract::<String>() {
        Ok(p) => GenomeSrc::Path(p),
        Err(_) => {
            let d = genome.cast::<pyo3::types::PyDict>()?;
            let mut m: HashMap<String, Vec<u8>> = HashMap::new();
            for (k, v) in d.iter() {
                let name: String = k.extract()?;
                let seq = if let Ok(full) = v.extract::<String>() {
                    full.bytes().filter(|c| !c.is_ascii_whitespace()).map(|c| c.to_ascii_uppercase()).collect()
                } else {
                    // (length, [(start, piece)]): each piece read in place (str or bytes, no owned copy) and written once
                    // into the scaffold buffer; upper-cased only when it holds a lowercase base
                    let t = v.cast::<pyo3::types::PyTuple>()?;
                    let len: usize = t.get_item(0)?.extract()?;
                    let mut buf = vec![0u8; len];
                    for item in t.get_item(1)?.try_iter()? {
                        let item = item?;
                        let pair = item.cast::<pyo3::types::PyTuple>()?;
                        let start: usize = pair.get_item(0)?.extract()?;
                        let piece = pair.get_item(1)?;
                        let fill = |bytes: &[u8], buf: &mut [u8]| {
                            let at = start.saturating_sub(1).min(len);
                            let n = bytes.len().min(len - at);
                            let dst = &mut buf[at..at + n];
                            if bytes[..n].iter().any(|c| c.is_ascii_lowercase()) {
                                for (b, c) in dst.iter_mut().zip(&bytes[..n]) { *b = c.to_ascii_uppercase(); }
                            } else {
                                dst.copy_from_slice(&bytes[..n]);
                            }
                        };
                        if let Ok(b) = piece.cast::<pyo3::types::PyBytes>() {
                            fill(b.as_bytes(), &mut buf);
                        } else {
                            let st = piece.cast::<pyo3::types::PyString>()?;
                            fill(st.to_str()?.as_bytes(), &mut buf);
                        }
                    }
                    buf
                };
                m.insert(name, seq);
            }
            GenomeSrc::Seqs(m)
        }
    };
    // a panic (here or in a worker) comes back as RuntimeError, not pyo3's PanicException (a BaseException)
    py.detach(|| std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run(models, chains, src, prefix, &mut o, stages))))
        .unwrap_or_else(|p| Err(format!("exonfill panicked: {}",
            p.downcast_ref::<&str>().copied().or(p.downcast_ref::<String>().map(|s| s.as_str())).unwrap_or("?"))))
        .map_err(PyRuntimeError::new_err)
}

#[cfg(test)]
#[path = "../tests/genome_run.rs"]
mod tests;

/// One aligned junction for exonfill_junctions: status, evidence bits ((free - null) / 2), free bits, frameshifts, stops,
/// non-canonical sites, and the path's exons (start, end in seq coords 1-based, acceptor, donor, phase, residues on nodes, k first, k last).
type JxRow = (String, f64, f64, i32, i32, i32, Vec<(i64, i64, String, String, i32, i32, i64, i64)>);

/// exonfill's spliced junction aligner on its own, with none of
/// exonfill's windows, bars or gates. jobs: (model, seq, ak1, ak2, alo, ahi, bk1, bk2, blo, bhi), seq on the gene strand,
/// anchors A (before) and B (after) as 1-based inclusive seq extents and model nodes. Default Params (default acceptor table).
#[pyfunction]
#[pyo3(signature = (models, jobs, threads=1))]
pub fn exonfill_junctions(py: Python<'_>, models: &str, jobs: Vec<(String, String, i64, i64, i64, i64, i64, i64, i64, i64)>,
                          threads: usize) -> PyResult<Vec<JxRow>> {
    py.detach(|| -> Result<Vec<JxRow>, String> {
        let hmms = read_hmms(models, threads.max(1))?;
        let mut mid: HashMap<String, usize> = HashMap::new();
        for (i, h) in hmms.iter().enumerate() { mid.entry(h.name.clone()).or_insert(i); }
        let prm = Params::default();
        let seqs: Vec<Vec<u8>> = jobs.iter().map(|j| j.1.bytes().map(|c| c.to_ascii_uppercase()).collect()).collect();
        Ok(par_map(jobs.len(), threads.max(1), |i| (jobs[i].9 - jobs[i].4).max(1), |i, al| {
            let (model, _, ak1, ak2, alo, ahi, bk1, bk2, blo, bhi) = &jobs[i];
            let Some(&hid) = mid.get(model) else { return ("nomodel".to_string(), 0.0, 0.0, 0, 0, 0, Vec::new()) };
            let jx = junction(al, hid, &hmms[hid], &prm, 30, &seqs[i], b'+', *ak1, *ak2, *alo, *ahi, *bk1, *bk2, *blo, *bhi, None);
            if jx.status != JxStatus::Ok { return (jx.status.name().to_string(), 0.0, 0.0, 0, 0, 0, Vec::new()); }
            let r = &jx.res;
            let dna = jx.dna();
            let ex = r.exons.iter().map(|x| {
                let asite = if x.acc >= 1 { String::from_utf8_lossy(&[dna[x.acc as usize - 1], dna[x.acc as usize]]).to_string() } else { "--".into() };
                let dsite = if x.don >= 0 && x.don + 1 < jx.d { String::from_utf8_lossy(&[dna[x.don as usize], dna[x.don as usize + 1]]).to_string() } else { "--".into() };
                let (p, q) = (jx.pos(x.lo), jx.pos(x.hi));
                (p.min(q), p.max(q), asite, dsite, x.phase, x.nmatch, x.kf, x.kl)
            }).collect();
            ("ok".to_string(), (r.free - r.null) / 2.0, r.free / 2.0, r.nfs, r.nstop, r.nnonc, ex)
        }))
    }).map_err(PyRuntimeError::new_err)
}


/// frame_rescue: the row read on these spans (model order): (internal stops in its best frame, protein, frame, nt).
fn row_read(code: Code, c: &Chain, spans: &[(i64, i64)], genome: &HashMap<String, Vec<u8>>) -> Option<(usize, Vec<u8>, usize, Vec<u8>)> {
    let sq = genome.get(&c.scaffold)?;
    let plus = c.strand == b'+';
    let mut nt: Vec<u8> = Vec::new();
    for &(s, e) in spans {
        if s < 1 || e as usize > sq.len() || e < s { return None; }
        let p = &sq[(s - 1) as usize..e as usize];
        if plus { nt.extend_from_slice(p); } else { nt.extend(revcomp(p)); }
    }
    let tr = |f: usize| -> Vec<u8> { (f..nt.len().saturating_sub(2)).step_by(3).map(|i| translate(code, &nt[i..i + 3])).collect() };
    let mut best: Option<(usize, Vec<u8>, usize)> = None;
    for f in 0..3 {
        let p = tr(f);
        let body = p.strip_suffix(b"*").unwrap_or(&p);
        let n = body.iter().filter(|&&x| x == b'*').count();
        if best.as_ref().is_none_or(|b| n < b.0) { best = Some((n, p, f)); }
    }
    best.map(|(n, p, f)| (n, p, f, nt))
}

/// Largest intron searched base by base for a single rescue exon.
const RESCUE_SEARCH_NT: i64 = 3000;

/// Nodes either side of the junction's node range the profile is scored over
const RESCUE_NODE_PAD: i64 = 40;

/// One rescue decision: the log row, and when the set is taken the row, its new exons and the checked junctions for refine.
type RescueOut = (String, Option<(usize, Vec<ChainExon>, Vec<(String, JxOut)>)>);

/// rescue_fill: per row, the gap fill's inner exons (exons.tsv role gap, kept or not; a kept one already in the row
/// lies outside the row's introns and is never offered) and the exons the gates removed (dropped.tsv): (start, end, k1, k2).
fn fill_cands(out: &mut Out) -> HashMap<String, Vec<(i64, i64, i64, i64)>> {
    let mut m: HashMap<String, Vec<(i64, i64, i64, i64)>> = HashMap::new();
    for l in out.buf("exons").lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 17 || f[5] != "gap" { continue; }
        if let (Ok(a), Ok(b), Ok(k1), Ok(k2)) = (f[6].parse(), f[7].parse(), f[14].parse(), f[15].parse()) { m.entry(f[0].to_string()).or_default().push((a, b, k1, k2)); }
    }
    for l in out.buf("dropped").lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 { continue; }
        if let (Ok(a), Ok(b), Ok(k1), Ok(k2)) = (f[3].parse(), f[4].parse(), f[5].parse(), f[6].parse()) { m.entry(f[0].to_string()).or_default().push((a, b, k1, k2)); }
    }
    m
}

/// frame_rescue: see Opts::frame_rescue. Adds the chosen exons (source "splice") and records them in `rescued`.
/// Rows in `seen` were judged by an earlier pass and are skipped; every row looked at here is added to it. Junctions are judged in
/// parallel.
/// Returns the log rows.
fn frame_rescue(cs: &mut [Chain], models: &[Hmm], mid: &HashMap<String, usize>, genome: &HashMap<String, Vec<u8>>, o: &Opts,
                cache: &mut HashMap<String, JxOut>, rescued: &mut HashSet<(String, i64, i64)>, seen: &mut HashSet<String>,
                fc: &HashMap<String, Vec<(i64, i64, i64, i64)>>) -> String {
    let tm = std::env::var_os("EXONFILL_TIMES").is_some();
    let t_all = std::time::Instant::now();
    let (rf, _) = refine_all(models, mid, o, cs, genome, true, false, cache, None, None);
    let t_refine = t_all.elapsed().as_secs_f64();
    let code = o.prm.code;
    let spans_of = |i: usize, c: &Chain| -> Vec<(i64, i64)> { (0..c.ex.len()).map(|j| rf.span(c, i, j)).collect() };
    // models with an intact row in this genome (no internal stop, >= 60% of the model)
    let mut intact: HashSet<&str> = HashSet::new();
    let mut reads: Vec<Option<(usize, Vec<u8>, usize, Vec<u8>)>> = Vec::with_capacity(cs.len());
    for (i, c) in cs.iter().enumerate() {
        let sp = spans_of(i, c);
        let r = if c.passive || c.ex.is_empty() { None } else { row_read(code, c, &sp, genome) };
        if let (Some(r), Some(&h)) = (r.as_ref(), mid.get(&c.model)) {
            let body = r.1.strip_suffix(b"*").unwrap_or(&r.1);
            if r.0 == 0 && body.len() as f64 >= 0.6 * models[h].m as f64 { intact.insert(c.model.as_str()); }
        }
        reads.push(r);
    }
    // the work: (row, junction) for rows not judged before that read with stops at a junction refine routed through missing exons
    let mut items: Vec<(usize, usize)> = Vec::new();
    for (i, c) in cs.iter().enumerate() {
        if o.rescue_fill { if c.passive || seen.contains(&c.gene) { continue; } }
        else if c.passive || !seen.insert(c.gene.clone()) { continue; }
        let Some((stops, _, _, _)) = reads[i].as_ref() else { continue };
        if *stops == 0 || c.ex.len() < 2 || (!intact.contains(c.model.as_str()) && !(o.rescue_hmm && mid.contains_key(&c.model))) || !genome.contains_key(&c.scaffold) { continue; }
        // a row whose model has an intact sibling row gets only the second chance (the gap fill's own exons)
        let sib = intact.contains(c.model.as_str());
        let has_fc = o.rescue_fill && fc.contains_key(&c.gene);
        if sib && !has_fc { continue; }
        if o.rescue_fill { seen.insert(c.gene.clone()); }
        let sp = spans_of(i, c);
        let plus = c.strand == b'+';
        for j in 0..c.ex.len() - 1 {
            let Some(r) = cache.get(&jx_key(c, &c.ex[j], &c.ex[j + 1])) else { continue };
            let (ilo, ihi) = if plus { (sp[j].1 + 1, sp[j + 1].0 - 1) } else { (sp[j + 1].1 + 1, sp[j].0 - 1) };
            let fill_here = has_fc && fc[&c.gene].iter().any(|x| x.0 > ilo && x.1 < ihi);
            if !r.sites.ok || (r.sites.n_inner == 0 && !fill_here) { continue; }
            if sib && !fill_here { continue; }
            if ihi - ilo >= 60 { items.push((i, j)); }
        }
    }
    let csr: &[Chain] = cs;
    let cache_r: &HashMap<String, JxOut> = cache;
    let cost = |n: usize| { let (i, j) = items[n]; let c = &csr[i]; (c.ex[j + 1].start - c.ex[j].end).abs().min(RESCUE_SEARCH_NT) * 10 + 1 };
    let outs: Vec<RescueOut> = par_map(items.len(), o.threads, cost, |n, al| {
        let (i, j) = items[n];
        let c = &csr[i];
        let sq = &genome[&c.scaffold];
        let plus = c.strand == b'+';
        let spans = spans_of(i, c);
        let r = &cache_r[&jx_key(c, &c.ex[j], &c.ex[j + 1])];
        let sib = intact.contains(c.model.as_str());
        let (a, b) = (spans[j], spans[j + 1]);
        let (ilo, ihi) = if plus { (a.1 + 1, b.0 - 1) } else { (b.1 + 1, a.0 - 1) };
        // candidate exon sets: (start, end, k1, k2)
        let mut cands: Vec<Vec<(i64, i64, i64, i64)>> = Vec::new();
        let path: Vec<(i64, i64, i64, i64)> = r.sites.inner.iter().copied().filter(|x| x.0 > ilo && x.1 < ihi).collect();
        let path_set = path.clone();
        if !path.is_empty() { cands.push(path); }
        let (ka, kb) = (c.ex[j].k2, c.ex[j + 1].k1);
        for (i2, c2) in csr.iter().enumerate() {
            if i2 == i || c2.model != c.model || c2.scaffold != c.scaffold || c2.strand != c.strand || c2.passive { continue; }
            for e in &c2.ex { if e.start >= ilo + 20 && e.end <= ihi - 20 { cands.push(vec![(e.start, e.end, e.k1, e.k2)]); } }
        }
        if ihi - ilo + 1 <= RESCUE_SEARCH_NT {
            // every single AG..GT exon, >= rescue_min_nt and <= 600 nt, >= 40 nt from either end of the intron (gene orientation)
            let s: Vec<u8> = if plus { sq[(ilo - 1) as usize..ihi as usize].to_vec() } else { revcomp(&sq[(ilo - 1) as usize..ihi as usize]) };
            let n = s.len() as i64;
            let g = |x: i64| if plus { ilo + x } else { ihi - x };
            for p in 40..n - 40 {
                if &s[(p - 2) as usize..p as usize] != b"AG" { continue; }
                for q in (p + o.rescue_min_nt)..(p + 600).min(n - 40) {
                    if &s[q as usize..(q + 2) as usize] != b"GT" { continue; }
                    let (x0, x1) = (g(p), g(q - 1));
                    let frac = |x: i64| ka + (kb - ka) * (x - p) / (n.max(1));
                    cands.push(vec![(x0.min(x1), x0.max(x1), frac(p).min(frac(q)), frac(p).max(frac(q)))]);
                }
            }
        }
        // second chance (rescue_fill): the fill's own exons for this row in this intron, each alone and all together (no overlaps)
        let mut fsets: Vec<Vec<(i64, i64, i64, i64)>> = Vec::new();
        if o.rescue_fill {
            let mut v: Vec<(i64, i64, i64, i64)> = fc.get(&c.gene).map(|v| v.iter().copied().filter(|x| x.0 > ilo && x.1 < ihi).collect()).unwrap_or_default();
            // the length-to-intron ceiling (Opts::rescue_fill)
            let intron = ihi - ilo + 1;
            v.retain(|x| { let l = x.1 - x.0 + 1; intron <= if l < 70 { 250 } else if l < 90 { 600 } else if l < 100 { 1000 } else if l < 120 { 1500 } else if l < 150 { 5000 } else if l < 200 { 15000 } else { 20000 } });
            v.sort(); v.dedup();
            for x in &v { fsets.push(vec![*x]); }
            let mut all: Vec<(i64, i64, i64, i64)> = Vec::new();
            for x in &v { if all.last().is_none_or(|l| x.0 > l.1) { all.push(*x); } }
            if all.len() > 1 { fsets.push(all); }
        }
        if sib { cands.clear(); }
        let n_cand = cands.len() + fsets.len();
        cands.sort(); cands.dedup();
        // the profile is scored over the junction's node range +- RESCUE_NODE_PAD
        let (klo, khi) = (ka.min(kb) - RESCUE_NODE_PAD, ka.max(kb) + RESCUE_NODE_PAD);
        let mut best: Option<(f64, i32, i32, Vec<(i64, i64, i64, i64)>, usize)> = None;
        let mut best_fill: Option<(f64, i32, i32, Vec<(i64, i64, i64, i64)>, usize)> = None;
        let mut clean = 0;
        // the row's coding sequence before the junction (exons 0..=j) and after it (j+1..), read once; which frames keep each part
        // stop-free (whole codons inside it; the row's last codon may be its stop, as row_read allows)
        let ntx = |x: (i64, i64)| -> Vec<u8> { let q = &sq[(x.0 - 1) as usize..x.1 as usize]; if plus { q.to_vec() } else { revcomp(q) } };
        let pre: Vec<u8> = spans[..=j].iter().flat_map(|&x| ntx(x)).collect();
        let suf: Vec<u8> = spans[j + 1..].iter().flat_map(|&x| ntx(x)).collect();
        let stop_at = |v: &[u8], q: usize| translate(code, &v[q..q + 3]) == b'*';
        let pre_ok: Vec<bool> = (0..3).map(|f| (f..pre.len().saturating_sub(2)).step_by(3).all(|q| !stop_at(&pre, q))).collect();
        let suf_ok: Vec<bool> = (0..3).map(|r| {
            let qs: Vec<usize> = (r..suf.len().saturating_sub(2)).step_by(3).collect();
            qs.iter().take(qs.len().saturating_sub(1)).all(|&q| !stop_at(&suf, q))
        }).collect();
        // the smallest frame in which the row with these exons added reads with no stop (row_read's choice when one exists)
        let frame_with = |add: &[u8]| -> Option<usize> {
            (0..3usize).find(|&f| {
                if !pre_ok[f] || f > pre.len() { return false; }
                let tail0 = f + 3 * ((pre.len() - f) / 3);                  // first codon not wholly inside the part before
                let l = (pre.len() + add.len()) as i64;
                let r = ((f as i64 - l).rem_euclid(3)) as usize;            // where the part after starts its first whole codon
                if !suf_ok[r] || r > suf.len() { return false; }
                let mut mid: Vec<u8> = pre[tail0..].to_vec(); mid.extend_from_slice(add); mid.extend_from_slice(&suf[..r]);
                (0..mid.len() / 3).all(|c| !stop_at(&mid, 3 * c))
            })
        };
        // an alternative row never takes back the exon its alternative replaces (alt_of = parent:start-end)
        let replaced: Option<(i64, i64)> = c.alt_of.as_ref().and_then(|t| t.rsplit_once(':')).and_then(|(_, sp)| sp.split_once('-'))
            .and_then(|(x, y)| Some((x.parse::<i64>().ok()?, y.parse::<i64>().ok()?)));
        let all_sets: Vec<(bool, Vec<(i64, i64, i64, i64)>)> = fsets.into_iter().map(|x| (true, x)).chain(cands.into_iter().map(|x| (false, x))).collect();
        for (is_fill, set) in all_sets {
            let min_nt = if is_fill || (!path_set.is_empty() && set == path_set) { o.rescue_path_min_nt.min(o.rescue_min_nt) } else { o.rescue_min_nt };
            if set.iter().any(|x| x.1 - x.0 + 1 < min_nt) { continue; }
            if let Some((xs, xe)) = replaced { if set.iter().any(|x| x.0 <= xe && xs <= x.1) { continue; } }
            let mut add: Vec<(i64, i64)> = set.iter().map(|x| (x.0, x.1)).collect();
            add.sort_by_key(|x| if plus { x.0 } else { -x.0 });
            let add_nt: Vec<u8> = add.iter().flat_map(|&x| ntx(x)).collect();
            let Some(f) = frame_with(&add_nt) else { continue };
            clean += 1;
            // the protein across the junction only: 10 residues before the added part to 10 after
            let total = pre.len() + add_nt.len() + suf.len();
            let plen = (total - f) / 3;
            let before = pre.len() as i64;
            let added = add_nt.len() as i64;
            let k0 = ((before - f as i64) / 3).max(0) as usize;
            let k1 = (((before + added - f as i64) / 3).max(0) as usize).min(plen);
            let (a0, a1) = (k0.saturating_sub(10), (k1 + 10).min(plen));
            let nt_at = |q: usize| -> u8 { if q < pre.len() { pre[q] } else if q < pre.len() + add_nt.len() { add_nt[q - pre.len()] } else { suf[q - pre.len() - add_nt.len()] } };
            let seg: Vec<u8> = (a0..a1).map(|r| { let q = f + 3 * r; translate(code, &[nt_at(q), nt_at(q + 1), nt_at(q + 2)]) }).collect();
            let mut rev = seg.clone();
            rev[k0 - a0..k1 - a0].reverse();
            // 1: a set wins on its margin (score minus reversed), which can be no higher than its score: when the score is already
            // below the best margin here the reversed alignments cannot change the choice and are skipped
            // the model's own profile over the junction's nodes, Forward bits (x10 to keep the log integer)
            let (sc, sr) = {
                let h = mid[&c.model]; let mm = models[h].m as i64;
                al.set(h, &models[h], klo.clamp(1, mm) as usize, khi.clamp(1, mm) as usize);
                ((al.fwd_bits(&seg) * 10.0).round() as i32, (al.fwd_bits(&rev) * 10.0).round() as i32)
            };
            let m = (sc - sr) as f64;
            let slot = if is_fill { &mut best_fill } else { &mut best };
            if slot.as_ref().is_none_or(|b| m > b.0 || (m == b.0 && sc > b.1)) { *slot = Some((m, sc, sr, set, f)); }
        }
        // a fill exon that passes the profile margin wins; otherwise the usual candidates
        let use_fill = best_fill.as_ref().is_some_and(|b| b.0 >= 10.0 * o.rescue_hmm_margin) || (best.is_none() && best_fill.is_some());
        let best = if use_fill { best_fill } else { best };
        let tag = format!("{}\t{}\t{}\t{}-{}\t{}-{}\t{}\t{}{}", c.gene, c.scaffold, c.strand as char, j, j + 1, ilo, ihi, n_cand, clean,
                          if use_fill { " (fill)" } else if !sib { " (hmm)" } else { "" });
        match best {
            Some((m, sc, sr, set, f)) if m >= 10.0 * o.rescue_hmm_margin => {
                let line = format!("{tag}\t{}\t{sc}\t{sr}\t{m}\tadded\n", set.iter().map(|x| format!("{}-{}:{}", x.0, x.1, x.1 - x.0 + 1)).collect::<Vec<_>>().join(";"));
                let mut xs: Vec<(i64, i64, i64, i64)> = set.clone();
                xs.sort_by_key(|x| if plus { x.0 } else { -x.0 });
                let nx = xs.len() as i64;
                // nodes: refine's own where the exon is on its path, else spread over the gap; then kept strictly between the
                // neighbours' (first and last node both after the exon before, before the exon after: refine's junction rule)
                let mut prev = (c.ex[j].k1, c.ex[j].k2);
                let next = (c.ex[j + 1].k1, c.ex[j + 1].k2);
                let mut ex: Vec<ChainExon> = Vec::new();
                for (t, x) in xs.iter().enumerate() {
                    let on_path = r.sites.inner.iter().any(|y| y.0 == x.0 && y.1 == x.1);
                    let (mut k1, mut k2) = if on_path { (x.2, x.3.max(x.2)) } else {
                        let (lo, hi) = (ka + 1, (kb - 1).max(ka + 1));
                        let w = (hi - lo + 1).max(1);
                        (lo + w * t as i64 / nx, (lo + w * (t as i64 + 1) / nx - 1).max(lo + w * t as i64 / nx))
                    };
                    let left = nx - t as i64;          // this exon and the ones after it still need room before `next`
                    k1 = k1.max(prev.0 + 1).min(next.0 - left).max(prev.0 + 1);
                    k2 = k2.max(prev.1 + 1).min(next.1 - left).max(prev.1 + 1).max(k1);
                    prev = (k1, k2);
                    ex.push(ChainExon { start: x.0, end: x.1, k1, k2, src: SRC_SPLICE, codon: 0, bits: 0.0, run: false, owes: false, five: 0 });
                }
                // the checked splice sites for the new junctions, so refine uses them instead of realigning: exon j's donor and exon j+1's
                // acceptor as refine found them on its path, the added exons' own ends between; each added exon gets its first codon
                let first = |e: &ChainExon| if plus { e.start } else { e.end };
                let last = |e: &ChainExon| if plus { e.end } else { e.start };
                let mut chainx: Vec<ChainExon> = vec![c.ex[j]]; chainx.extend(ex.iter().copied()); chainx.push(c.ex[j + 1]);
                let mut before: i64 = spans[..=j].iter().map(|x| x.1 - x.0 + 1).sum();
                let mut codons: Vec<i64> = Vec::new();
                let mut synth: Vec<(String, JxOut)> = Vec::new();
                for t in 0..chainx.len() - 1 {
                    let (ea, eb) = (chainx[t], chainx[t + 1]);
                    let don_g = if t == 0 { r.sites.don_g } else { last(&ea) };
                    let acc_g = if t + 2 == chainx.len() { r.sites.acc_g } else { first(&eb) };
                    let on = |q: i64| -> u8 {
                        let x = sq[(q - 1) as usize].to_ascii_uppercase();
                        if plus { x } else { match x { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', _ => b'N' } }
                    };
                    let d = if plus { 1 } else { -1 };
                    let phase = (((before - f as i64) % 3) + 3) % 3;
                    if t + 2 < chainx.len() {
                        let off = (3 - phase) % 3;
                        codons.push(if plus { eb.start + off } else { eb.end - off });
                    }
                    let sites = JxSites { ok: true, don_g, acc_g, don_site: [on(don_g + d), on(don_g + 2 * d)], acc_site: [on(acc_g - 2 * d), on(acc_g - d)],
                                          phase: phase as i32, n_inner: 0, inner: Vec::new(), joined: false };
                    synth.push((jx_key(c, &ea, &eb), JxOut { sites, pseudo: Pseudo::default(), status: "rescue", gap: (acc_g - don_g).abs() - 1, dis: Vec::new(), stopfree: f64::NAN, left: 0 }));
                    if t + 1 < chainx.len() - 1 { before += eb.end - eb.start + 1; }
                }
                for (e, cd) in ex.iter_mut().zip(codons) { e.codon = cd; }
                (line, Some((i, ex, synth)))
            }
            Some((m, sc, sr, set, _)) => (format!("{tag}\t{}\t{sc}\t{sr}\t{m}\tbelow margin\n", set.iter().map(|x| format!("{}-{}:{}", x.0, x.1, x.1 - x.0 + 1)).collect::<Vec<_>>().join(";")), None),
            None => (format!("{tag}\t-\t-\t-\t-\tno clean set\n"), None),
        }
    });
    let mut log = String::new();
    let mut synth_all: Vec<(String, JxOut)> = Vec::new();
    let mut adds: Vec<(usize, Vec<ChainExon>)> = Vec::new();
    for (line, take) in outs {
        log.push_str(&line);
        if let Some((i, ex, synth)) = take { adds.push((i, ex)); synth_all.extend(synth); }
    }
    for (i, ex) in adds {
        for e in ex {
            if cs[i].ex.iter().any(|x| e.start <= x.end && x.start <= e.end) { continue; }
            rescued.insert((cs[i].gene.clone(), e.start, e.end));
            cs[i].ex.push(e);
        }
        // gene order: by node, then along the strand
        let plus = cs[i].strand == b'+';
        cs[i].ex.sort_by(|x, y| (x.k1, if plus { x.start } else { -x.start }).cmp(&(y.k1, if plus { y.start } else { -y.start })));
    }
    for (k, v) in synth_all { cache.insert(k, v); }
    if tm { eprintln!("[exonfill-time]   frame_rescue: total {:.2}s; refine {:.2}s; {} broken junctions judged", t_all.elapsed().as_secs_f64(), t_refine, items.len()); }
    log
}


/// refine_seed: the blocks of gap gs..ge (genomic) to align as intron only: the stretches (at least SEED_MIN_BLOCK nt), keeping `keep` nt
/// at each end, that holds no stop-to-stop reading frame scoring at least `bits` (Forward) against nodes k1..k2, `pad` nt around each
/// such piece.
#[allow(clippy::too_many_arguments)]
fn seed_cut(al: &mut Aligner, hid: usize, hmm: &Hmm, code: Code, sc: &[u8], plus: bool, gs: i64, ge: i64, k1: usize, k2: usize,
            keep: i64, pad: i64, bits: f32) -> Vec<(i64, i64)> {
    let n = ge - gs + 1;
    if gs < 1 || ge as usize > sc.len() || n < 2 * keep + SEED_MIN_BLOCK || k2 < k1 { return Vec::new(); }
    let g = &sc[(gs - 1) as usize..ge as usize];
    let t0 = std::time::Instant::now();
    let nt: Vec<u8> = if plus { g.to_vec() } else { revcomp(g) };
    al.set(hid, hmm, k1, k2);
    // covered stretches, in gene-oriented intron coords
    let mut cov: Vec<(i64, i64)> = vec![(0, keep - 1), (n - keep, n - 1)];
    for f in 0..3usize {
        let mut aa = translate_frame(code, &nt, f);
        // stop-to-stop pieces
        let mut orfs: Vec<(usize, usize)> = Vec::new();
        let mut start = 0usize;
        for q in 0..=aa.len() {
            if q == aa.len() || aa[q] == b'*' { orfs.push((start, q)); start = q + 1; }
        }
        for x in aa.iter_mut() { if *x == b'*' { *x = b'X'; } }
        let dbg: Vec<i64> = std::env::var("EXONFILL_SEEDPOS").ok().map(|v| v.split(',').filter_map(|x| x.parse().ok()).filter(|&p| p >= gs && p <= ge).collect()).unwrap_or_default();
        let mut hit = |s0: usize, q: usize, al: &mut Aligner| {
            if !dbg.is_empty() && q - s0 >= 8 {
                let (x0, x1) = ((f + 3 * s0) as i64, (f + 3 * q) as i64 - 1);
                let g = |x: i64| if plus { gs + x } else { ge - x };
                let (p0, p1) = (g(x0).min(g(x1)), g(x0).max(g(x1)));
                if dbg.iter().any(|&p| p >= p0 && p <= p1) {
                    eprintln!("[seedpos] gap {}-{} k {}-{} frame {} piece {}-{} len {} bits {:.2}", gs, ge, k1, k2, f, p0, p1, q - s0, al.fwd_bits(&aa[s0..q]));
                }
            }
            if q - s0 >= 8 && al.fwd_bits(&aa[s0..q]) >= bits {
                let (x0, x1) = ((f + 3 * s0) as i64, (f + 3 * q) as i64 - 1);
                cov.push(((x0 - pad).max(0), (x1 + pad).min(n - 1)));
            }
        };
        for &(s0, q) in &orfs { hit(s0, q, al); }
    }
    cov.sort();
    let mut blocks: Vec<(i64, i64)> = Vec::new();
    let mut end = -1i64;
    for &(x0, x1) in &cov {
        if x0 - end - 1 >= SEED_MIN_BLOCK { blocks.push((end + 1, x0 - 1)); }
        end = end.max(x1);
    }
    if std::env::var_os("EXONFILL_SEEDSTATS").is_some() {
        eprintln!("[seedstat] n {} k {} cut {} pieces {} cover {} scan_ms {:.3}", n, k2 - k1 + 1, blocks.iter().map(|b| b.1 - b.0 + 1).sum::<i64>(), cov.len() - 2,
                  { let mut c = 0i64; let mut e = -1i64; for &(x0, x1) in &cov { if x1 > e { c += x1 - x0.max(e + 1) + 1; e = x1; } } c },
                  t0.elapsed().as_secs_f64() * 1e3);
    }
    blocks.into_iter().map(|(x0, x1)| if plus { (gs + x0, gs + x1) } else { (ge - x1, ge - x0) }).collect()
}

/// shortest stretch seed_cut walls off
const SEED_MIN_BLOCK: i64 = 500;
