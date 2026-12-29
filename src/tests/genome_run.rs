//! Unit tests for [`genome_splice::run`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;

fn ex(start: i64, end: i64, k1: i64, k2: i64, src: u8) -> ChainExon {
    ChainExon { start, end, k1, k2, src, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }
}

#[test]
fn test_an_n_terminal_row_takes_a_gap_exon_from_a_nested_sibling() {
    // one start block: the nested row found an exon in the gap both rows share; the other row searched no gaps
    let shared = |s| vec![ex(100, 200, 1, 30, SRC_INPUT), ex(5000, 5100, 81, 110, SRC_INPUT), s];
    let mut nested = row("r#1_1", shared(ex(9000, 9100, 120, 150, SRC_INPUT)));
    nested.flank_only = true; nested.nested = true;
    nested.ex.insert(1, ex(2000, 2150, 31, 80, SRC_SPLICE));
    let mut plain = row("r#1_2", shared(ex(9500, 9600, 120, 150, SRC_INPUT)));
    plain.flank_only = true;
    let mut cs = vec![nested, plain.clone()];
    copy_to_flank_rows(&mut cs);
    assert!(cs[1].ex.iter().any(|e| e.start == 2000 && e.end == 2150));
    // a plain N-terminal sibling lends nothing
    let mut cs = vec![{ let mut n = cs[0].clone(); n.nested = false; n }, plain];
    copy_to_flank_rows(&mut cs);
    assert!(!cs[1].ex.iter().any(|e| e.start == 2000));
}

fn row(gene: &str, ex: Vec<ChainExon>) -> Chain {
    Chain { gene: gene.into(), model: "AA1".into(), scaffold: "NT_033778.4".into(), strand: b'+', klo: 1, khi: 525,
            flank_only: false, passive: false, imx: false, nested: false, learn: false, alt_of: None, rebased: None, ex }
}

// Drosophila straw: exon 43037, then X1 (A/F's block) or X2 (D's and G's), then the ends
fn straw() -> Vec<Chain> {
    let e37 = ex(5439570, 5439754, 240, 293, SRC_INPUT);
    let x1 = ex(5440610, 5440805, 297, 345, SRC_ORF);
    let x2 = ex(5453281, 5453476, 297, 345, SRC_SIBFILL);
    vec![
        row("AA1#2", vec![e37, x1, ex(5440858, 5441070, 353, 433, SRC_INPUT), ex(5446535, 5446765, 438, 499, SRC_INPUT)]),
        row("AA1#2_1", vec![e37, x2, ex(5453559, 5454151, 354, 521, SRC_INPUT)]),
        row("AA1#2_2", vec![e37, x1, ex(5454421, 5455013, 357, 521, SRC_INPUT)]),
    ]
}

#[test]
fn test_an_end_takes_the_copy_beside_it() {
    let mut cs = straw();
    let log = nearest_copies(&mut cs, 0.75);
    // 43049's row gives up X1 (13.6 kb away) for X2 (945 nt away): G, not E
    assert_eq!((cs[2].ex[1].start, cs[2].ex[1].end, cs[2].ex[1].src), (5453281, 5453476, SRC_SIBFILL));
    assert_eq!(log.lines().count(), 1);
    // A/F keeps X1 (X2 lies outside its gap) and D keeps X2 (nearer 43048 than X1)
    assert_eq!(cs[0].ex[1].start, 5440610);
    assert_eq!(cs[1].ex[1].start, 5453281);
}

#[test]
fn test_a_start_keeps_its_local_copy() {
    // P450 alternative start: start B with its own exon 2, the sibling's exon 2 further on
    let body = ex(22639189, 22639279, 92, 125, SRC_INPUT);
    let mut cs = vec![
        row("clan4#30", vec![ex(22637013, 22637169, 5, 53, SRC_INPUT), ex(22638408, 22638517, 57, 93, SRC_SPLICE), body]),
        row("clan4#30_1", vec![ex(22635270, 22635426, 8, 52, SRC_INPUT), ex(22636271, 22636380, 57, 93, SRC_SIBFILL), body]),
    ];
    assert_eq!(nearest_copies(&mut cs, 0.75), "");
    assert_eq!(cs[1].ex[1].start, 22636271);
}

// A row's recovered exon e (1400-1600) whose own flank is b; the sibling shares a and offers y
fn swap_case(y: ChainExon) -> Vec<Chain> {
    let a = ex(1000, 1100, 1, 30, SRC_INPUT);
    vec![
        row("g#1", vec![a, y, ex(3000, 3100, 91, 120, SRC_INPUT)]),
        row("g#1_1", vec![a, ex(1400, 1600, 31, 90, SRC_ORF), ex(1800, 1900, 91, 120, SRC_INPUT)]),
    ]
}

#[test]
fn test_a_copy_overlapping_the_exon_is_not_swapped_in() {
    let mut cs = swap_case(ex(1500, 1700, 31, 90, SRC_ORF));
    assert_eq!(nearest_copies(&mut cs, 0.75), "");
    assert_eq!(cs[1].ex[1].start, 1400);
}

#[test]
fn test_a_copy_of_unlike_length_is_not_swapped_in() {
    // 101 nt for 201: under 0.75
    let mut cs = swap_case(ex(1650, 1750, 31, 90, SRC_ORF));
    assert_eq!(nearest_copies(&mut cs, 0.75), "");
    // 151 nt for 201: just over 0.75, and nearer b
    let mut cs = swap_case(ex(1610, 1760, 31, 90, SRC_ORF));
    assert_eq!(nearest_copies(&mut cs, 0.75).lines().count(), 1);
    assert_eq!((cs[1].ex[1].start, cs[1].ex[1].src), (1610, SRC_SIBFILL));
}

#[test]
fn test_keep_low_breaks_a_tie_by_coding_order() {
    // 1001-1300 cut at 1151-1150: two 150 nt pieces; the coding-first piece stays on either strand
    assert!(keep_low(b'+', 1001, 1300, 1151, 1150));
    assert!(!keep_low(b'-', 1001, 1300, 1151, 1150));
    // otherwise the longer piece stays, whatever the strand
    for st in [b'+', b'-'] {
        assert!(keep_low(st, 1001, 1300, 1154, 1153));
        assert!(!keep_low(st, 1001, 1300, 1148, 1147));
    }
}

fn jx(gap: i64, dis: Vec<(usize, i64, i64, bool)>) -> JxOut {
    JxOut { sites: JxSites::default(), pseudo: Pseudo::default(), status: "ok", gap, dis, stopfree: f64::NAN, left: 0 }
}

#[test]
fn test_a_stop_with_no_room_for_an_intron_is_read_past() {
    let stop = (DIS_STOP as usize, 18416355, 0, true);
    assert!(stop_only(&jx(9, vec![stop])));
    assert!(!stop_only(&jx(9, vec![(DIS_STOP as usize, 18416355, 0, false)])));   // not a strict stop
    assert!(!stop_only(&jx(9, vec![stop, (DIS_FS as usize, 18416300, 1, true)])));  // a frameshift too
    assert!(!stop_only(&jx(MIN_INTRON as i64, vec![stop])));                      // an intron fits
    assert!(!stop_only(&jx(3, Vec::new())));
}

#[test]
fn test_only_a_short_last_piece_goes_past_a_stop() {
    assert!(past_stop(117, 3054));    // the elephant shark Nu tail, 3.8% of its row
    assert!(past_stop(100, 1000));
    assert!(!past_stop(101, 1000));
}

#[test]
fn test_a_stop_needs_a_matched_tail_to_be_real() {
    assert!(real_stop(3, 3) && real_stop(10, 8));
    assert!(!real_stop(2, 2));     // too few residues past it: a hit's edge
    assert!(!real_stop(10, 7));    // past it the hit leaves the model
}

/// A profile of `pep` (its residue at 0.8 per node), as the ORF tests build it.
fn straw_model(pep: &[u8]) -> Hmm {
    const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let nl = |p: f64| format!("{:.5}", -p.ln());
    let row = |r: Option<u8>| AA.iter().map(|&a| nl(match r { Some(x) if x == a => 0.8, Some(_) => 0.2 / 19.0, None => 0.05 }))
        .collect::<Vec<_>>().join(" ");
    let tr = |last: bool| [nl(0.9), nl(0.05), if last { "*".into() } else { nl(0.05) }, nl(0.5), nl(0.5), nl(0.5), nl(0.5)].join(" ");
    let mut s = format!("HMMER3/f\nNAME  straw\nLENG  {}\nALPH  amino\nHMM          A\n            m->m\n  COMPO   {}\n          {}\n          {}\n",
                        pep.len(), row(None), row(None), tr(false));
    for (k, &r) in pep.iter().enumerate() {
        s += &format!("{:7} {} {}\n          {}\n          {}\n", k + 1, row(Some(r)), k + 1, row(None), tr(k + 1 == pep.len()));
    }
    s += "//\n";
    // one file per call: tests run in parallel
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = std::env::temp_dir().join(format!("stop_in_hit_test_{}_{n}.hmm", std::process::id()));
    std::fs::write(&path, s).unwrap();
    let h = super::super::hmm::read_hmms(path.to_str().unwrap(), 1).unwrap().remove(0);
    let _ = std::fs::remove_file(&path);
    h
}

fn codons(p: &[u8]) -> Vec<u8> {
    p.iter().flat_map(|&a| match a {
        b'A' => *b"GCT", b'C' => *b"TGT", b'D' => *b"GAT", b'E' => *b"GAA", b'F' => *b"TTT", b'G' => *b"GGT",
        b'H' => *b"CAT", b'I' => *b"ATT", b'K' => *b"AAA", b'L' => *b"CTT", b'M' => *b"ATG", b'N' => *b"AAT",
        b'P' => *b"CCT", b'Q' => *b"CAA", b'R' => *b"CGT", b'S' => *b"TCT", b'T' => *b"ACT", b'V' => *b"GTT",
        b'W' => *b"TGG", _ => *b"TAT",
    }).collect()
}

#[test]
fn test_a_stop_inside_a_hit_is_kept_only_with_model_residues_past_it() {
    const PEP: &[u8] = b"VMNPLDAQCNRQRNDAICVSQLKNALEIDRGILAEKPDVKIFLPFRFFVYRAEDLFQPNTYNRFL";
    let hmm = straw_model(PEP);
    // hit a: residues 1-50 with residue 31 a TAA stop; then 300 nt of spacer and exon b
    let mut sc = codons(&PEP[..30]);
    sc.extend(b"TAA");
    sc.extend(codons(&PEP[31..50]));
    sc.extend(std::iter::repeat_n(b'C', 300));
    sc.extend(codons(&PEP[50..]));
    let ex = |start: i64, end: i64, k1: i64, k2: i64, src: u8| ChainExon { start, end, k1, k2, src, codon: start, bits: 0.0, run: false, owes: false, five: 0 };
    let a = ex(1, 150, 1, 50, SRC_INPUT);
    let b = ex(451, 495, 51, 65, SRC_ORF);
    let c = Chain { gene: "straw#0".into(), model: "straw".into(), scaffold: "s".into(), strand: b'+', klo: 1, khi: 65,
                    flank_only: false, passive: false, imx: false, nested: false, learn: false, alt_of: None, rebased: None, ex: vec![a, b] };
    let jx_at = |g: i64| Junction { status: JxStatus::Ok, s: Vec::new(), w: sc.len() as i64, lo: 0, strand: b'+', gap: 0, d: 0, axe: 0, bxs: 0,
        res: super::super::splice::SpliceResult { dis: vec![super::super::splice::Disable { kind: DIS_STOP, pos: g - 1, n: 0, tight: true }],
                                                 ..Default::default() } };
    let mut al = Aligner::default();
    // 19 residues past the stop, all on the model: the gene's own stop
    assert!(stop_in_hit(&mut al, 0, &hmm, code(1).unwrap(), &c, &a, &b, &jx_at(91), 1, &sc));
    // the same stop two residues before the hit's edge: a retained piece of intron
    let short = ex(1, 99, 1, 33, SRC_INPUT);
    let c2 = Chain { ex: vec![short, b], ..c.clone() };
    assert!(!stop_in_hit(&mut al, 0, &hmm, code(1).unwrap(), &c2, &short, &b, &jx_at(91), 1, &sc));
    // a stop in an exonfill piece is never kept this way
    let orf = ex(1, 150, 1, 50, SRC_ORF);
    let c3 = Chain { ex: vec![orf, b], ..c.clone() };
    assert!(!stop_in_hit(&mut al, 0, &hmm, code(1).unwrap(), &c3, &orf, &b, &jx_at(91), 1, &sc));
}

// The row shares b with a sibling whose alternative v and exon x lie in the row's gap; a copy of x sits at `at`
fn sibfill_case(at: usize) -> (Vec<Chain>, HashMap<String, Vec<u8>>) {
    let x: Vec<u8> = b"GCTGAATGGAAACACTTTGATTACATGCAAAATCGTACCGTTGAAGCTTGGAAACATTTCGACTATATGCAGAACCGCACGGTGGAA".to_vec();
    let mut sc = vec![b'C'; 3400];
    sc[1400..1400 + x.len()].copy_from_slice(&x);
    sc[at..at + x.len()].copy_from_slice(&x);
    let (a, b) = (ex(101, 400, 1, 100, SRC_INPUT), ex(3000, 3100, 150, 180, SRC_INPUT));
    let cs = vec![
        row("g#1", vec![a, b]),
        row("g#1_1", vec![ex(1000, 1300, 1, 100, SRC_INPUT), ex(1401, 1400 + x.len() as i64, 101, 129, SRC_INPUT), b]),
    ];
    (cs, HashMap::from([("NT_033778.4".to_string(), sc)]))
}

#[test]
fn test_sibling_fill_stays_before_the_other_alternatives() {
    let (mut cs, g) = sibfill_case(1800);
    sibling_fill(&mut cs, &g, &Opts::default());
    assert_eq!(cs[0].ex.len(), 2);
}

#[test]
fn test_sibling_fill_takes_a_copy_beside_the_rows_own_exon() {
    let (mut cs, g) = sibfill_case(600);
    sibling_fill(&mut cs, &g, &Opts::default());
    assert_eq!(cs[0].ex.len(), 3);
    assert_eq!((cs[0].ex[1].start, cs[0].ex[1].src), (601, SRC_SIBFILL));
}

#[test]
fn test_a_short_gap_exon_goes_in_only_where_it_restores_the_frame() {
    // the default 30 nt floor, unchanged
    assert!(fill_seg_kept(30, 24, 30, false));
    // 25 nt (not a multiple of 3) on a clean path
    assert!(fill_seg_kept(30, 24, 25, true));
    // 24 nt is a multiple of 3: leaving it out keeps the frame
    assert!(!fill_seg_kept(30, 24, 24, true));
    // a path with a frameshift or stop
    assert!(!fill_seg_kept(30, 24, 25, false));
    // under the floor, or the rule off
    assert!(!fill_seg_kept(30, 24, 23, true));
    assert!(!fill_seg_kept(30, 0, 25, true));
}

#[test]
fn test_adjacent_short_gap_exons_go_in_together_or_not_at_all() {
    let k = |ex: &[(i64, bool)], clean: bool| fill_exons_kept(30, 24, ex, clean);
    // Folsomia Dscam1: 23 + 25 nt; the 25-nt exon would go in alone, so the run goes in whole
    assert_eq!(k(&[(57, true), (23, true), (25, true)], true), (vec![true, true, true], true));
    // a run whose total breaks the frame goes in although neither exon would alone
    assert_eq!(k(&[(13, true), (15, true)], true), (vec![true, true], true));
    // frame-neutral run, no exon passing alone: none of it (total >= 30 is not enough)
    assert_eq!(k(&[(18, true), (15, true)], true), (vec![false, false], false));
    // a run of one is judged as fill_seg_kept judges it
    assert_eq!(k(&[(25, true)], true), (vec![true], false));
    assert_eq!(k(&[(23, true)], true), (vec![false], false));
    // a path with a frameshift or stop: only the long exon
    assert_eq!(k(&[(57, true), (23, true), (25, true)], false), (vec![true, false, false], false));
    // an unusable exon (no matches or a repeat) splits runs and never goes in
    assert_eq!(k(&[(23, true), (10, false), (25, true)], true), (vec![false, false, true], false));
    // the rule off: the 30 nt floor only
    assert_eq!(fill_exons_kept(30, 0, &[(23, true), (25, true), (31, true)], true), (vec![false, false, true], false));
}

#[test]
fn test_refine_band_cut_walls_only_a_long_gap_with_no_node_missing() {
    let ex = |start: i64, end: i64, k1: i64, k2: i64| ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 };
    let (a, b) = (ex(1000, 1100, 1, 34), ex(20000, 20100, 35, 68));
    assert_eq!(refine_band_cut(&a, &b, 1101, 19999, 1000), Some((2101, 18999)));
    assert_eq!(refine_band_cut(&b, &a, 1101, 19999, 1000), Some((2101, 18999)));
    assert_eq!(refine_band_cut(&a, &b, 1101, 19999, 0), None);                                // off
    assert_eq!(refine_band_cut(&a, &ex(20000, 20100, 40, 70), 1101, 19999, 1000), None);   // nodes 35-39 missing: an exon may lie inside
    assert_eq!(refine_band_cut(&a, &ex(3000, 3100, 35, 68), 1101, 2999, 1000), None);      // too short for a wall
}

// Nodes 26-27 sit only in split codons around a 3-nt micro-exon deep in the gap: anchor A (nodes 1-25), 2 bases of node 26's
// codon and a donor; deep in the gap an acceptor, node 26's third base and 2 bases of node 27's codon, a donor; then B's
// acceptor, node 27's third base and anchor B (nodes 28-65).
fn split_gap_locus() -> (Hmm, Vec<u8>, i64, i64) {
    const PEP: &[u8] = b"VMNPLDAQCNRQRNDAICVSQLKNALEIDRGILAEKPDVKIFLPFRFFVYRAEDLFQPNTYNRFL";
    let hmm = straw_model(PEP);
    let mut x: u64 = 12345;
    let mut filler = |n: usize| -> Vec<u8> {
        (0..n).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 33) as usize % 4] }).collect()
    };
    let (c26, c27) = (codons(&PEP[25..26]), codons(&PEP[26..27]));
    let acc = b"TTTCTTTTCTTTTTCCTTTCAG";
    let mut s = codons(&PEP[..25]);
    let axe = s.len() as i64;
    s.extend(&c26[..2]); s.extend(b"GTAAGTAT"); s.extend(filler(600));
    s.extend(acc); s.push(c26[2]); s.extend(&c27[..2]); s.extend(b"GTAAGTAT"); s.extend(filler(600));
    s.extend(acc); s.push(c27[2]);
    let bxs = s.len() as i64;
    s.extend(codons(&PEP[27..]));
    (hmm, s, axe, bxs)
}

fn split_gap_run(ak2: usize, prm: super::super::splice::Params) -> super::super::splice::SpliceResult {
    use super::super::splice::{splice, Locus, SpliceResult, SpliceWork};
    let (hmm, s, axe, bxs) = split_gap_locus();
    let loc = Locus { dna: &s, axs: 0, axe, bxs, bxe: s.len() as i64, afo: 0, bfo: 0, k1: 1, k2: 65, ak2, bk1: 28, cut: None, more: &[] };
    let mut r = SpliceResult::default();
    splice(&hmm, &loc, &prm, &mut r, &mut SpliceWork::default());
    r
}

#[test]
fn test_a_split_codon_deep_in_the_gap_is_barred_from_the_null_run() {
    // the free path uses no whole codon in the gap, only the micro-exon's split codons: the null run must not take them
    let r = split_gap_run(25, super::super::splice::Params::default());
    assert!(r.free > -1e17 && r.null < r.free);
}

#[test]
fn test_anchor_nodes_place_no_split_codon_in_the_gap() {
    let (_, _, axe, bxs) = split_gap_locus();
    let prm = |slack: i64| super::super::splice::Params { slack, null_run: false, ..Default::default() };
    // with no slack and anchor A ending at node 27, nodes 26-27 are anchor nodes: their split codons may not use gap bases
    let (gap_nodes, anchored) = (split_gap_run(25, prm(15)), split_gap_run(27, prm(0)));
    let deep = |r: &super::super::splice::SpliceResult| r.exons.iter().any(|e| e.lo > axe + 45 && e.hi < bxs - 45);
    assert!(deep(&gap_nodes));
    assert!(!deep(&anchored) && anchored.free < gap_nodes.free);
}

#[test]
fn test_the_null_run_cut_gives_the_whole_null_run() {
    // the barred stretch is long enough to cut; whole and cut null runs agree, the micro-exon's split codons barred in both
    use super::super::splice::Params;
    for ak2 in [25, 26] {
        let (whole, cut) = (split_gap_run(ak2, Params { null_cut: 0, ..Default::default() }), split_gap_run(ak2, Params::default()));
        assert!(whole.null > -1e17 && whole.null < whole.free);
        assert_eq!((whole.free, whole.null), (cut.free, cut.null));
    }
}

/// Site scores come in ln x 1.5; a path must count them in half-bits (ln x 2/ln 2), as it does the profile's.
#[test]
fn test_intron_charge_counts_sites_in_half_bits() {
    let p = Params::default();
    let at = |ss5: f64, ss3: f64| intron_charge(&p, ss5, ss3, *b"GT", *b"AG");
    let unit = 2.0 / std::f64::consts::LN_2 / 1.5;
    assert!((at(1.0, 0.0) - at(0.0, 0.0) - unit).abs() < 1e-9);
    assert!((at(0.0, 1.0) - at(0.0, 0.0) - unit).abs() < 1e-9);
    // an intron with average sites (14 together) costs what it did before the scale, within a half-bit
    assert!((at(7.0, 7.0) - (14.0 - 30.0)).abs() < 0.5);
}

#[test]
fn ends_first_only_past_other_modules() {
    let ex = |start, end, k1, k2| ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 };
    let o = Opts::default();
    // a module missing 10 nodes before the shared exon, another module's block between them
    let (a, b) = (ex(1_001, 1_800, 5, 271), ex(40_001, 40_250, 282, 365));
    let (gs, ge, sib) = (1_801, 40_000, Some((20_000, 20_800)));
    assert_eq!(refine_ends_cut(&a, &b, gs, ge, sib, &o), Some((2_801, 39_000)));
    // the block reaches further than the band: walled as far as it goes
    assert_eq!(refine_ends_cut(&a, &b, gs, ge, Some((2_000, 39_900)), &o), Some((2_000, 39_900)));
    // no module in the way, a short intron, or room for a real exon: the whole intron
    assert_eq!(refine_ends_cut(&a, &b, gs, ge, None, &o), None);
    assert_eq!(refine_ends_cut(&a, &ex(5_001, 5_250, 282, 365), gs, 5_000, Some((3_000, 3_800)), &o), None);
    assert_eq!(refine_ends_cut(&ex(1_001, 1_800, 5, 240), &b, gs, ge, sib, &o), None);
    assert_eq!(refine_ends_cut(&a, &b, gs, ge, sib, &Opts { refine_ends: -1, ..Opts::default() }), None);
}
