//! Unit tests for [`genome_splice::arrays`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use super::super::chain::{chain_windows, ChainOpts, GAP, SRC_INPUT, SRC_SPLICE};

fn ex(start: i64, end: i64, k1: i64, k2: i64) -> ChainExon {
    ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }
}

fn row(gene: &str, strand: u8, ex: Vec<ChainExon>) -> Chain {
    Chain { gene: gene.into(), model: "m".into(), scaffold: "s".into(), strand, klo: 1, khi: 1977, flank_only: false,
            passive: false, imx: false, nested: false, learn: false, alt_of: None, rebased: None, ex }
}

// Arrhopalites exon 9: module 1 is split over rows #0_1 (first part) and #0_2 (last part); #0_4 has both its parts
const P: (i64, i64, i64, i64) = (16676470, 16676631, 559, 612);
const N: (i64, i64, i64, i64) = (16687626, 16687727, 709, 742);
fn e(t: (i64, i64, i64, i64)) -> ChainExon { ex(t.0, t.1, t.2, t.3) }
fn arrho() -> Vec<Chain> {
    let r = |g: &str, v: Vec<ChainExon>| { let mut x = vec![e(P)]; x.extend(v); x.push(e(N)); row(g, b'+', x) };
    vec![
        r("#0_1", vec![ex(16676901, 16677155, 613, 695)]),
        r("#0_2", vec![ex(16677226, 16677303, 683, 708)]),
        r("#0_3", vec![ex(16677572, 16677859, 613, 708)]),
        r("#0_4", vec![ex(16678265, 16678489, 613, 686), ex(16678589, 16678657, 686, 708)]),
        r("#0_6", vec![ex(16679706, 16679996, 613, 708)]),
        r("#0_7", vec![ex(16680266, 16680556, 613, 708)]),
    ]
}
// the same on the other strand: x -> 20000000 - x
fn flip(cs: &[Chain]) -> Vec<Chain> {
    cs.iter().map(|c| row(&c.gene, b'-', c.ex.iter().map(|x| ex(20000000 - x.end, 20000000 - x.start, x.k1, x.k2)).collect())).collect()
}

#[test]
fn test_others_begin_where_the_next_module_does() {
    let w = others(&arrho());
    // the lone last part (#0_2) does not begin a module and stays searchable for #0_1; #0_3 does
    assert_eq!(w[0], vec![(16677572, N.0 - 1 - EDGE)]);
    // #0_3 has its own last part, so the lone one before it is another module's
    assert_eq!(w[2], vec![(16678265, N.0 - 1 - EDGE), (P.1 + 1 + EDGE, 16677303)]);
    // the last module may use everything after it
    assert_eq!(w[5], vec![(P.1 + 1 + EDGE, 16679996)]);
    assert_eq!(within(&w[2], 16677900, 16678300), Some((16678265, 16678300)));
    assert_eq!(within(&w[2], 16677900, 16678000), None);
}

#[test]
fn test_others_a_read_through_first_part_keeps_its_last_part() {
    // Arrhopalites module 11: the first exon's record reads through an intron (to node 698), the last part (672-708) is on
    // another row; it reads on past the first, so it stays searchable
    let mut cs = arrho();
    cs[0].ex[1].k2 = 698;
    cs[1].ex[1].k1 = 672;
    let w = others(&cs);
    assert_eq!(w[0], vec![(16677572, N.0 - 1 - EDGE)]);
    // the row that begins the module takes the last part, not the other way round
    assert!(w[1].contains(&(P.1 + 1 + EDGE, 16677155)));
}

#[test]
fn test_others_on_the_minus_strand() {
    let w = others(&flip(&arrho()));
    assert_eq!(w[0], vec![(20000000 - N.0 + 1 + EDGE, 20000000 - 16677572)]);
}

#[test]
fn test_others_leaves_a_missing_shared_exon_reachable() {
    // nodes 709-742 are missing from every row: the next shared exon is 743-806, so the stretch past the last module stays open
    let mut cs = arrho();
    let far = ex(16688121, 16688312, 743, 806);
    for c in cs.iter_mut() { let n = c.ex.len(); c.ex[n - 1] = far; }
    assert!(others(&cs)[0].is_empty());
    // the side the modules do reach stays closed
    assert_eq!(others(&cs)[5], vec![(P.1 + 1 + EDGE, 16679996)]);
}

#[test]
fn test_others_a_neighbour_without_its_beginning_still_bounds() {
    // Cryptopygus: rows 1_1 and 1_2 both hold only the middle exon; the first exon 1_1 lacks is not looked for past 1_2's
    let mut cs = arrho();
    let mid = |s: i64| ex(s, s + 140, 643, 689);
    let r = |g: &str, x: ChainExon| row(g, b'+', vec![e(P), x, e(N)]);
    cs.push(r("#0_8", mid(16680900)));
    cs.push(r("#0_9", mid(16681900)));
    let n = cs.len();
    cs.push(r("#0_10", ex(16682500, 16682790, 613, 708)));
    assert!(others(&cs)[n - 1].contains(&(P.1 + 1 + EDGE, 16681040)));
}

#[test]
fn test_others_looks_for_a_missing_beginning_only_up_to_the_module_before() {
    // Entomobrya: 0_3 (before) and 0_2 both lack their first exon; 0_3's last part is not 0_2's, and 0_2 stops there
    let mut cs = arrho();
    let r = |g: &str, s: i64| row(g, b'+', vec![e(P), ex(s, s + 131, 642, 689), ex(s + 250, s + 320, 690, 708), e(N)]);
    cs.push(r("#0_8", 16680900));
    cs.push(r("#0_9", 16681900));
    cs.push(row("#0_10", b'+', vec![e(P), ex(16682500, 16682790, 613, 708), e(N)]));
    let w = others(&cs);
    assert!(w[7].contains(&(P.1 + 1 + EDGE, 16681220)), "{:?}", w[7]);
    assert!(w[6].contains(&(16681900, N.0 - 1 - EDGE)), "{:?}", w[6]);
}

#[test]
fn test_others_most_modules_may_lack_their_small_last_exon() {
    // Cryptopygus Dscam1 exon 9: the search leaves out most modules' last exon (19 residues), so most rows end at 689 and only
    // some reach the shared exon at 709; each row still looks for its own last exon before the next module
    let whole = |i: i64| ex(16677000 + 1000 * i, 16677290 + 1000 * i, 613, 708);
    let cut = |i: i64| ex(16677000 + 1000 * i, 16677230 + 1000 * i, 613, 689);
    let r = |i: usize, x: ChainExon| row(&format!("#0_{i}"), b'+', vec![e(P), x, e(N)]);
    let cs: Vec<Chain> = (0..10).map(|i| r(i, if i < 4 { whole(i as i64) } else { cut(i as i64) })).collect();
    let w = others(&cs);
    assert!(w.iter().filter(|w| !w.is_empty()).count() == cs.len(), "{w:?}");
    assert!(w[4].contains(&(16682000, N.0 - 1 - EDGE)), "{:?}", w[4]);
    // with fewer whole modules than an array needs, the missing piece may be an exon all of them share
    let mut few = cs.clone();
    few[0].ex[1] = cut(0);
    assert!(others(&few)[4].iter().all(|x| x.1 < N.0 - 1 - EDGE), "{:?}", others(&few)[4]);
}

#[test]
fn test_others_needs_an_array() {
    // alternative first exons (nothing shared before them) and a pair of alternatives are left alone
    let first: Vec<Chain> = (0..5).map(|i| row(&format!("a{i}"), b'+', vec![ex(1000 * (i + 1), 1000 * (i + 1) + 200, 12, 80), ex(9000, 9200, 300, 360)])).collect();
    assert!(others(&first).iter().all(|w| w.is_empty()));
    let mut two = arrho();
    two.drain(1..5);
    assert!(others(&two).iter().all(|w| w.is_empty()));
}

#[test]
fn test_arrays_groups_the_modules_and_not_the_borrowed_exon() {
    let mut cs = arrho();
    // as exonfill left it: #0_1 with #0_4's last exon
    cs[0].ex.insert(2, ChainExon { src: SRC_SPLICE, ..ex(16678589, 16678657, 686, 708) });
    let v = arrays(&cs, &[0, 1, 2, 3, 4, 5]);
    assert_eq!(v.len(), 1);
    assert_eq!((v[0].first.start, v[0].last.start, v[0].parts.len()), (P.0, N.0, 6));
}

#[test]
fn test_others_an_exon_several_modules_hold_is_shared() {
    // 8991at6656 in Cydia: some rows of a tandem array already hold two exons after it that the others still lack; they
    // close nothing, or the rows that lack them would never find them
    let far = ex(16688121, 16688312, 793, 830);
    let tail = |i: i64| ex(16687626 + 100 * i, 16687680 + 100 * i, 709 + 42 * i, 750 + 42 * i);
    let mut cs = arrho();
    cs[1].ex[1].k1 = 613; // as many modules as an array needs, all whole
    for (i, c) in cs.iter_mut().enumerate() {
        c.ex.pop();
        if i % 2 == 1 { c.ex.push(tail(0)); c.ex.push(tail(1)); }
        c.ex.push(far);
    }
    assert!(others(&cs)[0].is_empty(), "{:?}", others(&cs)[0]);
}

#[test]
fn test_others_keep_the_shared_exons_splice_site_open() {
    // Jaera 1_23: closed right up to the shared exon, its acceptor was unreadable and the row's own last part scored 4 bits, not 16
    let w = others(&arrho());
    assert!(w[0].iter().all(|x| x.1 < N.0 - 60) && w[5].iter().all(|x| x.0 > P.1 + 60));
    // a module nearer the shared exon than that is closed to its end all the same
    let mut cs = arrho();
    let last = cs.len() - 1;
    cs[last].ex[1] = ex(N.0 - 350, N.0 - 60, 613, 708);
    assert_eq!(others(&cs)[0], vec![(16677572, N.0 - 60)]);
}

#[test]
fn test_windows_close_the_other_modules_on_top_of_the_siblings_block() {
    // Endomychus 0_56 and 0_57: the next module lacks its beginning and reads on past this row's, so by itself it does not
    // bound the row; the siblings' block still covers it, and has to stay
    let mut cs = arrho();
    let r = |g: &str, x: ChainExon| row(g, b'+', vec![e(P), x, e(N)]);
    let i = cs.len();
    cs.push(r("#0_8", ex(16681000, 16681116, 613, 655)));
    cs.push(r("#0_9", ex(16681600, 16681791, 635, 699)));
    cs.push(r("#0_10", ex(16682500, 16682790, 613, 708)));
    let g = HashMap::from([("s".to_string(), vec![b'A'; 16688000])]);
    let mut o = ChainOpts { min_gap: 10, max_gap: 1000, max_end: 250, flank: 15000, share: true, siblings: true, own: true };
    let mask = |o: &ChainOpts| chain_windows(&cs, &g, o, None, None).into_iter().find(|w| w.kind == GAP && w.ci == i && w.ia == 1).unwrap().mask;
    assert_eq!(others(&cs)[i][0], (16682500, N.0 - 1 - EDGE));
    assert_eq!(mask(&o), Some((16681600, N.0 - 1 - EDGE)));
    o.own = false;
    assert_eq!(mask(&o), Some((16681600, 16682790)));
}
