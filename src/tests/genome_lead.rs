//! Unit tests for [`genome_splice::lead`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use crate::genome_splice::sites::{acceptor_default, STANDARD};

const UPSTREAM: &str = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC";
const INTRON: &str = "CTCTCTCCTTCCTCTCTCTCCCTTCCTCTCTCTCCTTCTCTCTCTCC";
const PPT_AG: &str = "TTTTTTTTTTTTTCAG";
const DONOR: &str = "GTAAGT";

/// upstream + lead + donor + intron + acceptor + first exon; the lead exon's span and
/// the first exon's 5' base, 1-based, on the + strand
fn locus(lead: &str, first: &str) -> (Vec<u8>, (i64, i64), i64) {
    let s = format!("{UPSTREAM}{lead}{DONOR}{INTRON}{PPT_AG}{first}");
    let a = UPSTREAM.len() as i64 + 1;
    let b = a + lead.len() as i64 - 1;
    let five = (UPSTREAM.len() + lead.len() + DONOR.len() + INTRON.len() + PPT_AG.len()) as i64 + 1;
    (s.into_bytes(), (a, b), five)
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| match b { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', x => x }).collect()
}

#[test]
fn test_lead_exon_in_frame() {
    let (sq, (a, b), five) = locus("ATGGCCGCCGCCCAG", "GCAGCAGCAGCAGCATAA");
    let ld = find_lead(STANDARD, &sq, true, five, 0, 0, &acceptor_default()).expect("a lead exon");
    assert_eq!((ld.start, ld.end, ld.atg), (a, b, a));
    assert_eq!(ld.intron, (DONOR.len() + INTRON.len() + PPT_AG.len()) as i64);
}

#[test]
fn test_lead_exon_completes_a_split_codon() {
    // one lead base and the first exon's two leading bases make GTC
    let (sq, (a, b), five) = locus("ATGGCAG", "TCGCAGCAGCAGCATAA");
    let ld = find_lead(STANDARD, &sq, true, five, 2, 0, &acceptor_default()).expect("a lead exon");
    assert_eq!((ld.start, ld.end), (a, b));
}

#[test]
fn test_no_lead_exon_when_the_split_codon_is_a_stop() {
    // T + AA reads TAA across the intron
    let (sq, _, five) = locus("ATGGCAT", "AAGCAGCAGCAGCATAA");
    assert_eq!(find_lead(STANDARD, &sq, true, five, 2, 0, &acceptor_default()), None);
}

#[test]
fn test_no_lead_exon_before_a_start_codon() {
    let (sq, _, five) = locus("ATGGCCGCCGCCCAG", "ATGCAGCAGCAGCATAA");
    assert_eq!(find_lead(STANDARD, &sq, true, five, 0, 0, &acceptor_default()), None);
}

#[test]
fn test_no_lead_exon_past_another_exon() {
    let (sq, (_, b), five) = locus("ATGGCCGCCGCCCAG", "GCAGCAGCAGCAGCATAA");
    // another row's exon ends inside the intron
    assert_eq!(find_lead(STANDARD, &sq, true, five, 0, b + 10, &acceptor_default()), None);
}

#[test]
fn test_no_lead_exon_without_an_acceptor() {
    let (mut sq, _, five) = locus("ATGGCCGCCGCCCAG", "GCAGCAGCAGCAGCATAA");
    sq[(five - 2) as usize] = b'C';
    assert_eq!(find_lead(STANDARD, &sq, true, five, 0, 0, &acceptor_default()), None);
}

#[test]
fn test_lead_exon_on_the_minus_strand() {
    let (fwd, (a, b), five) = locus("ATGGCCGCCGCCCAG", "GCAGCAGCAGCAGCATAA");
    let sq = revcomp(&fwd);
    let l = sq.len() as i64;
    let flip = |p: i64| l + 1 - p;
    let ld = find_lead(STANDARD, &sq, false, flip(five), 0, l + 1, &acceptor_default()).expect("a lead exon");
    assert_eq!((ld.start, ld.end, ld.atg), (flip(b), flip(a), flip(a)));
}

#[test]
fn test_the_better_donor_wins() {
    // a nearer lead exon behind a weaker donor (GTGAGC), a farther one behind GTAAGT
    let near = "ATGGCCCAGGTGAGC";
    let s = format!("{UPSTREAM}ATGGCCGCCCAG{DONOR}{INTRON}{near}{INTRON}{PPT_AG}GCAGCAGCAGCATAA");
    let sq = s.into_bytes();
    let five = (s_len_before(&[UPSTREAM, "ATGGCCGCCCAG", DONOR, INTRON, near, INTRON, PPT_AG])) as i64 + 1;
    let acc = acceptor_default();
    let ld = find_lead(STANDARD, &sq, true, five, 0, 0, &acc).expect("a lead exon");
    let far_end = (UPSTREAM.len() + "ATGGCCGCCCAG".len()) as i64;
    let near_end = (s_len_before(&[UPSTREAM, "ATGGCCGCCCAG", DONOR, INTRON]) + "ATGGCCCAG".len()) as i64;
    let score = |e: i64| site_scores(&sq, true, e, five, &acc).0;
    assert!(score(far_end) > score(near_end));
    assert_eq!(ld.end, far_end);
}

fn s_len_before(parts: &[&str]) -> usize {
    parts.iter().map(|p| p.len()).sum()
}

#[test]
fn test_a_lead_exon_fits_the_nodes_the_row_lacks() {
    assert!(crate::genome_splice::gate::lead_fits(4, 3));
    assert!(crate::genome_splice::gate::lead_fits(3, 5));
    assert!(!crate::genome_splice::gate::lead_fits(9, 5));
    // a fragment short of a long exon 1 takes no few-codon lead exon
    assert!(!crate::genome_splice::gate::lead_fits(4, 210));
}


fn row(gene: &str, kind: &str, ex: &[(i64, i64, i64, i64)]) -> super::super::chain::Chain {
    use super::super::chain::{Chain, ChainExon, SRC_INPUT};
    Chain { gene: gene.into(), model: "m".into(), scaffold: "s".into(), strand: b'+', klo: 1, khi: 400,
        flank_only: kind == "n", passive: kind == "p", imx: kind == "imx", nested: false, learn: false, alt_of: None, rebased: None,
        ex: ex.iter().map(|&(start, end, k1, k2)| ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }).collect() }
}

/// rows on the same first or last exon are searched once, on the base row; an alternative first or last exon of its own
/// is searched on its row; a row that begins inside the gene, or a passive row, is not searched
#[test]
fn test_each_end_exon_is_searched_once() {
    let (a, m, m2, z, y, n) = ((1000, 1100, 1, 30), (2000, 2100, 31, 60), (2500, 2600, 31, 60), (3000, 3100, 61, 90), (4000, 4100, 61, 90), (500, 600, 1, 30));
    let cs = vec![row("g#3", "", &[a, m, z]),          // base
                  row("g#3_1", "imx", &[a, m2, z]),    // shares both ends
                  row("g#3_2", "n", &[n, m, z]),       // its own first exon, upstream
                  row("g#3_3", "imx", &[m2, z]),       // begins on its module, inside the gene
                  row("g#3_4", "", &[a, m, y]),        // its own last exon
                  row("g#4", "", &[(100, 200, 1, 30), (300, 400, 31, 60)]),
                  row("g#r9", "p", &[(150, 160, 5, 8)])];
    let (rs, re) = end_reps(&cs);
    assert_eq!(rs, vec![0, 0, 2, usize::MAX, 0, 5, usize::MAX]);
    assert_eq!(re, vec![0, 0, 0, 0, 4, 5, usize::MAX]);
}

/// the search passes over the one exon it is told to, and no other
#[test]
fn test_the_search_passes_over_one_alternative_only() {
    let iv = vec![(100, 200), (300, 350), (500, 600), (900, 1000), (1200, 1300)];
    assert_eq!(left_past(&iv, 900, None), 600);
    assert_eq!(left_past(&iv, 900, Some((500, 600))), 350);
    assert_eq!(left_past(&iv, 250, Some((100, 200))), 0);
    assert_eq!(right_past(&iv, 400, 5000, None), 500);
    assert_eq!(right_past(&iv, 400, 5000, Some((500, 600))), 900);
    assert_eq!(right_past(&iv, 1250, 5000, None), 5000);
}

/// two first exons on the same nodes are each other's alternative; a third makes an array, and none is passed over
#[test]
fn test_only_a_pair_of_alternative_first_exons_is_passed_over() {
    let (b1, a1, z) = ((2000, 2100, 4, 47), (1500, 1600, 4, 47), (3000, 3100, 48, 90));
    let cs = vec![row("g#1", "", &[b1, z]), row("g#1_1", "n", &[a1, z]), row("h#1", "", &[(5000, 5100, 1, 30)])];
    assert_eq!(first_pairs(&cs), vec![Some((1500, 1600)), Some((2000, 2100)), None]);
    let cs = vec![row("g#1", "", &[b1, z]), row("g#1_1", "n", &[a1, z]), row("g#1_2", "n", &[(1000, 1100, 4, 47), z])];
    assert_eq!(first_pairs(&cs), vec![None, None, None]);
}

/// two first exons that overlap are one exon with two splice sites: neither is passed over or masked
#[test]
fn test_overlapping_first_exons_are_no_pair() {
    let z = (3000, 3100, 48, 90);
    let cs = vec![row("g#1", "", &[(2000, 2100, 4, 47), z]), row("g#1_1", "n", &[(1800, 2100, 4, 47), z])];
    assert_eq!(first_pairs(&cs), vec![None, None]);
    // one base apart they are a pair
    let cs = vec![row("g#1", "", &[(2000, 2100, 4, 47), z]), row("g#1_1", "n", &[(1800, 1999, 4, 47), z])];
    assert_eq!(first_pairs(&cs), vec![Some((1800, 1999)), Some((2000, 2100))]);
}

/// another row's exon reads as N in the window, on either strand
#[test]
fn test_a_siblings_exon_is_masked_in_the_window() {
    let mut w = b"ACGTACGTAC".to_vec();
    mask_in(&mut w, &[(13, 15), (30, 40)], 10, 19, true);
    assert_eq!(&w, b"ACGNNNGTAC");
    let mut w = b"ACGTACGTAC".to_vec();
    mask_in(&mut w, &[(5, 11)], 10, 19, false);
    assert_eq!(&w, b"ACGTACGTNN");
}

/// a base row that lacks the start an alternative row holds further out is no end of the gene
#[test]
fn test_a_row_short_at_its_start_is_not_searched() {
    let cs = vec![row("g#1", "", &[(2000, 2100, 31, 60), (3000, 3100, 61, 90)]), row("g#1_1", "n", &[(1000, 1100, 1, 30), (2000, 2100, 31, 60), (3000, 3100, 61, 90)])];
    let (rs, re) = end_reps(&cs);
    assert_eq!(rs, vec![usize::MAX, 1]);
    assert_eq!(re, vec![0, 0]);
}
