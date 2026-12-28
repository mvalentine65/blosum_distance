//! Unit tests for [`genome_splice::ref_lead`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use crate::genome_splice::sites::{acceptor_default, STANDARD};

const REST: &str = "HLWDTVKEQGYRNPFSICWTADHEKLMGYQVRNDPFWKTIEHSCALGDYR";
const LEAD_NT: &str = "ATGTGGCACAAGTTTGATCAG";
const LEAD_AA: &str = "MWHKFDQ";

fn nt(p: &str) -> String {
    p.bytes().map(|a| match a {
        b'A' => "GCC", b'R' => "CGC", b'N' => "AAC", b'D' => "GAC", b'C' => "TGC", b'Q' => "CAA", b'E' => "GAA", b'G' => "GGC", b'H' => "CAC", b'I' => "ATC",
        b'L' => "CTC", b'K' => "AAA", b'M' => "ATG", b'F' => "TTC", b'P' => "CCC", b'S' => "TCC", b'T' => "ACC", b'W' => "TGG", b'Y' => "TAC", _ => "GTC",
    }).collect()
}

/// window, first whole codon and length of the first exon, with the intron padded to `far` nt
fn locus(lead: &str, far: usize, inside: &str) -> (Vec<u8>, usize, usize) {
    let up = "CTTC".repeat(20);
    let s = format!("{up}{lead}GTAAGT{}{inside}TTTTTTTTTTTTTCAG", "CTTC".repeat(far / 4));
    let ex = nt(REST);
    (format!("{s}{ex}").into_bytes(), s.len(), ex.len())
}

fn refs(start: &str) -> Vec<Vec<u8>> { vec![format!("{start}{REST}").into_bytes(); 3] }

#[test]
fn test_takes_the_exon_the_references_start_with() {
    // 3 kb away: past the window of the search by splice signals alone
    let (w, cod, n) = locus(LEAD_NT, 3000, "");
    let x = find(STANDARD, &w, cod, n, REST.as_bytes(), &refs(LEAD_AA), &acceptor_default()).expect("an exon 1");
    assert_eq!((x.atg, x.donor_end, x.five, x.split), (80, 80 + LEAD_NT.len() - 1, cod, 0));
}

#[test]
fn test_moves_the_first_exon_to_the_true_acceptor() {
    // the row's first exon starts four codons late
    let (w, cod, n) = locus(LEAD_NT, 400, "");
    let x = find(STANDARD, &w, cod + 12, n - 12, &REST.as_bytes()[4..], &refs(LEAD_AA), &acceptor_default()).expect("an exon 1");
    assert_eq!((x.atg, x.five), (80, cod));
}

#[test]
fn test_refuses_an_exon_unlike_the_references() {
    let (w, cod, n) = locus(LEAD_NT, 400, "");
    // the references start in the first exon itself, or with something else
    assert_eq!(find(STANDARD, &w, cod, n, REST.as_bytes(), &refs(""), &acceptor_default()).filter(|x| x.donor_end > 0), None);
    let two = format!("{LEAD_NT}GTAAGT{}{LEAD_NT}", "CTTC".repeat(40));
    let (w, cod, n) = locus(&two, 400, "");
    // two equal exons: neither leads
    assert_eq!(find(STANDARD, &w, cod, n, REST.as_bytes(), &refs(LEAD_AA), &acceptor_default()), None);
}

#[test]
fn test_leaves_a_row_that_starts_on_atg() {
    let (mut w, cod, n) = locus(LEAD_NT, 400, "");
    w[cod..cod + 3].copy_from_slice(b"ATG");
    assert_eq!(find(STANDARD, &w, cod, n, REST.as_bytes(), &refs(LEAD_AA), &acceptor_default()), None);
}

#[test]
fn test_no_references_no_exon() {
    let (w, cod, n) = locus(LEAD_NT, 400, "");
    assert_eq!(find(STANDARD, &w, cod, n, REST.as_bytes(), &[], &acceptor_default()), None);
}
#[test]
fn test_starts_inside_the_first_exon() {
    // the references start at an ATG the first exon reads past
    let rest = format!("GTLKDSPQRV{REST}");
    let s = format!("{}TTTTTTTTTTTTTCAG{}ATG{}", "CTTC".repeat(60), nt("KSPLRTGG"), nt(&rest));
    let (cod, n) = (256, s.len() - 256);
    let row = format!("KSPLRTGGM{rest}");
    let r = vec![format!("M{rest}").into_bytes(); 3];
    let x = find(STANDARD, s.as_bytes(), cod, n, row.as_bytes(), &r, &acceptor_default()).expect("a start");
    assert_eq!((x.donor_end, x.atg), (0, cod + 24));
}
