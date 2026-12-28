//! Unit tests for [`genome_splice::ref_trail`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use crate::genome_splice::sites::{acceptor_default, STANDARD};

const BODY: &str = "HLWDTVKEQGYRNPFSICWTADHEKLMGYQVRNDPFWKTIEHSCALGDYR";
const TAIL: &str = "KWHEFDQMCYNW";

fn nt(p: &str) -> String {
    p.bytes().map(|a| match a {
        b'A' => "GCC", b'R' => "CGC", b'N' => "AAC", b'D' => "GAC", b'C' => "TGC", b'Q' => "CAA", b'E' => "GAA", b'G' => "GGC", b'H' => "CAC", b'I' => "ATC",
        b'L' => "CTC", b'K' => "AAA", b'M' => "ATG", b'F' => "TTC", b'P' => "CCC", b'S' => "TCC", b'T' => "ACC", b'W' => "TGG", b'Y' => "TAC", _ => "GTC",
    }).collect()
}

fn run(win: &str, end: usize, prot: &str, tail: &str) -> Option<Found> {
    let r = format!("{BODY}{tail}").into_bytes();
    find(STANDARD, win.as_bytes(), end, prot.as_bytes(), &[&r, &r, &r], &acceptor_default())
}

/// the last exon, an intron and the further exon with its stop
fn locus(far: usize) -> (String, usize, usize) {
    let s = format!("{}GTAAGT{}TTTTTTTTTTTTTCAG", nt(BODY), "CTTC".repeat(far / 4));
    let q = s.len();
    (format!("{s}{}TAA{}", nt(TAIL), "CTTC".repeat(20)), BODY.len() * 3, q)
}

#[test]
fn test_takes_the_exon_the_references_end_with() {
    let (w, end, q) = locus(3000);
    let x = run(&w, end, BODY, TAIL).expect("a last exon");
    assert_eq!((x.first, x.three, x.split, x.stop), (q, end - 1, 0, q + TAIL.len() * 3 + 2));
}

#[test]
fn test_moves_the_last_exon_to_the_true_donor() {
    // the row's last exon ends four codons early
    let (w, end, q) = locus(400);
    let x = run(&w, end - 12, &BODY[..BODY.len() - 4], TAIL).expect("a last exon");
    assert_eq!((x.first, x.three), (q, end - 1));
}

#[test]
fn test_completes_a_split_codon() {
    // the last exon holds one base of the codon, the further exon two
    let s = format!("{}AGTAAGT{}TTTTTTTTTTTTTCAG", nt(BODY), "CTTC".repeat(100));
    let q = s.len();
    let w = format!("{s}{}TAA{}", &nt(TAIL)[1..], "CTTC".repeat(20));
    let x = run(&w, BODY.len() * 3, BODY, TAIL).expect("a last exon");
    assert_eq!((x.first, x.three, x.split), (q, BODY.len() * 3, 2));
}

#[test]
fn test_reads_the_last_exon_on_to_its_stop() {
    let w = format!("{}{}TGA{}", nt(BODY), nt(TAIL), "CTTC".repeat(60));
    let x = run(&w, BODY.len() * 3, BODY, TAIL).expect("a stop");
    assert_eq!((x.first, x.stop), (0, (BODY.len() + TAIL.len()) * 3 + 2));
}

#[test]
fn test_refuses_an_exon_the_references_lack() {
    // the references end where the row does
    let (w, end, _) = locus(400);
    assert_eq!(run(&w, end, BODY, "").filter(|x| x.first > 0), None);
}