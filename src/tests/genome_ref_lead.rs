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

/// `find` on owned references
fn find(code: Code, win: &[u8], cod: usize, n: usize, prot: &[u8], refs: &[Vec<u8>], acc: &AccTable) -> Option<Found> {
    super::find(code, win, cod, n, prot, &refs.iter().map(|r| r.as_slice()).collect::<Vec<_>>(), acc)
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

/// The plain form of `local_lanes`, one pair at a time: the residue of q each residue of p pairs with, and identity over the pairs.
fn local(p: &[u8], q: &[u8]) -> (Vec<Option<usize>>, f64, usize) {
    let w = q.len() + 1;
    let (mut h, mut e, mut f) = (vec![0i32; (p.len() + 1) * w], vec![NEG; (p.len() + 1) * w], vec![NEG; (p.len() + 1) * w]);
    let (mut top, mut at) = (0, (0, 0));
    for i in 1..=p.len() {
        for j in 1..=q.len() {
            let k = i * w + j;
            e[k] = (e[k - 1] - GE).max(h[k - 1] - GO - GE);
            f[k] = (f[k - w] - GE).max(h[k - w] - GO - GE);
            h[k] = (h[k - w - 1] + sub(p[i - 1], q[j - 1])).max(e[k]).max(f[k]).max(0);
            if h[k] > top { top = h[k]; at = (i, j); }
        }
    }
    let mut map = vec![None; p.len()];
    let ((mut i, mut j), mut st, mut same, mut n) = (at, 0u8, 0usize, 0usize);
    while i > 0 && j > 0 {
        let k = i * w + j;
        match st {
            0 if h[k] == 0 => break,
            0 if h[k] == h[k - w - 1] + sub(p[i - 1], q[j - 1]) => {
                map[i - 1] = Some(j - 1);
                n += 1;
                same += (p[i - 1] == q[j - 1]) as usize;
                i -= 1;
                j -= 1;
            }
            0 => st = if h[k] == e[k] { 1 } else { 2 },
            1 => { if e[k] == h[k - 1] - GO - GE { st = 0; } j -= 1; }
            _ => { if f[k] == h[k - w] - GO - GE { st = 0; } i -= 1; }
        }
    }
    (map, same as f64 / n.max(1) as f64, n)
}

#[test]
fn test_side_by_side_alignment_matches_the_plain_one() {
    let mut x = 7u64;
    let mut rnd = |n: usize| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; (x % n as u64) as usize };
    for round in 0..60 {
        let p: Vec<u8> = (0..1 + rnd(130)).map(|_| b"ACDEFGHIKLMNPQRSTVWYX"[rnd(21)]).collect();
        // references from unrelated to near copies, with gaps, of any length
        let qs: Vec<Vec<u8>> = (0..1 + rnd(40)).map(|_| {
            let (change, mut q) = (rnd(21), Vec::new());
            for _ in 0..rnd(60) { q.push(b"ACDEFGHIKLMNPQRSTVWY"[rnd(20)]); }
            for &a in &p {
                if rnd(20) < change { q.push(b"ACDEFGHIKLMNPQRSTVWY"[rnd(20)]); } else { q.push(a); }
                if rnd(25) == 0 { for _ in 0..rnd(9) { q.push(b'L'); } }
                if rnd(25) == 0 { let n = q.len(); q.truncate(n - rnd(9).min(n)); }
            }
            q
        }).collect();
        let r: Vec<&[u8]> = qs.iter().map(|q| q.as_slice()).collect();
        for (k, got) in locals(&p, &r).into_iter().enumerate() { assert_eq!(got, local(&p, r[k]), "round {round} reference {k}"); }
        let batch = &r[..r.len().min(LANES)];
        for (k, got) in local_lanes(&p, batch, row_any).into_iter().enumerate() { assert_eq!(got, local(&p, r[k]), "without AVX2, round {round}"); }
    }
}
