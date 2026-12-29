//! Unit tests for [`genome_splice::score`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use crate::genome_splice::chain::{ChainExon, SRC_INPUT};
use crate::genome_splice::sites::code;

const PEP: &[u8] = b"MKWLHDEYFCRNQGPSTAVIMWKYHEFDCLRQNPGASTIV";

fn model(pep: &[u8]) -> Hmm {
    const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let nl = |p: f64| format!("{:.5}", -p.ln());
    let row = |r: Option<u8>| AA.iter().map(|&a| nl(match r { Some(x) if x == a => 0.8, Some(_) => 0.2 / 19.0, None => 0.05 })).collect::<Vec<_>>().join(" ");
    let tr = |last: bool| [nl(0.95), nl(0.02), if last { "*".into() } else { nl(0.03) }, nl(0.5), nl(0.5), nl(0.5), nl(0.5)].join(" ");
    let mut s = format!("HMMER3/f\nNAME  t\nLENG  {}\nALPH  amino\nHMM          A\n            m->m\n  COMPO   {}\n          {}\n          {}\n",
                        pep.len(), row(None), row(None), tr(false));
    for (k, &r) in pep.iter().enumerate() {
        s += &format!("{:7} {} {}\n          {}\n          {}\n", k + 1, row(Some(r)), k + 1, row(None), tr(k + 1 == pep.len()));
    }
    s += "//\n";
    let path = std::env::temp_dir().join(format!("score_test_{}_{:?}.hmm", std::process::id(), std::thread::current().id()));
    std::fs::write(&path, s).unwrap();
    let h = crate::genome_splice::hmm::read_hmms(path.to_str().unwrap(), 1).unwrap().remove(0);
    let _ = std::fs::remove_file(&path);
    h
}

fn back(pep: &[u8]) -> Vec<u8> {
    pep.iter().flat_map(|&r| -> [u8; 3] {
        *match r { b'A' => b"GCT", b'C' => b"TGT", b'D' => b"GAT", b'E' => b"GAA", b'F' => b"TTT", b'G' => b"GGT", b'H' => b"CAT", b'I' => b"ATT",
                   b'K' => b"AAA", b'L' => b"CTG", b'M' => b"ATG", b'N' => b"AAT", b'P' => b"CCT", b'Q' => b"CAA", b'R' => b"CGT", b'S' => b"TCT",
                   b'T' => b"ACT", b'V' => b"GTT", b'W' => b"TGG", b'Y' => b"TAT", _ => b"TAA" }
    }).collect()
}

/// A two-exon gene written into sc at `at`, split after 20 residues with 200 nt between.
fn gene(sc: &mut [u8], at: usize, pep: &[u8], strand: u8) -> Chain {
    let nt = back(pep);
    let (one, two) = nt.split_at(60);
    let mut dna = one.to_vec();
    dna.extend(vec![b'C'; 200]);
    dna.extend(two);
    let n = dna.len() as i64;
    if strand == b'-' { dna = revcomp(&dna); }
    sc[at..at + dna.len()].copy_from_slice(&dna);
    let place = |a: i64, b: i64| if strand == b'-' { (at as i64 + n - b + 1, at as i64 + n - a + 1) } else { (at as i64 + a, at as i64 + b) };
    let ex = |(start, end): (i64, i64), k1, k2| ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 };
    Chain { gene: format!("g#{at}"), model: "t".into(), scaffold: "s".into(), strand, klo: 1, khi: pep.len() as i64, flank_only: false,
            passive: false, imx: false, nested: false, learn: false, alt_of: None, rebased: None,
            ex: vec![ex(place(1, 60), 1, 20), ex(place(261, n), 21, pep.len() as i64)] }
}

#[test]
fn chains_scored_together_score_as_each_one_alone() {
    let models = [model(PEP)];
    let mut sc = vec![b'C'; 6000];
    let mut worn = PEP.to_vec();
    (worn[5], worn[30]) = (b'A', b'*');
    // three copies of one peptide, one of them on the other strand, and a worn copy with a stop
    let cs = [gene(&mut sc, 100, PEP, b'+'), gene(&mut sc, 1000, PEP, b'-'), gene(&mut sc, 2000, &worn, b'+'), gene(&mut sc, 3000, PEP, b'+')];
    let spans = |c: &Chain| c.ex.iter().map(|e| (e.start, e.end)).collect::<Vec<_>>();
    let show = |v: &[ExonScore]| v.iter().map(|e| (e.frame, e.aa, e.bits.to_bits(), e.rev.to_bits(), e.nodes.clone(), e.stops.clone())).collect::<Vec<_>>();
    for (nodes, bits) in [(true, true), (true, false), (false, false)] {
        // the fifth chain is not scored; only the last exon is tested reversed
        let got = score_chains(5, 3, code(1).unwrap(), nodes, bits, &models, |_| 7, |i| (i < 4).then(|| (0, &cs[i], spans(&cs[i]), &sc[..])), |_, j| j == 1);
        for (c, g) in cs.iter().zip(&got) {
            let alone = score_chain(&mut Aligner::default(), 0, &models[0], code(1).unwrap(), c, &spans(c), &sc, nodes, bits, |j| j == 1);
            assert_eq!(show(g), show(&alone), "{} {}", c.gene, c.strand as char);
        }
        assert_eq!(got[4].len(), 7);
        assert!(got[0][0].rev.is_nan() && got[0][1].rev > 0.0);
        // stops are the chain's own positions
        assert_eq!(got[2][1].stops, vec![cs[2].ex[1].start + 30]);
        assert!(got[3][1].stops.is_empty());
        if nodes { assert_eq!(got[1][1].nodes, (21..=PEP.len() as u32).collect::<Vec<_>>()); }
    }
}