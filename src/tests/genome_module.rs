//! Unit tests for [`genome_splice::module`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use crate::genome_splice::sites::code;

// straw (Drosophila Laccase2): the exon of isoforms A/F/E and its mutually exclusive copy in D/G
const AF: &[u8] = b"VMNPLDAQCNRQRNDAICVSQLKNALEIDRGILAEKPDVKIFLPFRFFVYRAEDLFQPNTYNRFL";
const DG: &[u8] = b"ILNPLDAICDRKRADAVCVSNLKNAKKVDKGVLVERPDVKIFLPFRFFVYEPKALFIPNTYNRFL";

/// One codon per residue, so a peptide reads back as itself in frame 0.
fn back(p: &[u8]) -> Vec<u8> {
    p.iter().flat_map(|&a| match a {
        b'A' => *b"GCT", b'C' => *b"TGT", b'D' => *b"GAT", b'E' => *b"GAA", b'F' => *b"TTT", b'G' => *b"GGT",
        b'H' => *b"CAT", b'I' => *b"ATT", b'K' => *b"AAA", b'L' => *b"CTT", b'M' => *b"ATG", b'N' => *b"AAT",
        b'P' => *b"CCT", b'Q' => *b"CAA", b'R' => *b"CGT", b'S' => *b"TCT", b'T' => *b"ACT", b'V' => *b"GTT",
        b'W' => *b"TGG", _ => *b"TAT",
    }).collect()
}

fn exon(start: i64, end: i64) -> ChainExon {
    ChainExon { start, end, k1: 297, k2: 345, src: 0, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }
}

#[test]
fn test_local_finds_the_query_inside_a_longer_sequence() {
    let t: Vec<u8> = [&b"GGGGGGGGGG"[..], AF, &b"GGGGG"[..]].concat();
    let (score, first, last) = local(AF, &t);
    let own: i32 = AF.iter().map(|&a| b62(a, a)).sum();
    assert_eq!((score, first, last), (own, 10, 10 + AF.len() - 1));
}

#[test]
fn test_local_scores_the_paralog_below_the_query_itself() {
    let own = local(AF, AF).0;
    let other = local(AF, DG).0;
    assert!(other > own / 2 && other < own, "paralog {other} vs self {own}");
}

#[test]
fn test_seq_copy_finds_the_other_copy_and_skips_masked_ones() {
    // the A/F exon at 101.., 600 nt of spacer, then the D/G copy; lo..hi spans both
    let spacer = vec![b'C'; 600];
    let mut sc = vec![b'C'; 100];
    sc.extend(back(AF));
    sc.extend(&spacer);
    let dg_start = sc.len() as i64 + 1;
    sc.extend(back(DG));
    sc.extend(vec![b'C'; 100]);
    let x = exon(101, 100 + 3 * AF.len() as i64);
    let lo = 1;
    let hi = sc.len() as i64;
    let g = code(1).unwrap();
    // the sibling's own exon is masked (taken), so only its copy can be found
    let (e, margin) = seq_copy(g, b'+', &x, &sc, lo, hi, &[(x.start, x.end)], 0.75).expect("copy found");
    assert_eq!((e.start, e.end), (dg_start, dg_start + 3 * DG.len() as i64 - 1));
    assert_eq!((e.k1, e.k2, e.src), (297, 345, SRC_SIBFILL));
    assert!(margin >= 60.0);
    // with the copy masked too, nothing is left to find
    let both = [(x.start, x.end), (e.start, e.end)];
    assert!(seq_copy(g, b'+', &x, &sc, lo, hi, &both, 0.75).is_none());
}

#[test]
fn test_score_gate_drops_a_hit_scoring_under_the_ratio_of_its_exon() {
    // the exon scores 40 bits; a copy needs 0.3 of that
    assert!(!gate_keeps(11.0, 0.3, 40.0, 10.0));
    assert!(gate_keeps(12.5, 0.3, 40.0, 10.0));
    assert!(gate_keeps(1.0, 0.3, 3.0, 10.0)); // a near-zero exon says nothing about its copies
    assert!(gate_keeps(1.0, 0.0, 40.0, 10.0)); // ratio 0: gate off
}

/// A model of `pep`, its residue at 0.8 per node.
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
    let path = std::env::temp_dir().join(format!("module_test_{}_{:?}.hmm", std::process::id(), std::thread::current().id()));
    std::fs::write(&path, s).unwrap();
    let h = crate::genome_splice::hmm::read_hmms(path.to_str().unwrap(), 1).unwrap().remove(0);
    let _ = std::fs::remove_file(&path);
    h
}

#[test]
fn copies_are_the_same_when_idle_workers_take_stretches() {
    // an exon, then 60 kb with a worn copy of it every 9 kb or so
    let mut x = 5u64;
    let mut rnd = move |n: u64| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; (x >> 11) % n };
    let hmm = model(AF);
    let mut sc: Vec<u8> = back(AF);
    let end = sc.len() as i64;
    for _ in 0..6 {
        for _ in 0..8000 + rnd(2000) { sc.push(b"ACGT"[rnd(4) as usize]); }
        let mut p = AF.to_vec();
        for r in p.iter_mut() { if rnd(20) < 9 { *r = b"ACDEFGHIKLMNPQRSTVWY"[rnd(20) as usize]; } }
        sc.extend(back(&p));
    }
    let g = code(1).unwrap();
    let e = ChainExon { k1: 1, k2: AF.len() as i64, ..exon(1, end) };
    let find = |al: &mut Aligner| -> Vec<_> {
        copies(al, 0, &hmm, g, b'+', &e, &sc, end + 1, sc.len() as i64, 0.75, 0.5, 0..3).into_iter().map(|(e, m)| (e.start, e.end, e.k1, e.k2, m.to_bits())).collect()
    };
    let alone = find(&mut Aligner::default());
    assert!(alone.len() >= 4, "copies found: {}", alone.len());
    for _ in 0..5 {
        let crew = std::sync::Arc::new(Crew::new(4));
        let shared = std::thread::scope(|sc| {
            for _ in 0..3 { sc.spawn(|| crew.work(&mut Aligner::default(), |_| ())); }
            let mut al = Aligner::default();
            al.sw.crew = Some(crew.clone());
            let mut got = Vec::new();
            crew.work(&mut al, |al| got = find(al));
            got
        });
        assert_eq!(alone, shared);
    }
}

#[test]
fn rows_that_share_an_exon_find_what_each_finds_alone() {
    // worn copies of an exon every 3 kb or so on both sides of it; the rows' introns end at different places, some inside a copy
    let mut x = 11u64;
    let mut rnd = move |n: u64| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; (x >> 11) % n };
    let hmm = model(AF);
    let mut sc: Vec<u8> = Vec::new();
    let mut at = 0;
    for i in 0..9 {
        for _ in 0..2500 + rnd(1000) { sc.push(b"ACGT"[rnd(4) as usize]); }
        let mut p = AF.to_vec();
        if i == 4 { at = sc.len() as i64 + 1; } else { for r in p.iter_mut() { if rnd(20) < 8 { *r = b"ACDEFGHIKLMNPQRSTVWY"[rnd(20) as usize]; } } }
        sc.extend(back(&p));
    }
    for _ in 0..2500 { sc.push(b"ACGT"[rnd(4) as usize]); }
    let g = code(1).unwrap();
    let n = sc.len() as i64;
    let len = 3 * AF.len() as i64;
    for strand in [b'+', b'-'] {
        let (sc, start) = if strand == b'+' { (sc.clone(), at) } else { (revcomp(&sc), n - (at + len - 1) + 1) };
        let e = ChainExon { k1: 1, k2: AF.len() as i64, ..exon(start, start + len - 1) };
        let mut rows = Vec::new();
        for i in 0..20 {
            let left = (1 + rnd(start as u64 - 40) as i64, start - 1);
            let right = (e.end + 1, e.end + 40 + rnd((n - e.end - 40) as u64) as i64);
            // the first row reads everything, the second next to nothing
            let (left, right) = match i { 0 => ((1, start - 1), (e.end + 1, n)), 1 => ((start - 300, start - 1), (e.end + 1, e.end + 300)), _ => (left, right) };
            // most rows of one strand lie one way round; a few the other way, or with nothing on one side
            let (before, after) = match i % 10 { 8 => (right, left), 9 => ((start, start - 1), right), _ => (left, right) };
            rows.push(AltRow { gene: "g", scaffold: "s", before, after });
        }
        let run = |al: &mut Aligner, rows: &[AltRow]| -> Vec<_> {
            alternatives(al, 0, &hmm, g, &e, strand, rows, &sc, 0.5, 0.0, 0.3, 10.0).into_iter()
                .map(|(v, log)| (v.into_iter().map(|e| (e.start, e.end, e.k1, e.k2)).collect::<Vec<_>>(), log)).collect()
        };
        let alone: Vec<_> = rows.iter().flat_map(|r| run(&mut Aligner::default(), std::slice::from_ref(r))).collect();
        assert!(alone[0].0.len() >= 4 && alone[1].0.is_empty(), "alternatives found: {} and {}", alone[0].0.len(), alone[1].0.len());
        assert_eq!(alone, run(&mut Aligner::default(), &rows));
        for _ in 0..3 {
            let crew = std::sync::Arc::new(Crew::new(4));
            let shared = std::thread::scope(|sc| {
                for _ in 0..3 { sc.spawn(|| crew.work(&mut Aligner::default(), |_| ())); }
                let mut al = Aligner::default();
                al.sw.crew = Some(crew.clone());
                let mut got = Vec::new();
                crew.work(&mut al, |al| got = run(al, &rows));
                got
            });
            assert_eq!(alone, shared);
        }
    }
}
