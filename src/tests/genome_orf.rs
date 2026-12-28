//! Unit tests for [`genome_splice::orf`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;
use crate::genome_splice::hmm::read_hmms;
use crate::genome_splice::sites::code;

// straw (Drosophila Laccase2) exon of isoforms A/F/E
const PEP: &[u8] = b"VMNPLDAQCNRQRNDAICVSQLKNALEIDRGILAEKPDVKIFLPFRFFVYRAEDLFQPNTYNRFL";
const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// One codon per residue, so a peptide reads back as itself in frame 0.
fn back(p: &[u8]) -> Vec<u8> {
    p.iter().flat_map(|&a| match a {
        b'A' => *b"GCT", b'C' => *b"TGT", b'D' => *b"GAT", b'E' => *b"GAA", b'F' => *b"TTT", b'G' => *b"GGT",
        b'H' => *b"CAT", b'I' => *b"ATT", b'K' => *b"AAA", b'L' => *b"CTT", b'M' => *b"ATG", b'N' => *b"AAT",
        b'P' => *b"CCT", b'Q' => *b"CAA", b'R' => *b"CGT", b'S' => *b"TCT", b'T' => *b"ACT", b'V' => *b"GTT",
        b'W' => *b"TGG", _ => *b"TAT",
    }).collect()
}

/// A profile of `pep` in HMMER3 text (its residue at 0.8 per node), read back.
fn model(pep: &[u8]) -> Hmm {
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
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = std::env::temp_dir().join(format!("orf_cache_test_{}_{n}.hmm", std::process::id()));
    std::fs::write(&path, s).unwrap();
    let h = read_hmms(path.to_str().unwrap(), 1).unwrap().remove(0);
    let _ = std::fs::remove_file(&path);
    h
}

/// orf_window over `w` on `strand`: its rows and the exons it keeps.
fn search(al: &mut Aligner, hmm: &Hmm, w: &[u8], strand: u8, cache: Option<&OrfCache>) -> (String, String) {
    let o = OrfOpts { margin: 5, min_aa: 10, thr: 1.0, near: 100, revthr: 3.0, minm: 12, all: true, decoy: false,
                      overlap: 0, anchored: false, rank: false, runs: true };
    let (mut out, mut kept) = (String::new(), Vec::new());
    orf_window(al, 0, hmm, code(1).unwrap(), &o, "w0", "g\ts\t+", 1000, strand, 1, hmm.m as i64, 1, w.len() as i64, w,
               false, false, &mut out, &mut kept, cache);
    (out, format!("{kept:?}"))
}

/// The exons orf_window keeps from `w` on `strand`, as (window start, model first node).
fn kept_pieces(al: &mut Aligner, hmm: &Hmm, w: &[u8], strand: u8) -> Vec<(i64, i64)> {
    let o = OrfOpts { margin: 5, min_aa: 10, thr: 1.0, near: 100, revthr: 3.0, minm: 12, all: false, decoy: false,
                      overlap: 0, anchored: false, rank: false, runs: true };
    let (mut out, mut kept) = (String::new(), Vec::new());
    orf_window(al, 0, hmm, code(1).unwrap(), &o, "w0", "g\ts\t+", 0, strand, 1, hmm.m as i64, 1, w.len() as i64, w,
               false, false, &mut out, &mut kept, None);
    kept.iter().map(|e| (e.start, e.k1)).collect()
}

#[test]
fn test_orf_window_keeps_no_pieces_in_crossed_order() {
    let hmm = model(PEP);
    let (a, b) = (&PEP[..32], &PEP[32..]);
    let spacer = b"TAACCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCTAG".to_vec();
    let window = |first: &[u8], second: &[u8]| {
        let mut w = spacer.clone();
        w.extend(back(first));
        w.extend(&spacer);
        w.extend(back(second));
        w.extend(&spacer);
        w
    };
    let rc = |w: &[u8]| -> Vec<u8> { w.iter().rev().map(|&b| match b { b'A' => b'T', b'T' => b'A', b'C' => b'G', _ => b'C' }).collect() };
    let mut al = Aligner::default();
    // the model's two halves in order along the window: both stay
    let ordered = window(a, b);
    for (seq, strand) in [(ordered.clone(), b'+'), (rc(&ordered), b'-')] {
        assert_eq!(kept_pieces(&mut al, &hmm, &seq, strand).len(), 2, "strand {}", strand as char);
    }
    // the second half before the first: one exon of the pair cannot follow the other, so only one stays
    let crossed = window(b, a);
    for (seq, strand) in [(crossed.clone(), b'+'), (rc(&crossed), b'-')] {
        assert_eq!(kept_pieces(&mut al, &hmm, &seq, strand).len(), 1, "strand {}", strand as char);
    }
}

#[test]
fn test_orf_window_reads_the_same_from_its_cache() {
    let hmm = model(PEP);
    // two copies of the exon in their own ORFs among stop-broken spacer, so there are several ORFs per frame
    let mut w = b"TAACCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC".to_vec();
    w.extend(back(PEP));
    w.extend(b"TAAGGTGGTGGTGGTGGTGGTGGTGGTGGTGGTTAG");
    w.extend(back(&PEP[5..]));
    w.extend(b"TGACCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC");
    let rc: Vec<u8> = w.iter().rev().map(|&b| match b { b'A' => b'T', b'T' => b'A', b'C' => b'G', _ => b'C' }).collect();
    let mut al = Aligner::default();
    for (seq, strand) in [(&w, b'+'), (&rc, b'-')] {
        let plain = search(&mut al, &hmm, seq, strand, None);
        let cache = OrfCache::default();
        assert_eq!(search(&mut al, &hmm, seq, strand, Some(&cache)), plain);
        // a window may repeat a peptide (poly-C spacer reads the same in two frames), so a first pass can hit too
        let (hits, misses) = (cache.hits(), cache.misses());
        assert!(misses > 0);
        // the same window again reads every ORF back from the cache
        assert_eq!(search(&mut al, &hmm, seq, strand, Some(&cache)), plain);
        assert_eq!((cache.hits(), cache.misses()), (2 * hits + misses, misses));
        assert!(plain.0.lines().count() >= 2, "{}", plain.0);
    }
}

/// The rows orf_window writes for the pieces it keeps, and those exons. `all`: every ORF is
/// aligned and written, so none is passed over for its Forward score.
#[allow(clippy::too_many_arguments)]
fn kept_rows(al: &mut Aligner, hmm: &Hmm, w: &[u8], strand: u8, ends: (i64, i64), joined: bool, all: bool, cache: Option<&OrfCache>) -> (Vec<String>, String) {
    let o = OrfOpts { margin: 5, min_aa: 10, thr: 1.0, near: 100, revthr: 3.0, minm: 12, all, decoy: false,
                      overlap: 0, anchored: false, rank: false, runs: true };
    let (mut out, mut kept) = (String::new(), Vec::new());
    orf_window(al, 0, hmm, code(1).unwrap(), &o, "w0", "g\ts\t+", 0, strand, 1, hmm.m as i64, ends.0, ends.1, w,
               false, joined, &mut out, &mut kept, cache);
    (out.lines().filter(|l| l.split('\t').rev().nth(1) != Some("0")).map(String::from).collect(), format!("{kept:?}"))
}

#[test]
fn test_orf_window_passes_over_no_orf_it_would_keep() {
    let hmm = model(PEP);
    let mut seed = 7u64;
    let mut rnd = |n: usize| { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (seed >> 33) as usize % n };
    let mut al = Aligner::default();
    let mut kept = 0;
    for case in 0..240 {
        // random DNA with pieces of the exon in it, some changed beyond the model's reach
        let mut w: Vec<u8> = Vec::new();
        for _ in 0..1 + rnd(4) {
            for _ in 0..rnd(400) { w.push(b"ACGT"[rnd(4)]); }
            let (n, x) = (10 + rnd(PEP.len() - 10), rnd(60));
            let at = rnd(PEP.len() - n + 1);
            let pep: Vec<u8> = PEP[at..at + n].iter().map(|&c| if rnd(100) < x { AA[rnd(20)] } else { c }).collect();
            w.extend(back(&pep));
        }
        for _ in 0..40 + rnd(300) { w.push(b"ACGT"[rnd(4)]); }
        let len = w.len() as i64;
        let strand = [b'+', b'-'][rnd(2)];
        // a gap, the window before an exon and the one after it
        for ends in [(1, len), (0, len), (1, 0)] {
            for joined in [false, ends == (1, len)] {
                let full = kept_rows(&mut al, &hmm, &w, strand, ends, joined, true, None);
                assert_eq!(kept_rows(&mut al, &hmm, &w, strand, ends, joined, false, None), full, "case {case} {ends:?} {joined}");
                let cache = OrfCache::default();
                for _ in 0..2 { assert_eq!(kept_rows(&mut al, &hmm, &w, strand, ends, joined, false, Some(&cache)), full, "case {case} {ends:?} {joined}, cached"); }
                kept += full.0.len();
            }
        }
    }
    assert!(kept > 200, "{kept}");
}

#[test]
fn test_tandem_array_reads_a_diverged_satellite_at_its_period() {
    let unit = b"AAATGTAAAATGTTTTATTTACATGTTTTTGAA";
    let mut nt: Vec<u8> = unit.iter().cycle().take(198).copied().collect();
    for i in (5..nt.len()).step_by(7) { nt[i] = b'C'; }
    assert_eq!(tandem_array(&nt).map(|l| l % 33), Some(0));
}

#[test]
fn test_tandem_array_leaves_codon_bias_alone() {
    // no repeat: each codon position leans to its own base, as coding sequence does
    let mut x = 88172645463325252u64;
    let nt: Vec<u8> = (0..360).map(|i| {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        if x % 8 == 0 { b"ACGT"[(x >> 8) as usize % 4] } else { b"ACG"[i % 3] }
    }).collect();
    assert_eq!(tandem_array(&nt), None);
}

#[test]
fn test_tandem_array_leaves_an_at_rich_exon_alone() {
    let nt: Vec<u8> = back(PEP);
    assert_eq!(tandem_array(&nt), None);
}

#[test]
fn test_tandem_keeps_a_repeat_the_model_holds_too() {
    let pep: Vec<u8> = PEP[..11].iter().cycle().take(55).copied().collect();
    let hmm = model(&pep);
    let nt = back(&pep);
    assert!(!tandem(&nt, &hmm, 1, 55));
    let other = model(PEP);
    assert!(tandem(&nt, &other, 1, 55));
}
