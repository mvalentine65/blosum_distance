//! Unit tests for [`genome_splice::chain`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;

fn ex(start: i64, end: i64, k1: i64, k2: i64) -> ChainExon {
    ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }
}

fn row(gene: &str, ex: Vec<ChainExon>) -> Chain {
    Chain { gene: gene.into(), model: "m".into(), scaffold: "s".into(), strand: b'+', klo: 1, khi: 800, flank_only: false,
            passive: false, imx: false, nested: false, learn: false, alt_of: None, rebased: None, ex }
}

// a slot (nodes 613-708) whose sibling variant lies in the gap before row 0's variant
const A: (i64, i64, i64, i64) = (1000, 1159, 559, 612);
const VAR: (i64, i64, i64, i64) = (10000, 10287, 613, 708);
const NEXT: (i64, i64, i64, i64) = (22000, 22122, 709, 749);

fn mask_of(row0: Vec<ChainExon>) -> Option<(i64, i64)> {
    let e = |t: (i64, i64, i64, i64)| ex(t.0, t.1, t.2, t.3);
    let cs = vec![row("r#0", row0.clone()), row("r#1", vec![e(A), e(VAR), e(NEXT)])];
    sibling_mask(&cs, 0, &row0[0], &row0[1], A.1 + 1, row0[1].start - 1, true)
}

#[test]
fn test_sibling_mask_masks_the_slot_before_a_split_alternative() {
    // row 0's variant is split in two (618-661, 669-708): together they are the slot's alternative
    let r0 = vec![ex(A.0, A.1, A.2, A.3), ex(20000, 20131, 618, 661), ex(21000, 21119, 669, 708), ex(NEXT.0, NEXT.1, NEXT.2, NEXT.3)];
    assert_eq!(mask_of(r0), Some((VAR.0, VAR.1)));
}

#[test]
fn test_sibling_mask_leaves_the_slot_open_for_a_lone_partial_exon() {
    // only the first half: not an alternative of the full-length variant
    let r0 = vec![ex(A.0, A.1, A.2, A.3), ex(20000, 20131, 618, 661), ex(NEXT.0, NEXT.1, NEXT.2, NEXT.3)];
    assert_eq!(mask_of(r0), None);
}

#[test]
fn test_add_exon_keeps_the_chain_in_gene_order() {
    for strand in [b'+', b'-'] {
        // exons of nodes 1-50 and 101-150, 10 kb apart along the gene
        let (a, b) = if strand == b'+' { (ex(1000, 1149, 1, 50), ex(11000, 11149, 101, 150)) }
                     else { (ex(11000, 11149, 1, 50), ex(1000, 1149, 101, 150)) };
        let mut c = row("r#0", vec![a, b]);
        c.strand = strand;
        sort_exons(&mut c.ex);
        // nodes 51-100 between them on the genome: joins
        let mid = ex(6000, 6149, 51, 100);
        assert!(add_exon(&mut c, &mid), "strand {}", strand as char);
        assert_eq!(c.ex.iter().map(|x| x.k1).collect::<Vec<_>>(), vec![1, 51, 101]);
        // nodes 151-200, but between the first two exons on the genome: out of order, refused
        let mut c = row("r#0", vec![a, b]);
        c.strand = strand;
        sort_exons(&mut c.ex);
        let behind = if strand == b'+' { ex(3000, 3149, 151, 200) } else { ex(9000, 9149, 151, 200) };
        assert!(!add_exon(&mut c, &behind), "strand {}", strand as char);
        assert_eq!(c.ex.len(), 2);
        // nodes 151-200 past the last exon along the gene: joins
        let past = if strand == b'+' { ex(16000, 16149, 151, 200) } else { ex(200, 349, 151, 200) };
        assert!(add_exon(&mut c, &past), "strand {}", strand as char);
    }
}

#[test]
fn test_sibling_mask_masks_the_slot_before_a_full_length_alternative() {
    let r0 = vec![ex(A.0, A.1, A.2, A.3), ex(20000, 20287, 613, 708), ex(NEXT.0, NEXT.1, NEXT.2, NEXT.3)];
    assert_eq!(mask_of(r0), Some((VAR.0, VAR.1)));
}

#[test]
fn test_a_chain_read_for_its_sites_only_keeps_its_other_flag() {
    let p = std::env::temp_dir().join(format!("learn_chains_{}.tsv", std::process::id()));
    std::fs::write(&p, "G\ta\tm\ts\t+\t1\t9\nG\tb\tm\ts\t+\t1\t9\tlearn\nG\tc\tm\ts\t+\t1\t9\tflank_only\tlearn\n").unwrap();
    let cs = read_chains(p.to_str().unwrap()).unwrap();
    std::fs::remove_file(&p).unwrap();
    assert_eq!(cs.iter().map(|c| (c.learn, c.flank_only)).collect::<Vec<_>>(), [(false, false), (true, false), (true, true)]);
}

#[test]
fn test_a_nested_row_is_read_as_an_alternative_and_written_back_nested() {
    let p = std::env::temp_dir().join(format!("nested_chains_{}.tsv", std::process::id()));
    std::fs::write(&p, "G\ta\tm\ts\t+\t1\t9\tnested\nG\tb\tm\ts\t+\t1\t9\tflank_only\n").unwrap();
    let cs = read_chains(p.to_str().unwrap()).unwrap();
    std::fs::remove_file(&p).unwrap();
    assert_eq!(cs.iter().map(|c| (c.flank_only, c.nested)).collect::<Vec<_>>(), [(true, true), (true, false)]);
    let w = write_chains(&cs);
    assert!(w.contains("G\ta\tm\ts\t+\t1\t9\tnested\n") && w.contains("G\tb\tm\ts\t+\t1\t9\tflank_only\n"));
}

// has_alternative: the slot's variant in another row with the same neighbours, a split one, first exons, a paralog
fn alt_rows(row0: Vec<ChainExon>, row1: Vec<ChainExon>) -> Vec<Chain> { vec![row("r#0", row0), row("r#1", row1)] }

#[test]
fn test_has_alternative_finds_a_mutually_exclusive_exon() {
    let e = |t: (i64, i64, i64, i64)| ex(t.0, t.1, t.2, t.3);
    let own = ex(11000, 11287, 613, 708);
    let cs = alt_rows(vec![e(A), own, e(NEXT)], vec![e(A), e(VAR), e(NEXT)]);
    assert!(has_alternative(&cs, 0, &own));
    // the shared exons have none
    assert!(!has_alternative(&cs, 0, &e(A)) && !has_alternative(&cs, 0, &e(NEXT)));
}

#[test]
fn test_has_alternative_counts_a_split_variant_as_one() {
    let e = |t: (i64, i64, i64, i64)| ex(t.0, t.1, t.2, t.3);
    let (h1, h2) = (ex(20000, 20131, 613, 661), ex(21000, 21119, 662, 708));
    let cs = alt_rows(vec![e(A), h1, h2, e(NEXT)], vec![e(A), e(VAR), e(NEXT)]);
    assert!(has_alternative(&cs, 0, &h1) && has_alternative(&cs, 0, &h2));
}

#[test]
fn test_has_alternative_finds_an_alternative_first_exon() {
    let (f0, f1) = (ex(500, 680, 1, 60), ex(800, 980, 1, 60));
    let core = ex(1500, 1800, 61, 160);
    let cs = alt_rows(vec![f0, core], vec![f1, core]);
    assert!(has_alternative(&cs, 0, &f0) && !has_alternative(&cs, 0, &core));
}

#[test]
fn test_has_alternative_ignores_a_tandem_paralog() {
    let e = |t: (i64, i64, i64, i64)| ex(t.0, t.1, t.2, t.3);
    // the same nodes in another copy of the gene, with its own neighbours
    let cs = alt_rows(vec![e(A), e(VAR), e(NEXT)], vec![ex(40000, 40159, 559, 612), ex(50000, 50287, 613, 708), ex(62000, 62122, 709, 749)]);
    assert!(!has_alternative(&cs, 0, &e(VAR)));
}