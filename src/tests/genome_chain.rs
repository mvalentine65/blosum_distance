//! Unit tests for [`genome_splice::chain`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use super::*;

fn ex(start: i64, end: i64, k1: i64, k2: i64) -> ChainExon {
    ChainExon { start, end, k1, k2, src: SRC_INPUT, codon: 0, bits: 0.0, run: false, owes: false, five: 0 }
}

fn row(gene: &str, ex: Vec<ChainExon>) -> Chain {
    Chain { gene: gene.into(), model: "m".into(), scaffold: "s".into(), strand: b'+', klo: 1, khi: 800, flank_only: false,
            passive: false, imx: false, learn: false, alt_of: None, rebased: None, ex }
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
