use super::*;

/// 5 bits for the expected residue of each column, -1 for any other, -8 for a stop, 0 for an unknown one.
fn profile(seq: &[u8]) -> Vec<Vec<f64>> {
    let mut p = vec![vec![-1.0; seq.len()]; LETTERS];
    p[20].fill(-8.0);
    p[21].fill(0.0);
    for (c, a) in seq.iter().enumerate() { p[AA.iter().position(|x| x == a).unwrap()][c] = 5.0; }
    p
}

const SEQ: &[u8] = b"MKWDEFHMKWDEFHMKWDEFHMKW";
const NT: &str = "ATGAAATGGGATGAATTTCATATGAAATGGGATGAATTTCATATGAAATGGGATGAATTTCATATGAAATGG";

#[test]
fn one_exon_in_any_frame_of_its_acceptor() {
    let p = profile(SEQ);
    for lead in ["CCC", "CCCA", "CCCAC"] {
        let w = format!("{lead}{NT}TAA");
        assert_eq!(exon_bits(w.as_bytes(), &[3], &p, SEQ.len()), 5.0 * 24.0);
        assert_eq!(exon_bits(w.as_bytes(), &[], &p, SEQ.len()), 0.0);
    }
}

#[test]
fn two_exons_in_order_with_room_for_an_intron() {
    let p = profile(SEQ);
    let far = "TAA".repeat(20);
    let (a, b) = NT.split_at(36);
    let w = format!("{a}{far}{b}{far}");
    let second = 36 + far.len();
    assert_eq!(exon_bits(w.as_bytes(), &[0, second], &p, SEQ.len()), 5.0 * 24.0 - PAIR_COST);
    // the second half first, or too close: one exon only
    let one = exon_bits(w.as_bytes(), &[0], &p, SEQ.len());
    let swapped = format!("{b}{far}{a}{far}");
    assert!(exon_bits(swapped.as_bytes(), &[0, second], &p, SEQ.len()) < 5.0 * 24.0 - PAIR_COST);
    assert!((60.0..70.0).contains(&one));
}

#[test]
fn ambiguous_codons_are_unknown_and_short_profiles_score_nothing() {
    assert_eq!((letter(b"ATG"), letter(b"TGA"), letter(b"GCN")), (12, 20, 21));
    assert_eq!(exon_bits(NT.as_bytes(), &[0], &profile(&SEQ[..9]), 9), 0.0);
}
