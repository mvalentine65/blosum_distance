//! Unit tests for [`crate`]. Compiled as a child module, so
//! private items stay reachable through `use super::*`.

use crate::blosum62_distance;
use crate::is_low_complexity_nt;

#[test]
fn test_blosum62_gap_penalty() {
    let result = blosum62_distance(String::from("A"), String::from("-")).unwrap();
    assert_eq!(result, 2.0)
}

#[test]
fn test_low_complexity_counts_overlapping_failing_bases_once() {
    // 75 bp of A: two failing 60-nt windows (0..59, 15..74) that sum to
    // 120 bp but cover only 75.
    let seq = "A".repeat(75);
    let run = |min_bp| is_low_complexity_nt(&seq, 60, 15, 2.5, 3.75, 30, 0.0, min_bp, 2).unwrap();
    assert!(!run(100));
    assert!(run(75));
    assert!(!run(76));
}
