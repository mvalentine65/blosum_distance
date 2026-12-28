//! exonfill in Rust: anchored exon fill, splice-site refinement and pseudogene
//! calls, ported from the C version built inside BATH.

pub mod align;
pub mod arrays;
#[cfg(target_arch = "x86_64")]
pub mod avx;
pub mod chain;
mod crew;
mod grid;
pub mod gate;
pub mod gff;
pub mod hmm;
pub mod junction;
pub mod lead;
pub mod module;
pub mod orf;
mod pages;
pub mod pseudo;
pub mod ref_lead;
pub mod ref_trail;
pub mod refine;
pub mod run;
pub mod score;
pub mod sites;
pub mod splice;
