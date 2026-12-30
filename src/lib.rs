#![forbid(unsafe_code)]

//! `osh-vcfeval` — Zero-dependency pure safe Rust diploid haplotype-equivalence VCF evaluator.

pub mod vcfeval;

pub(crate) mod bgzf;
pub(crate) mod io;
pub(crate) mod parallel;

pub use vcfeval::{evaluate_vcfs, RocPoint, VcfevalConfig, VcfevalReport};
