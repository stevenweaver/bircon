//! `bircon`: *eon-native read-level primer cliff masking, codon/MNM-aware variant calling,
//! mixture-aware consensus assembly, `cis/trans` fragment phasing, and Beta-Binomial MDL deconvolution.

pub mod demix;
pub mod pack;
pub mod phasing;
pub mod primers;
pub mod sha256;
pub mod stats;

#[cfg(not(target_arch = "wasm32"))]
pub mod bam;
#[cfg(not(target_arch = "wasm32"))]
pub mod call;
#[cfg(not(target_arch = "wasm32"))]
pub mod consensus;

#[cfg(target_arch = "wasm32")]
pub mod wasm;
