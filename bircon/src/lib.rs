//! `bircon`: *eon-native read-level primer cliff masking, codon/MNM-aware variant calling,
//! mixture-aware consensus assembly, `cis/trans` fragment phasing, and Beta-Binomial MDL deconvolution.

pub mod demix;
pub mod pack;
pub mod phasing;
pub mod primers;
pub use bircon_sha256 as sha256;
pub mod stats;
pub mod wasm;

#[cfg(not(target_arch = "wasm32"))]
pub mod bam;
#[cfg(not(target_arch = "wasm32"))]
pub mod call;
#[cfg(not(target_arch = "wasm32"))]
pub mod consensus;
