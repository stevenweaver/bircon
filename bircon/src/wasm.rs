//! WASM target (`wasm32-unknown-unknown`) scoped strictly to lightweight table-level operations:
//! 1. `primers_from_table_json`: cliff & BED-scheme screening from pre-aggregated start/depth arrays.
//! 2. `screen_variant_table_json`: quick diagnostic barcode site coverage & allele-sharing summary
//!    over a variant table (explicitly NOT running combinatorial MDL search in the browser per Design B).

use serde::{ Deserialize, Serialize };
use std::collections::BTreeMap;
use wasm_bindgen::prelude::*;

use crate::pack::BarcodeSidecar;
use crate::primers::{
    detect_cliffs_and_scheme_from_arrays, parse_primer_bed, BedPrimerInterval, PrimerDetectParams,
};

#[derive(Deserialize)]
struct WasmContigStartTable {
    contig: String,
    s_fwd: Vec<u32>,
    s_rev: Vec<u32>,
    depth: Vec<u32>,
}

#[derive(Deserialize)]
struct WasmPrimerInput {
    contigs: Vec<WasmContigStartTable>,
    #[serde(default)]
    beds: BTreeMap<String, String>,
    #[serde(default)]
    z_threshold: Option<f64>,
    #[serde(default)]
    min_start_fraction: Option<f64>,
}

#[derive(Serialize)]
struct WasmLineageScreenScore {
    lineage: String,
    eggman_crosswalk: Option<String>,
    matched_defining_alleles: usize,
    total_defining_alleles: usize,
    mean_matched_af: f64,
}

#[derive(Serialize)]
struct WasmVariantScreenReport {
    schema_version: String,
    profile_pack: String,
    pack_version: String,
    n_unmodeled_coding_variants: usize,
    top_matching_profiles: Vec<WasmLineageScreenScore>,
}

#[wasm_bindgen]
pub fn bircon_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// Table-level primer cliff & scheme detector for client-side screening in `brc-surveillance`.
#[wasm_bindgen]
pub fn primers_from_table_json(input_json: &str) -> Result<JsValue, JsValue> {
    let inp: WasmPrimerInput = serde_json::from_str(input_json)
        .map_err(|e| JsValue::from_str(&format!("Invalid primer table JSON: {}", e)))?;

    let mut dummy_refs = BTreeMap::new();
    let mut arrays = Vec::with_capacity(inp.contigs.len());
    for c in inp.contigs {
        dummy_refs.insert(c.contig.clone(), Vec::new());
        arrays.push((c.contig, c.s_fwd, c.s_rev, c.depth));
    }

    let mut bed_lib: BTreeMap<String, Vec<BedPrimerInterval>> = BTreeMap::new();
    for (name, txt) in &inp.beds {
        bed_lib.insert(name.clone(), parse_primer_bed(txt, &dummy_refs));
    }

    let mut params = PrimerDetectParams::default();
    if let Some(z) = inp.z_threshold {
        params.z_threshold = z;
    }
    if let Some(sf) = inp.min_start_fraction {
        params.min_start_fraction = sf;
    }

    let report = detect_cliffs_and_scheme_from_arrays(&arrays, &bed_lib, &params);
    serde_wasm_bindgen::to_value(&report)
        .map_err(|e| JsValue::from_str(&format!("Serialization error: {}", e)))
}

/// Lightweight client-side variant-table barcode screen (scores diagnostic allele presence and
/// counts unmodeled variants without running combinatorial MDL optimization in the browser).
#[wasm_bindgen]
pub fn screen_variant_table_json(
    variant_table: &str,
    sidecar_json: &str,
) -> Result<JsValue, JsValue> {
    let sidecar: BarcodeSidecar = serde_json::from_str(sidecar_json)
        .map_err(|e| JsValue::from_str(&format!("Invalid sidecar JSON: {}", e)))?;
    let (obs_by_contig, _, _, _) =
        crate::demix::observations_from_variant_table_str(variant_table, &sidecar, 100)
            .map_err(|e| JsValue::from_str(&format!("Variant table error: {}", e)))?;

    let mut n_unmodeled = 0usize;
    let mut scores = Vec::new();

    if let Some(cmat) = sidecar.contigs.first() {
        if let Some(obs) = obs_by_contig.get(&cmat.contig) {
            let mut hit_cnt = vec![0usize; cmat.lineages.len()];
            let mut af_sum = vec![0.0f64; cmat.lineages.len()];
            for s in obs {
                let af = (s.alt_count as f64) / (s.depth.max(1) as f64);
                if s.lineage_indices.is_empty() && af >= 0.10 {
                    n_unmodeled += 1;
                }
                if af >= 0.05 {
                    for &l in &s.lineage_indices {
                        if l < cmat.lineages.len() {
                            hit_cnt[l] += 1;
                            af_sum[l] += af;
                        }
                    }
                }
            }
            for (i, lin) in cmat.lineages.iter().enumerate() {
                let mean_af = if hit_cnt[i] > 0 {
                    ((af_sum[i] / (hit_cnt[i] as f64)) * 1e4).round() / 1e4
                } else {
                    0.0
                };
                scores.push(WasmLineageScreenScore {
                    lineage: lin.id.clone(),
                    eggman_crosswalk: lin.eggman_crosswalk.clone(),
                    matched_defining_alleles: hit_cnt[i],
                    total_defining_alleles: lin.n_defining_alleles,
                    mean_matched_af: mean_af,
                });
            }
            scores.sort_by(|a, b| b.matched_defining_alleles.cmp(&a.matched_defining_alleles));
        }
    }

    let rep = WasmVariantScreenReport {
        schema_version: "bircon-wasm-screen/1".to_string(),
        profile_pack: sidecar.provenance.profile_pack,
        pack_version: sidecar.provenance.pack_version,
        n_unmodeled_coding_variants: n_unmodeled,
        top_matching_profiles: scores,
    };
    serde_wasm_bindgen::to_value(&rep)
        .map_err(|e| JsValue::from_str(&format!("Serialization error: {}", e)))
}
