//! WASM target (`wasm32-unknown-unknown`) and pure-Rust table-level screening helpers:
//! 1. `primers_from_table_str` / `primers_from_table_json`: cliff & BED-scheme screening from
//!    pre-aggregated start/depth arrays (falling back to embedded BED schemes when `beds` is empty).
//! 2. `screen_variant_table_str` / `screen_variant_table_json`: quick diagnostic barcode site
//!    coverage, unmodeled coding variant counting, and multi-segment allele-sharing rollup over a
//!    variant table (explicitly NOT running combinatorial MDL search in the browser per Design B).

use anyhow::{anyhow, bail, Result};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
#[cfg(target_arch = "wasm32")]
use wasm_bindgen::prelude::*;

use crate::pack::{canonical_contig_alias_names, BarcodeSidecar};
use crate::primers::{
    default_bed_library, detect_cliffs_and_scheme_from_arrays, parse_primer_bed, BedPrimerInterval,
    PrimerDetectParams, PrimerReport,
};

#[derive(Debug, Clone, Deserialize)]
struct WasmContigStartTable {
    contig: String,
    s_fwd: Vec<u32>,
    s_rev: Vec<u32>,
    depth: Vec<u32>,
}

#[derive(Debug, Clone, Deserialize)]
struct WasmPrimerInput {
    contigs: Vec<WasmContigStartTable>,
    #[serde(default)]
    beds: BTreeMap<String, String>,
    #[serde(default)]
    z_threshold: Option<f64>,
    #[serde(default)]
    min_start_fraction: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WasmLineageScreenScore {
    pub lineage: String,
    pub eggman_crosswalk: Option<String>,
    pub matched_defining_alleles: usize,
    pub total_defining_alleles: usize,
    pub mean_matched_af: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WasmVariantScreenReport {
    pub schema_version: String,
    pub profile_pack: String,
    pub pack_version: String,
    pub n_unmodeled_coding_variants: usize,
    pub top_matching_profiles: Vec<WasmLineageScreenScore>,
}

#[cfg_attr(target_arch = "wasm32", wasm_bindgen)]
pub fn bircon_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// Pure-Rust table-level primer cliff & scheme detector (compiled unconditionally on native and WASM).
pub fn primers_from_table_str(input_json: &str) -> Result<PrimerReport> {
    let inp: WasmPrimerInput = serde_json::from_str(input_json)
        .map_err(|e| anyhow!("Invalid primer table JSON: {}", e))?;

    let mut dummy_refs = BTreeMap::new();
    let mut arrays = Vec::with_capacity(inp.contigs.len());
    for c in inp.contigs {
        if c.s_fwd.len() != c.depth.len() || c.s_rev.len() != c.depth.len() {
            bail!(
                "Contig '{}' array length mismatch: s_fwd={}, s_rev={}, depth={}",
                c.contig,
                c.s_fwd.len(),
                c.s_rev.len(),
                c.depth.len()
            );
        }
        dummy_refs.insert(c.contig.clone(), Vec::new());
        arrays.push((c.contig, c.s_fwd, c.s_rev, c.depth));
    }

    let bed_lib: BTreeMap<String, Vec<BedPrimerInterval>> = if inp.beds.is_empty() {
        default_bed_library(&dummy_refs)
    } else {
        let mut custom = BTreeMap::new();
        for (name, txt) in &inp.beds {
            custom.insert(name.clone(), parse_primer_bed(txt, &dummy_refs));
        }
        custom
    };

    let mut params = PrimerDetectParams::default();
    if let Some(z) = inp.z_threshold {
        if !(z.is_finite() && z > 0.0) {
            bail!("z_threshold must be finite and > 0.0 (got {})", z);
        }
        params.z_threshold = z;
    }
    if let Some(sf) = inp.min_start_fraction {
        if !(sf.is_finite() && sf > 0.0 && sf <= 1.0) {
            bail!(
                "min_start_fraction must be finite and in (0.0, 1.0] (got {})",
                sf
            );
        }
        params.min_start_fraction = sf;
    }

    Ok(detect_cliffs_and_scheme_from_arrays(&arrays, &bed_lib, &params))
}

fn resolve_multi_token_contig(raw: &str, known_names: &[String]) -> String {
    for tok in raw.split('|') {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        let cand = canonical_contig_alias_names(t, known_names.iter().map(String::as_str));
        if known_names.iter().any(|k| k == &cand) {
            return cand;
        }
    }
    canonical_contig_alias_names(raw.trim(), known_names.iter().map(String::as_str))
}

fn is_explicitly_noncoding(consequence: Option<&str>) -> bool {
    consequence
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .is_some_and(|s| s.to_ascii_lowercase().starts_with("noncoding"))
}

fn count_unmodeled_coding_variants(
    variant_table: &str,
    sidecar: &BarcodeSidecar,
    known_names: &[String],
    fallback_depth: u32,
) -> Result<usize> {
    type ContigCodingMeta = (u32, u32, BTreeSet<(u32, char)>);
    let mut meta_by_contig: HashMap<String, ContigCodingMeta> = HashMap::new();
    for cmat in &sidecar.contigs {
        let canon = resolve_multi_token_contig(&cmat.contig, known_names);
        let entry = meta_by_contig
            .entry(canon)
            .or_insert_with(|| (cmat.coding_start, cmat.coding_end, BTreeSet::new()));
        entry.0 = entry.0.min(cmat.coding_start);
        entry.1 = entry.1.max(cmat.coding_end);
        for s in &cmat.sites {
            if !s.lineage_indices.is_empty() {
                entry.2.insert((s.pos, s.alt_base.to_ascii_uppercase()));
            }
        }
    }

    let mut sub_calls: HashMap<(String, u32, char), (u32, u32)> = HashMap::new();
    let mut indel_calls: HashMap<(String, u32, String), (u32, u32)> = HashMap::new();
    let trimmed = variant_table.trim();

    if trimmed.starts_with('{') {
        #[derive(Deserialize)]
        struct LiteCallVar {
            contig: String,
            pos: u32,
            #[serde(default)]
            positions: Vec<u32>,
            variant_type: String,
            ref_allele: String,
            alt_allele: String,
            alt_depth: u32,
            depth: u32,
            #[serde(default)]
            primary_consequence: Option<String>,
        }
        #[derive(Deserialize)]
        struct LiteReport {
            variants: Vec<LiteCallVar>,
        }
        let rep: LiteReport = serde_json::from_str(trimmed)
            .map_err(|e| anyhow!("Variant table JSON error: {}", e))?;
        for v in rep.variants {
            if is_explicitly_noncoding(v.primary_consequence.as_deref()) {
                continue;
            }
            let canon = resolve_multi_token_contig(&v.contig, known_names);
            let dp = v.depth;
            let ad = v.alt_depth.min(dp);
            match v.variant_type.as_str() {
                "SNV" | "MNM" | "SPLIT_CODON_MNM" => {
                    let rb = v.ref_allele.as_bytes();
                    let ab = v.alt_allele.as_bytes();
                    if rb.len() == ab.len() {
                        for off in 0..rb.len() {
                            let p = if v.positions.len() == rb.len() {
                                v.positions[off]
                            } else {
                                v.pos + (off as u32)
                            };
                            let rc = (rb[off] as char).to_ascii_uppercase();
                            let ac = (ab[off] as char).to_ascii_uppercase();
                            if rc != ac && matches!(ac, 'A' | 'C' | 'G' | 'T') {
                                let ent = sub_calls.entry((canon.clone(), p, ac)).or_insert((0, 0));
                                ent.1 = ent.1.max(dp);
                                ent.0 = ent.0.saturating_add(ad).min(ent.1);
                            }
                        }
                    }
                }
                "INS" | "DEL" => {
                    let coding_pos = if v.variant_type == "DEL" {
                        v.pos.saturating_add(1)
                    } else {
                        v.pos
                    };
                    let ent = indel_calls
                        .entry((canon, coding_pos, v.alt_allele.to_ascii_uppercase()))
                        .or_insert((0, 0));
                    ent.1 = ent.1.max(dp);
                    ent.0 = ent.0.saturating_add(ad).min(ent.1);
                }
                _ => {}
            }
        }
    } else {
        let mut lines = trimmed
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
        let Some(hdr_line) = lines.next() else {
            bail!("Empty variant TSV");
        };
        let hdr: Vec<String> = hdr_line
            .split('\t')
            .map(|s| s.trim().to_ascii_uppercase())
            .collect();
        let idx_reg = hdr
            .iter()
            .position(|h| h == "REGION" || h == "CONTIG" || h == "CHROM")
            .unwrap_or(0);
        let idx_pos = hdr
            .iter()
            .position(|h| h == "POS" || h == "POSITION")
            .unwrap_or(1);
        let idx_positions = hdr.iter().position(|h| h == "POSITIONS");
        let idx_vtype = hdr.iter().position(|h| h == "VARIANT_TYPE");
        let idx_ref = hdr.iter().position(|h| h == "REF").unwrap_or(2);
        let idx_alt = hdr.iter().position(|h| h == "ALT").unwrap_or(3);
        let idx_ad = hdr
            .iter()
            .position(|h| h == "ALT_DP" || h == "ALT_COUNT");
        let idx_dp = hdr
            .iter()
            .position(|h| h == "DP" || h == "TOTAL_DP" || h == "DEPTH");
        let idx_af = hdr.iter().position(|h| h == "ALT_FREQ" || h == "AF");
        let idx_prim_aa = hdr.iter().position(|h| h == "PRIMARY_AA");

        let min_req_idx = idx_reg.max(idx_pos).max(idx_ref).max(idx_alt);
        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() <= min_req_idx {
                continue;
            }
            if is_explicitly_noncoding(idx_prim_aa.and_then(|i| cols.get(i).copied())) {
                continue;
            }
            let Ok(pos) = cols[idx_pos].trim().parse::<u32>() else {
                continue;
            };
            let canon = resolve_multi_token_contig(cols[idx_reg].trim(), known_names);
            let r_str = cols[idx_ref].trim();
            let a_str = cols[idx_alt].trim();
            let vtype = idx_vtype
                .and_then(|i| cols.get(i))
                .map(|s| s.trim())
                .unwrap_or("");
            let dp = idx_dp
                .and_then(|i| cols.get(i))
                .and_then(|s| s.trim().parse::<u32>().ok())
                .unwrap_or(fallback_depth);
            let ad = if let Some(iad) = idx_ad {
                cols.get(iad)
                    .and_then(|s| s.trim().parse::<u32>().ok())
                    .unwrap_or(0)
                    .min(dp)
            } else if let Some(iaf) = idx_af {
                let af = cols
                    .get(iaf)
                    .and_then(|s| s.trim().parse::<f64>().ok())
                    .unwrap_or(0.0);
                if af.is_finite() && af > 0.0 {
                    ((af * (dp as f64)).round() as u32).min(dp)
                } else {
                    0
                }
            } else {
                0
            };

            if vtype == "INS" || vtype == "DEL" || a_str.contains('+') || a_str.contains('-') {
                let is_del = vtype == "DEL" || a_str.contains('-');
                let coding_pos = if is_del { pos.saturating_add(1) } else { pos };
                let ent = indel_calls
                    .entry((canon, coding_pos, a_str.to_ascii_uppercase()))
                    .or_insert((0, 0));
                ent.1 = ent.1.max(dp);
                ent.0 = ent.0.saturating_add(ad).min(ent.1);
                continue;
            }

            let rb = r_str.as_bytes();
            let ab = a_str.as_bytes();
            if rb.len() != ab.len() {
                continue;
            }
            let parsed_positions: Vec<u32> = idx_positions
                .and_then(|i| cols.get(i))
                .map(|s| {
                    s.split(',')
                        .filter_map(|tok| tok.trim().parse::<u32>().ok())
                        .collect()
                })
                .unwrap_or_default();

            for off in 0..rb.len() {
                let p = if parsed_positions.len() == rb.len() {
                    parsed_positions[off]
                } else {
                    pos + (off as u32)
                };
                let rc = (rb[off] as char).to_ascii_uppercase();
                let ac = (ab[off] as char).to_ascii_uppercase();
                if rc != ac && matches!(ac, 'A' | 'C' | 'G' | 'T') {
                    let ent = sub_calls.entry((canon.clone(), p, ac)).or_insert((0, 0));
                    ent.1 = ent.1.max(dp);
                    ent.0 = ent.0.saturating_add(ad).min(ent.1);
                }
            }
        }
    }

    let mut n_unmodeled = 0usize;
    for ((contig, pos, alt_base), (ad, dp)) in sub_calls {
        let Some((c_start, c_end, modeled)) = meta_by_contig.get(&contig) else {
            continue;
        };
        if pos < *c_start || pos > *c_end || dp == 0 {
            continue;
        }
        let af = (ad as f64) / (dp as f64);
        if af >= 0.10 && !modeled.contains(&(pos, alt_base)) {
            n_unmodeled += 1;
        }
    }
    for ((contig, pos, _alt_indel), (ad, dp)) in indel_calls {
        let Some((c_start, c_end, _)) = meta_by_contig.get(&contig) else {
            continue;
        };
        if pos < *c_start || pos > *c_end || dp == 0 {
            continue;
        }
        let af = (ad as f64) / (dp as f64);
        if af >= 0.10 {
            n_unmodeled += 1;
        }
    }

    Ok(n_unmodeled)
}

/// Pure-Rust variant-table barcode screen (compiled unconditionally on native and WASM).
/// Counts unmodeled coding variants (`AF >= 0.10`) directly from input calls and rolls up
/// diagnostic allele matches across all contigs/segments keyed by `lin.id`.
pub fn screen_variant_table_str(
    variant_table: &str,
    sidecar_json: &str,
) -> Result<WasmVariantScreenReport> {
    let sidecar: BarcodeSidecar = serde_json::from_str(sidecar_json)
        .map_err(|e| anyhow!("Invalid sidecar JSON: {}", e))?;
    let table_obs =
        crate::demix::observations_from_variant_table_str(variant_table, &sidecar, 100)?;

    let known_names: Vec<String> = sidecar
        .contigs
        .iter()
        .map(|c| {
            canonical_contig_alias_names(
                &c.contig,
                sidecar.contigs.iter().map(|x| x.contig.as_str()),
            )
        })
        .collect();

    let n_unmodeled =
        count_unmodeled_coding_variants(variant_table, &sidecar, &known_names, 100)?;

    #[derive(Default)]
    struct LineageRollup {
        eggman_crosswalk: Option<String>,
        matched_defining_alleles: usize,
        total_defining_alleles: usize,
        af_sum: f64,
    }

    let mut rollup: BTreeMap<String, LineageRollup> = BTreeMap::new();

    for cmat in &sidecar.contigs {
        let canon_key = resolve_multi_token_contig(&cmat.contig, &known_names);
        let obs_opt = table_obs
            .obs_by_contig
            .get(&cmat.contig)
            .or_else(|| table_obs.obs_by_contig.get(&canon_key));

        let mut hit_cnt = vec![0usize; cmat.lineages.len()];
        let mut af_sum = vec![0.0f64; cmat.lineages.len()];
        if let Some(obs) = obs_opt {
            for s in obs {
                if s.depth == 0 {
                    continue;
                }
                let af = (s.alt_count as f64) / (s.depth as f64);
                if af >= 0.05 {
                    for &l in &s.lineage_indices {
                        if l < cmat.lineages.len() {
                            hit_cnt[l] += 1;
                            af_sum[l] += af;
                        }
                    }
                }
            }
        }

        for (i, lin) in cmat.lineages.iter().enumerate() {
            let acc = rollup.entry(lin.id.clone()).or_default();
            if acc.eggman_crosswalk.is_none() {
                acc.eggman_crosswalk = lin.eggman_crosswalk.clone();
            }
            acc.matched_defining_alleles += hit_cnt[i];
            acc.total_defining_alleles += lin.n_defining_alleles;
            acc.af_sum += af_sum[i];
        }
    }

    let mut scores: Vec<WasmLineageScreenScore> = rollup
        .into_iter()
        .map(|(lineage, acc)| {
            let mean_af = if acc.matched_defining_alleles > 0 {
                ((acc.af_sum / (acc.matched_defining_alleles as f64)) * 1e4).round() / 1e4
            } else {
                0.0
            };
            WasmLineageScreenScore {
                lineage,
                eggman_crosswalk: acc.eggman_crosswalk,
                matched_defining_alleles: acc.matched_defining_alleles,
                total_defining_alleles: acc.total_defining_alleles,
                mean_matched_af: mean_af,
            }
        })
        .collect();

    scores.sort_by(|a, b| {
        b.matched_defining_alleles
            .cmp(&a.matched_defining_alleles)
            .then_with(|| b.mean_matched_af.total_cmp(&a.mean_matched_af))
            .then_with(|| a.total_defining_alleles.cmp(&b.total_defining_alleles))
            .then_with(|| a.lineage.cmp(&b.lineage))
    });

    Ok(WasmVariantScreenReport {
        schema_version: "bircon-wasm-screen/1".to_string(),
        profile_pack: sidecar.provenance.profile_pack,
        pack_version: sidecar.provenance.pack_version,
        n_unmodeled_coding_variants: n_unmodeled,
        top_matching_profiles: scores,
    })
}

/// Table-level primer cliff & scheme detector for client-side screening in `brc-surveillance`.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn primers_from_table_json(input_json: &str) -> Result<JsValue, JsValue> {
    let report =
        primers_from_table_str(input_json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    serde_wasm_bindgen::to_value(&report)
        .map_err(|e| JsValue::from_str(&format!("Serialization error: {}", e)))
}

/// Lightweight client-side variant-table barcode screen (scores diagnostic allele presence and
/// counts unmodeled variants without running combinatorial MDL optimization in the browser).
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn screen_variant_table_json(
    variant_table: &str,
    sidecar_json: &str,
) -> Result<JsValue, JsValue> {
    let rep = screen_variant_table_str(variant_table, sidecar_json)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    serde_wasm_bindgen::to_value(&rep)
        .map_err(|e| JsValue::from_str(&format!("Serialization error: {}", e)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{
        ContigBarcodeMatrix, DiagnosticAlleleRow, LineageEntry, SidecarProvenance,
    };

    #[test]
    fn test_primers_from_table_length_validation_and_embedded_bed_fallback() {
        let bad_json = serde_json::json!({
            "contigs": [{
                "contig": "NC_045512.2",
                "s_fwd": [0, 10, 0],
                "s_rev": [0, 0],
                "depth": [10, 10, 10]
            }]
        })
        .to_string();
        let err = primers_from_table_str(&bad_json).unwrap_err();
        assert!(
            err.to_string().contains("length mismatch"),
            "unexpected error: {}",
            err
        );

        // Build synthetic 29,903-nt start/depth arrays with cliffs at ARTIC v4.1 primer 5' sites
        // without passing `beds` — verifying `default_bed_library` fallback!
        let len = 29_903usize;
        let mut dummy_refs = BTreeMap::new();
        dummy_refs.insert("NC_045512.2".to_string(), Vec::new());
        let default_beds = default_bed_library(&dummy_refs);
        let artic_v41 = default_beds
            .get("artic_v4.1")
            .expect("embedded artic_v4.1 BED must exist");

        let mut s_fwd = vec![0u32; len];
        let mut s_rev = vec![0u32; len];
        let depth = vec![80u32; len];
        for bp in artic_v41 {
            if bp.strand == '+' && (bp.start as usize) <= len {
                s_fwd[(bp.start - 1) as usize] += 40;
            } else if bp.strand == '-' && (bp.end as usize) <= len {
                s_rev[(bp.end - 1) as usize] += 40;
            }
        }

        let ok_json = serde_json::json!({
            "contigs": [{
                "contig": "NC_045512.2",
                "s_fwd": s_fwd,
                "s_rev": s_rev,
                "depth": depth
            }]
        })
        .to_string();
        let rep = primers_from_table_str(&ok_json).expect("primers_from_table_str should succeed");
        assert_eq!(rep.primer_scheme_inferred, "artic_v4.1");
        assert_eq!(rep.primer_state, "intact_untrimmed");
        assert_eq!(rep.library_structure_inferred, "tiled_amplicon");
    }

    #[test]
    fn test_screen_variant_table_unmodeled_coding_and_multisegment_rollup() {
        let sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "pack_profiles".to_string(),
            pathogen_name: "influenza_a_8seg".to_string(),
            is_segmented: true,
            forbid_intra_segment_recomb: true,
            provenance: SidecarProvenance {
                profile_pack: "flu_h5n1_test".to_string(),
                pack_version: "0.2.0".to_string(),
                snapshot_date: "2026-12-01".to_string(),
                designation_release: None,
                usher_tree_date: None,
                input_sha256: BTreeMap::new(),
                matrix_sha256: "0".repeat(64),
            },
            contigs: vec![
                ContigBarcodeMatrix {
                    contig: "HA".to_string(),
                    length: 1704,
                    coding_start: 10,
                    coding_end: 1690,
                    total_lineages_searched: 3,
                    invariant_coding_sites: 1600,
                    lineages: vec![
                        LineageEntry {
                            id: "B3.13".to_string(),
                            category: "genoflu".to_string(),
                            eggman_crosswalk: Some("B3.13".to_string()),
                            member_profiles: vec!["B3.13".to_string()],
                            n_defining_alleles: 2,
                        },
                        LineageEntry {
                            id: "D1.1".to_string(),
                            category: "genoflu".to_string(),
                            eggman_crosswalk: Some("D1.1".to_string()),
                            member_profiles: vec!["D1.1".to_string()],
                            n_defining_alleles: 2,
                        },
                        LineageEntry {
                            id: "A3".to_string(),
                            category: "genoflu".to_string(),
                            eggman_crosswalk: None,
                            member_profiles: vec!["A3".to_string()],
                            n_defining_alleles: 3,
                        },
                    ],
                    sites: vec![
                        DiagnosticAlleleRow {
                            pos: 120,
                            ref_base: 'A',
                            alt_base: 'G',
                            lineage_indices: vec![0],
                        },
                        DiagnosticAlleleRow {
                            pos: 300,
                            ref_base: 'C',
                            alt_base: 'T',
                            lineage_indices: vec![1, 2],
                        },
                    ],
                },
                ContigBarcodeMatrix {
                    contig: "PB2".to_string(),
                    length: 2280,
                    coding_start: 10,
                    coding_end: 2270,
                    total_lineages_searched: 3,
                    invariant_coding_sites: 2200,
                    lineages: vec![
                        LineageEntry {
                            id: "B3.13".to_string(),
                            category: "genoflu".to_string(),
                            eggman_crosswalk: Some("B3.13".to_string()),
                            member_profiles: vec!["B3.13".to_string()],
                            n_defining_alleles: 2,
                        },
                        LineageEntry {
                            id: "D1.1".to_string(),
                            category: "genoflu".to_string(),
                            eggman_crosswalk: Some("D1.1".to_string()),
                            member_profiles: vec!["D1.1".to_string()],
                            n_defining_alleles: 2,
                        },
                        LineageEntry {
                            id: "A3".to_string(),
                            category: "genoflu".to_string(),
                            eggman_crosswalk: None,
                            member_profiles: vec!["A3".to_string()],
                            n_defining_alleles: 3,
                        },
                    ],
                    sites: vec![
                        DiagnosticAlleleRow {
                            pos: 500,
                            ref_base: 'G',
                            alt_base: 'A',
                            lineage_indices: vec![0],
                        },
                        DiagnosticAlleleRow {
                            pos: 1880,
                            ref_base: 'G',
                            alt_base: 'A',
                            lineage_indices: vec![0],
                        },
                    ],
                },
            ],
            constellations: Vec::new(),
        };

        let sidecar_json = serde_json::to_string(&sidecar).unwrap();
        // Include:
        // - HA:120 A>G (modeled B3.13, AF=1.0)
        // - PB2:500 G>A (modeled B3.13 on 2nd segment!, AF=0.90)
        // - PB2:1880 G>A (modeled B3.13 on 2nd segment!, AF=0.90)
        // - HA:300 C>T (modeled D1.1 & A3 tie at 1 hit, AF=0.20)
        // - PB2:900 A>C (UNMODELED coding SNV at AF=0.25 >= 0.10 -> counted!)
        // - HA:600 G>T (unmodeled coding SNV at AF=0.05 < 0.10 -> NOT counted)
        // - HA:5 A>T (unmodeled UTR SNV pos 5 < coding_start=10 at AF=0.80 -> NOT counted)
        let tsv = "\
REGION\tPOS\tREF\tALT\tALT_DP\tDP
HA\t120\tA\tG\t100\t100
PB2\t500\tG\tA\t90\t100
PB2\t1880\tG\tA\t90\t100
HA\t300\tC\tT\t20\t100
PB2\t900\tA\tC\t25\t100
HA\t600\tG\tT\t5\t100
HA\t5\tA\tT\t80\t100
";

        let rep = screen_variant_table_str(tsv, &sidecar_json).unwrap();
        assert_eq!(rep.n_unmodeled_coding_variants, 1);
        assert_eq!(rep.top_matching_profiles.len(), 3);

        // B3.13 matches 1 allele on HA + 2 alleles on PB2 = 3 / 4 total across segments!
        assert_eq!(rep.top_matching_profiles[0].lineage, "B3.13");
        assert_eq!(rep.top_matching_profiles[0].matched_defining_alleles, 3);
        assert_eq!(rep.top_matching_profiles[0].total_defining_alleles, 4);

        // D1.1 and A3 both match 1 allele at AF=0.20, but D1.1 has fewer total_defining_alleles (4 vs 6)
        assert_eq!(rep.top_matching_profiles[1].lineage, "D1.1");
        assert_eq!(rep.top_matching_profiles[1].matched_defining_alleles, 1);
        assert_eq!(rep.top_matching_profiles[1].total_defining_alleles, 4);
        assert_eq!(rep.top_matching_profiles[2].lineage, "A3");
        assert_eq!(rep.top_matching_profiles[2].total_defining_alleles, 6);
    }
}
