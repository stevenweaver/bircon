mod common;

use common::{
    BgzfBamBuilder, SyntheticH5n1Fixture, SyntheticSc2Fixture, TempWorkspace, CIGAR_M, FLU_SEGMENTS,
};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::PathBuf;

use bircon::demix::{demix_from_bam, DemixParams};
use bircon::pack::load_pack_and_ref;
use bircon::phasing::CisTransVerdict;

#[derive(Debug, Clone, Default)]
struct YamlAttrSpec {
    required: bool,
    multivalued: bool,
    inlined: bool,
    range: String,
}

#[derive(Debug, Clone)]
struct TsFieldSpec {
    optional: bool,
    raw_type: String,
}

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("workspace root")
        .to_path_buf()
}

/// Pure-Rust parser for LinkML `classes:` in `integration/sample_mixture_results.yaml`.
fn parse_linkml_yaml_classes(yaml_text: &str) -> BTreeMap<String, BTreeMap<String, YamlAttrSpec>> {
    let mut classes: BTreeMap<String, BTreeMap<String, YamlAttrSpec>> = BTreeMap::new();
    let mut in_classes = false;
    let mut cur_class: Option<String> = None;
    let mut in_attributes = false;
    let mut cur_attr: Option<String> = None;

    for raw_line in yaml_text.lines() {
        let trimmed_end = raw_line.trim_end();
        let trimmed = trimmed_end.trim_start();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let indent = trimmed_end.len() - trimmed.len();

        if indent == 0 {
            in_classes = trimmed == "classes:";
            cur_class = None;
            in_attributes = false;
            cur_attr = None;
            continue;
        }
        if !in_classes {
            continue;
        }

        if indent == 2 && trimmed.ends_with(':') {
            let cname = trimmed.trim_end_matches(':').trim().to_string();
            classes.entry(cname.clone()).or_default();
            cur_class = Some(cname);
            in_attributes = false;
            cur_attr = None;
        } else if indent == 4 && cur_class.is_some() {
            in_attributes = trimmed == "attributes:";
            cur_attr = None;
        } else if indent == 6 && in_attributes && trimmed.ends_with(':') {
            let aname = trimmed.trim_end_matches(':').trim().to_string();
            if let Some(ref cname) = cur_class {
                classes
                    .get_mut(cname)
                    .unwrap()
                    .entry(aname.clone())
                    .or_default();
            }
            cur_attr = Some(aname);
        } else if indent == 8 && in_attributes {
            if let (Some(ref cname), Some(ref aname)) = (&cur_class, &cur_attr) {
                if let Some((k, v)) = trimmed.split_once(':') {
                    let key = k.trim();
                    let val = v.trim().trim_matches('"').trim_matches('\'');
                    let spec = classes.get_mut(cname).unwrap().get_mut(aname).unwrap();
                    match key {
                        "required" => spec.required = val == "true",
                        "multivalued" => spec.multivalued = val == "true",
                        "inlined" => spec.inlined = val == "true",
                        "range" => spec.range = val.to_string(),
                        _ => {}
                    }
                }
            }
        }
    }
    classes
}

/// Pure-Rust parser for `export interface <Name> { ... }` blocks in `integration/sampleMixtureResults.ts`.
fn parse_typescript_interfaces(ts_text: &str) -> BTreeMap<String, BTreeMap<String, TsFieldSpec>> {
    let mut interfaces: BTreeMap<String, BTreeMap<String, TsFieldSpec>> = BTreeMap::new();
    let mut cur_iface: Option<String> = None;
    let mut cur_field_buf = String::new();

    for raw_line in ts_text.lines() {
        let line = raw_line.split("//").next().unwrap_or("").trim();
        if line.is_empty()
            || line.starts_with("/*")
            || line.starts_with('*')
            || line.starts_with("*/")
        {
            continue;
        }
        if let Some(rest) = line.strip_prefix("export interface ") {
            let iname = rest
                .split('{')
                .next()
                .unwrap_or(rest)
                .trim()
                .to_string();
            if iname != "BirconWasmBindings" {
                interfaces.entry(iname.clone()).or_default();
                cur_iface = Some(iname);
                cur_field_buf.clear();
            }
            continue;
        }
        let Some(ref iname) = cur_iface else {
            continue;
        };
        if line == "}" {
            cur_iface = None;
            cur_field_buf.clear();
            continue;
        }
        cur_field_buf.push(' ');
        cur_field_buf.push_str(line);
        if line.ends_with(';') {
            let stmt = cur_field_buf.trim().trim_end_matches(';').trim();
            if let Some((lhs, rhs)) = stmt.split_once(':') {
                let lhs_t = lhs.trim();
                let optional = lhs_t.ends_with('?');
                let fname = lhs_t.trim_end_matches('?').trim().to_string();
                interfaces.get_mut(iname).unwrap().insert(
                    fname,
                    TsFieldSpec {
                        optional,
                        raw_type: rhs.trim().to_string(),
                    },
                );
            }
            cur_field_buf.clear();
        }
    }
    interfaces
}

fn validate_json_against_linkml_class(
    val: &Value,
    class_name: &str,
    classes: &BTreeMap<String, BTreeMap<String, YamlAttrSpec>>,
    simple_dict_classes: &BTreeSet<String>,
    path_ctx: &str,
) {
    let obj = val
        .as_object()
        .unwrap_or_else(|| panic!("{} ({}) must be a JSON object, got {}", path_ctx, class_name, val));
    let spec_map = classes
        .get(class_name)
        .unwrap_or_else(|| panic!("Missing LinkML class `{}`", class_name));

    // 1. Every key present in serialized Rust JSON MUST be declared in LinkML YAML (and TS)
    for (k, v) in obj {
        assert_ne!(
            k, "breakpoint_ci",
            "Legacy v0.1.0 field `breakpoint_ci` found at {}",
            path_ctx
        );
        let attr = spec_map.get(k).unwrap_or_else(|| {
            panic!(
                "JSON field `{}.{}` (class `{}`) is missing from sample_mixture_results.yaml",
                path_ctx, k, class_name
            )
        });
        if v.is_null() {
            assert!(
                !attr.required,
                "Required field `{}.{}` serialized as null",
                path_ctx, k
            );
            continue;
        }

        let child_ctx = format!("{}.{}", path_ctx, k);
        if simple_dict_classes.contains(&attr.range) {
            // LinkML SimpleDict (`multivalued: true, inlined: true` over 2-attr identifier+value class)
            // serializes in JSON / TypeScript `Record<string, V>` as a JSON object map!
            let map_obj = v
                .as_object()
                .unwrap_or_else(|| panic!("{} SimpleDict `{}` must be JSON object", child_ctx, attr.range));
            let dict_spec = &classes[&attr.range];
            let val_range = dict_spec
                .values()
                .find(|s| s.range != "string" || dict_spec.values().all(|x| x.range == "string"))
                .map(|s| s.range.as_str())
                .unwrap_or("string");
            for (mk, mv) in map_obj {
                assert!(!mk.is_empty());
                if attr.range == "SegmentThetaEntry" || val_range == "float" {
                    assert!(mv.is_number(), "{}[{}] must be float, got {}", child_ctx, mk, mv);
                } else {
                    assert!(mv.is_string(), "{}[{}] must be string, got {}", child_ctx, mk, mv);
                }
            }
        } else if attr.multivalued {
            let arr = v
                .as_array()
                .unwrap_or_else(|| panic!("{} must be JSON array, got {}", child_ctx, v));
            for (idx, item) in arr.iter().enumerate() {
                let item_ctx = format!("{}[{}]", child_ctx, idx);
                if classes.contains_key(&attr.range) {
                    validate_json_against_linkml_class(
                        item,
                        &attr.range,
                        classes,
                        simple_dict_classes,
                        &item_ctx,
                    );
                } else {
                    validate_scalar_range(item, &attr.range, &item_ctx);
                }
            }
        } else if classes.contains_key(&attr.range) {
            validate_json_against_linkml_class(
                v,
                &attr.range,
                classes,
                simple_dict_classes,
                &child_ctx,
            );
        } else {
            validate_scalar_range(v, &attr.range, &child_ctx);
        }
    }

    // 2. Every `required: true` attribute in LinkML YAML MUST be present and non-null in Rust JSON
    for (aname, aspec) in spec_map {
        if aspec.required {
            let v = obj.get(aname).unwrap_or_else(|| {
                panic!(
                    "Required LinkML field `{}.{}` (class `{}`) missing from serialized JSON",
                    path_ctx, aname, class_name
                )
            });
            assert!(
                !v.is_null(),
                "Required LinkML field `{}.{}` (class `{}`) is null",
                path_ctx,
                aname,
                class_name
            );
        }
    }
}

fn validate_scalar_range(v: &Value, range: &str, ctx: &str) {
    match range {
        "string" => assert!(v.is_string(), "{} expected string, got {}", ctx, v),
        "CisTransVerdict" => {
            let s = v.as_str().unwrap_or_else(|| panic!("{} expected enum string", ctx));
            assert!(
                matches!(s, "CLONAL" | "SAMPLE_MIXTURE" | "ISOLATE_MOSAIC" | "INDETERMINATE"),
                "{} invalid CisTransVerdict `{}`",
                ctx,
                s
            );
        }
        "integer" => assert!(
            v.is_i64() || v.is_u64(),
            "{} expected integer, got {}",
            ctx,
            v
        ),
        "float" => assert!(v.is_number(), "{} expected float, got {}", ctx, v),
        "boolean" => assert!(v.is_boolean(), "{} expected boolean, got {}", ctx, v),
        other => panic!("Unhandled LinkML scalar range `{}` at {}", other, ctx),
    }
}

#[test]
fn test_four_shape_sample_mixture_result_yaml_ts_rust_parity() {
    let root = workspace_root();
    let yaml_path = root.join("integration/sample_mixture_results.yaml");
    let ts_path = root.join("integration/sampleMixtureResults.ts");

    let yaml_text = fs::read_to_string(&yaml_path).expect("read sample_mixture_results.yaml");
    let ts_text = fs::read_to_string(&ts_path).expect("read sampleMixtureResults.ts");

    assert!(
        !yaml_text.contains("breakpoint_ci"),
        "sample_mixture_results.yaml must replace breakpoint_ci with breakpoints"
    );
    assert!(
        !ts_text.contains("breakpoint_ci"),
        "sampleMixtureResults.ts must replace breakpoint_ci with breakpoints"
    );

    let yaml_classes = parse_linkml_yaml_classes(&yaml_text);
    let ts_ifaces = parse_typescript_interfaces(&ts_text);

    // Verify LinkML SimpleDict helper classes exist for `SegmentConcordance` maps
    assert!(
        yaml_classes.contains_key("SegmentDonorEntry")
            && yaml_classes.contains_key("SegmentThetaEntry"),
        "LinkML schema must define SegmentDonorEntry and SegmentThetaEntry SimpleDict classes"
    );
    let seg_conc_yaml = &yaml_classes["SegmentConcordance"];
    assert_eq!(
        seg_conc_yaml["dominant_donors_by_segment"].range,
        "SegmentDonorEntry"
    );
    assert!(
        seg_conc_yaml["dominant_donors_by_segment"].multivalued
            && seg_conc_yaml["dominant_donors_by_segment"].inlined
    );
    assert_eq!(
        seg_conc_yaml["dominant_thetas_by_segment"].range,
        "SegmentThetaEntry"
    );
    assert!(
        seg_conc_yaml["dominant_thetas_by_segment"].multivalued
            && seg_conc_yaml["dominant_thetas_by_segment"].inlined
    );
    assert!(ts_ifaces["SegmentConcordance"]["dominant_donors_by_segment"]
        .raw_type
        .contains("Record<string, string>"));
    assert!(ts_ifaces["SegmentConcordance"]["dominant_thetas_by_segment"]
        .raw_type
        .contains("Record<string, number>"));

    // Verify 1:1 field-set parity across all shared domain classes between YAML and TypeScript
    let shared_classes = [
        "SampleMixtureResultsDataset",
        "SampleMixtureResult",
        "AbundanceEstimate",
        "CollapsedMarkerReason",
        "NearTieCompetitor",
        "ContigIdentifiability",
        "BreakpointInterval",
        "PhasingSummary",
        "PairPhasingEvidence",
        "SegmentMixtureResult",
        "SegmentConcordance",
        "MixtureProvenance",
    ];

    for cname in shared_classes {
        let y_fields: BTreeSet<String> = yaml_classes
            .get(cname)
            .unwrap_or_else(|| panic!("YAML missing class {}", cname))
            .keys()
            .cloned()
            .collect();
        let t_fields: BTreeSet<String> = ts_ifaces
            .get(cname)
            .unwrap_or_else(|| panic!("TypeScript missing interface {}", cname))
            .keys()
            .cloned()
            .collect();
        assert_eq!(
            y_fields, t_fields,
            "1:1 field mismatch between LinkML YAML and TypeScript on `{}`",
            cname
        );
        for (fname, y_spec) in &yaml_classes[cname] {
            if !y_spec.multivalued {
                let t_spec = &ts_ifaces[cname][fname];
                assert_eq!(
                    !y_spec.required, t_spec.optional,
                    "Optionality mismatch between LinkML YAML and TypeScript on `{}.{}`",
                    cname, fname
                );
            }
        }
    }

    // Verify key v0.2.0 (`bircon-sample-mixture/2`) additions exist on their respective classes
    assert!(yaml_classes["SampleMixtureResult"].contains_key("breakpoints"));
    assert!(yaml_classes["SampleMixtureResult"].contains_key("phasing_details"));
    assert!(yaml_classes["SegmentMixtureResult"].contains_key("breakpoints"));
    assert!(yaml_classes["PhasingSummary"].contains_key("breakpoints"));
    assert!(yaml_classes["ContigIdentifiability"].contains_key("coverage_assumed_from_median"));
    assert!(yaml_classes["MixtureProvenance"].contains_key("min_mapq"));
    assert!(yaml_classes["MixtureProvenance"].contains_key("workflow_trs_id"));
    assert!(yaml_classes["MixtureProvenance"].contains_key("workflow_version"));
    assert!(yaml_classes["MixtureProvenance"].contains_key("invocation_id"));

    // Now generate all 4 canonical `SampleMixtureResult` shapes from real `bircon` deconvolution runs!
    let ws = TempWorkspace::new("schema_parity_4shapes");
    let sc2_fix = SyntheticSc2Fixture::create(&ws);
    let sc2_loaded = load_pack_and_ref(&sc2_fix.pack_dir, None).unwrap();

    // Shape 1: SC2 Clonal
    let hap_a = sc2_fix.haplotype_lineage_a();
    let mut b_clonal = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    b_clonal.tile_haplotype_paired("clonal", 0, &hap_a, 300, 155, 25, 1);
    let clonal_bam = ws.path("shape1_clonal.bam");
    b_clonal.write_to_path(&clonal_bam);
    let res_clonal = demix_from_bam(
        "shape1_sc2_clonal",
        &clonal_bam,
        &sc2_loaded,
        &sc2_fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert_eq!(res_clonal.schema_version, "bircon-sample-mixture/2");
    assert_eq!(res_clonal.verdict, CisTransVerdict::Clonal);

    // Shape 2: SC2 2-Breakpoint `ISOLATE_MOSAIC` (populates `breakpoints` + `phasing_details.top_pair_evidence`)
    let hap_aba = sc2_fix.haplotype_aba_spike_swap();
    let mut b_mosaic = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    b_mosaic.tile_haplotype_paired("mosaic", 0, &hap_aba, 300, 155, 12, 1);
    let mosaic_bam = ws.path("shape2_mosaic.bam");
    b_mosaic.write_to_path(&mosaic_bam);
    let res_mosaic = demix_from_bam(
        "shape2_sc2_mosaic",
        &mosaic_bam,
        &sc2_loaded,
        &sc2_fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert_eq!(res_mosaic.verdict, CisTransVerdict::IsolateMosaic);
    assert_eq!(res_mosaic.breakpoints.len(), 2);

    // Shape 3: SC2 `SAMPLE_MIXTURE` with amplicon dropout at `lineage_b_sub_extra_site` (`24800`)
    // so `Lineage_B` and `Lineage_B.1` collapse into a degenerate equivalence class (`collapsed_because` populated!)
    let hap_b = sc2_fix.haplotype_lineage_b();
    let mut b_mix_deg = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    let cg150 = [(150u32, CIGAR_M)];
    let dropout_pos = sc2_fix.lineage_b_sub_extra_site as usize; // 24800
    for (idx, s0) in (0..=29_903 - 300).step_by(20).enumerate() {
        // Leave an amplicon dropout window `[24_700..=24_900]` uncovered so pos 24,800 drops out!
        if s0 + 300 >= dropout_pos - 80 && s0 <= dropout_pos + 80 {
            continue;
        }
        let r2_s0 = s0 + 150;
        b_mix_deg.add_paired_fragment(
            &format!("mixdeg_a_{}", idx),
            0,
            (s0 + 1) as u32,
            &hap_a[s0..s0 + 150],
            &cg150,
            (r2_s0 + 1) as u32,
            &hap_a[r2_s0..r2_s0 + 150],
            &cg150,
        );
        b_mix_deg.add_paired_fragment(
            &format!("mixdeg_b_{}", idx),
            0,
            (s0 + 1) as u32,
            &hap_b[s0..s0 + 150],
            &cg150,
            (r2_s0 + 1) as u32,
            &hap_b[r2_s0..r2_s0 + 150],
            &cg150,
        );
    }
    let mix_deg_bam = ws.path("shape3_mixture_degenerate.bam");
    b_mix_deg.write_to_path(&mix_deg_bam);
    let res_mix_deg = demix_from_bam(
        "shape3_sc2_mixture_degenerate",
        &mix_deg_bam,
        &sc2_loaded,
        &sc2_fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert_eq!(res_mix_deg.verdict, CisTransVerdict::SampleMixture);
    assert!(
        res_mix_deg
            .abundances
            .iter()
            .any(|a| a.is_degenerate_class && !a.collapsed_because.is_empty()),
        "Expected degenerate Lineage_B | Lineage_B.1 class with collapsed_because populated: {:?}",
        res_mix_deg.abundances
    );

    // Shape 4: 8-Segment H5N1 Reassortant (`per_segment` + `segment_concordance`)
    let flu_fix = SyntheticH5n1Fixture::create(&ws);
    let flu_loaded = load_pack_and_ref(&flu_fix.pack_dir, None).unwrap();
    let mut b_flu = BgzfBamBuilder::new(&FLU_SEGMENTS);
    for (tid, &(seg, _)) in FLU_SEGMENTS.iter().enumerate() {
        let donor = if tid < 4 { "B3.13" } else { "D1.1" };
        let hap = flu_fix.segment_haplotype(seg, donor);
        b_flu.tile_haplotype_paired(&format!("flu_{}", seg), tid as i32, &hap, 260, 140, 20, 2);
    }
    let flu_bam = ws.path("shape4_h5n1_reassort.bam");
    b_flu.write_to_path(&flu_bam);
    let res_flu = demix_from_bam(
        "shape4_h5n1_segmented",
        &flu_bam,
        &flu_loaded,
        &flu_fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert!(res_flu.is_segmented);
    assert!(res_flu.per_segment.is_some());
    assert!(res_flu.segment_concordance.is_some());

    let simple_dicts: BTreeSet<String> = ["SegmentDonorEntry", "SegmentThetaEntry"]
        .into_iter()
        .map(String::from)
        .collect();

    for (label, sample_res) in [
        ("shape1_clonal", &res_clonal),
        ("shape2_mosaic", &res_mosaic),
        ("shape3_mixture_deg", &res_mix_deg),
        ("shape4_segmented_flu", &res_flu),
    ] {
        assert_eq!(sample_res.schema_version, "bircon-sample-mixture/2");
        let val = serde_json::to_value(sample_res).unwrap();
        validate_json_against_linkml_class(
            &val,
            "SampleMixtureResult",
            &yaml_classes,
            &simple_dicts,
            label,
        );
    }
}
