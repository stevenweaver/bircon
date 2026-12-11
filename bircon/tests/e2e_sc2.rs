mod common;

use common::{BgzfBamBuilder, SyntheticSc2Fixture, TempWorkspace, CIGAR_M};
use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use bircon::call::{call_variants_from_bam, format_call_tsv, CallParams};
use bircon::consensus::{build_consensus_from_bam, ConsensusParams};
use bircon::demix::{demix_from_bam, DemixParams, SampleMixtureResult};
use bircon::pack::{load_pack_and_ref, parse_fasta_map};
use bircon::phasing::CisTransVerdict;
use bircon::primers::{analyze_bam_primers, default_bed_library, PrimerDetectParams};

#[test]
fn test_sc2_artic_v41_intact_vs_pretrimmed_and_primer_rescue() {
    let ws = TempWorkspace::new("sc2_artic_v41");
    let fix = SyntheticSc2Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).expect("load synthetic SC2 pack");
    assert!(
        loaded.ref_seqs.contains_key("NC_045512.2"),
        "Wuhan-Hu-1 manifest reference_name must normalize to NC_045512.2 (H1)"
    );

    let beds = default_bed_library(&loaded.ref_seqs);
    let artic = beds.get("artic_v4.1").expect("embedded artic_v4.1 BED");

    // Pair primary LEFT/RIGHT primers for each amplicon number `1..=99` (skipping `_alt` duplicates)
    let mut left_by_amp: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
    let mut right_by_amp: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
    for bp in artic {
        if bp.name.contains("_alt") {
            continue;
        }
        if let Some(rest) = bp.name.strip_prefix("SARS-CoV-2_") {
            if let Some(num_s) = rest.strip_suffix("_LEFT") {
                if let Ok(n) = num_s.parse::<u32>() {
                    left_by_amp.insert(n, (bp.start, bp.end));
                }
            } else if let Some(num_s) = rest.strip_suffix("_RIGHT") {
                if let Ok(n) = num_s.parse::<u32>() {
                    right_by_amp.insert(n, (bp.start, bp.end));
                }
            }
        }
    }
    assert!(left_by_amp.len() >= 95);

    // True viral haplotype carries a mutation at pos 2838 (`-> T`), inside amplicon 10 LEFT primer
    // (`2827..=2850`), while overlapped by amplicon 9 (`2484..=2885`) interior template bases!
    let mut viral_hap = fix.ref_seq.clone();
    viral_hap[2837] = b'T';

    // --- 1. Intact untrimmed ARTIC v4.1 BAM (using @SQ SN:MN908947.3 to test BED/BAM/pack aliasing) ---
    let mut intact_builder = BgzfBamBuilder::new(&[("MN908947.3", 29_903)]);
    for (&amp_id, &(l_start, l_end)) in &left_by_amp {
        let Some(&(r_start, r_end)) = right_by_amp.get(&amp_id) else {
            continue;
        };
        let amp_span = (r_end - l_start + 1) as usize;
        let rlen = 230usize.min(amp_span);
        let cg = [(rlen as u32, CIGAR_M)];

        // Build amplicon molecule: biological interior from `viral_hap`, but untrimmed primer footprints
        // `[l_start..=l_end]` and `[r_start..=r_end]` carry synthetic reference oligonucleotide sequence!
        let mut r1_seq = viral_hap[(l_start - 1) as usize..(l_start - 1) as usize + rlen].to_vec();
        let l_fp = ((l_end - l_start + 1) as usize).min(rlen);
        r1_seq[..l_fp]
            .copy_from_slice(&fix.ref_seq[(l_start - 1) as usize..(l_start - 1) as usize + l_fp]);

        let r2_pos1 = r_end - (rlen as u32) + 1;
        let mut r2_seq = viral_hap[(r2_pos1 - 1) as usize..r_end as usize].to_vec();
        let r_fp = ((r_end - r_start + 1) as usize).min(rlen);
        let r2_fp_off = rlen - r_fp;
        r2_seq[r2_fp_off..]
            .copy_from_slice(&fix.ref_seq[(r_end as usize - r_fp)..r_end as usize]);

        let copies = if amp_id == 10 { 28 } else { 14 };
        for c in 0..copies {
            intact_builder.add_paired_fragment(
                &format!("artic_intact_a{}_{}", amp_id, c),
                0,
                l_start,
                &r1_seq,
                &cg,
                r2_pos1,
                &r2_seq,
                &cg,
            );
        }
    }
    let intact_bam = ws.path("artic_intact.bam");
    intact_builder.write_to_path(&intact_bam);

    let prep_intact =
        analyze_bam_primers(&intact_bam, &loaded.ref_seqs, None, &PrimerDetectParams::default())
            .expect("analyze intact ARTIC v4.1 BAM");
    assert_eq!(prep_intact.primer_scheme_inferred, "artic_v4.1");
    assert_eq!(prep_intact.primer_state, "intact_untrimmed");
    assert_eq!(prep_intact.mask_policy, "bed_adopted_intact");
    assert_eq!(prep_intact.library_structure_inferred, "tiled_amplicon");
    assert!(
        prep_intact
            .soft_mask_intervals
            .iter()
            .filter(|m| m.has_overlapping_through_coverage)
            .count()
            > 100
    );

    let call_intact =
        call_variants_from_bam(&intact_bam, &loaded, Some(&prep_intact), &CallParams::default())
            .unwrap();
    let v2838 = call_intact
        .variants
        .iter()
        .find(|v| v.pos == 2838 && v.alt_allele == "T")
        .expect("pos 2838 must be rescued from amplicon 10 LEFT primer drag");
    assert!(v2838.alt_freq > 0.95);
    assert!(v2838.raw_alt_freq < 0.50);

    let (fa_intact, crep_intact) = build_consensus_from_bam(
        &intact_bam,
        &loaded,
        Some(&prep_intact),
        &ConsensusParams::default(),
    )
    .unwrap();
    assert!(crep_intact.n_primer_drag_rescued_sites >= 1);
    let sc2_cons = parse_fasta_map(&fa_intact)
        .unwrap()
        .into_values()
        .next()
        .unwrap();
    assert_eq!(sc2_cons[2837], b'T');

    // --- 2. 3'-Pretrimmed ARTIC v4.1 BAM (`+` starts at `l_end + 1`, `-` ends at `r_start - 1`) ---
    let mut trim_builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    for (&amp_id, &(_l_start, l_end)) in &left_by_amp {
        let Some(&(r_start, _r_end)) = right_by_amp.get(&amp_id) else {
            continue;
        };
        let t_start = l_end + 1;
        let t_end = r_start - 1;
        if t_end <= t_start + 60 {
            continue;
        }
        let span = (t_end - t_start + 1) as usize;
        let rlen = 200usize.min(span);
        let cg = [(rlen as u32, CIGAR_M)];
        let r1_seq = &viral_hap[(t_start - 1) as usize..(t_start - 1) as usize + rlen];
        let r2_pos1 = t_end - (rlen as u32) + 1;
        let r2_seq = &viral_hap[(r2_pos1 - 1) as usize..t_end as usize];
        for c in 0..14 {
            trim_builder.add_paired_fragment(
                &format!("artic_trim_a{}_{}", amp_id, c),
                0,
                t_start,
                r1_seq,
                &cg,
                r2_pos1,
                r2_seq,
                &cg,
            );
        }
    }
    let trim_bam = ws.path("artic_pretrimmed.bam");
    trim_builder.write_to_path(&trim_bam);

    let prep_trim =
        analyze_bam_primers(&trim_bam, &loaded.ref_seqs, None, &PrimerDetectParams::default())
            .expect("analyze pretrimmed ARTIC v4.1 BAM");
    assert_eq!(prep_trim.primer_scheme_inferred, "artic_v4.1");
    assert_eq!(prep_trim.primer_state, "pretrimmed_at_3prime");
    assert_eq!(prep_trim.mask_policy, "bed_adopted_pretrimmed");
    assert_eq!(
        prep_trim
            .soft_mask_intervals
            .iter()
            .filter(|m| m.has_overlapping_through_coverage)
            .count(),
        0,
        "3'-pretrimmed BAM must produce ZERO active soft-mask intervals (Task P0.2)"
    );
}

#[test]
fn test_sc2_frameshift_13468_and_mnm_28881_28883() {
    let ws = TempWorkspace::new("sc2_fs_mnm");
    let fix = SyntheticSc2Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).unwrap();

    let mut hap = fix.ref_seq.clone();
    // 1. Mutate slippery base 13,468 `C -> T` (`RdRp` codon 9 `AAC->AAT` [N9=] + codon 10 `CGG->TGG` [R10W])
    assert_eq!(hap[13467], b'C');
    hap[13467] = b'T';
    // 2. Mutate cross-codon MNM `28881..=28883 GGG -> AAC` (`N:R203K` `AGG->AAA` + `N:G204R` `GGA->CGA`)
    assert_eq!(&hap[28880..28883], b"GGG");
    hap[28880..28883].copy_from_slice(b"AAC");

    let mut builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    builder.tile_haplotype_paired("sc2_fs", 0, &hap, 280, 150, 35, 2);
    let bam_path = ws.path("sc2_fs_mnm.bam");
    builder.write_to_path(&bam_path);

    let rep = call_variants_from_bam(&bam_path, &loaded, None, &CallParams::default()).unwrap();

    // Verify 13,468 emitted ONCE with dual-frame RdRp + ORF1a + ORF1b consequences
    let fs_vars: Vec<_> = rep.variants.iter().filter(|v| v.pos == 13_468).collect();
    assert_eq!(fs_vars.len(), 1, "13,468 must be emitted once without duplicate rows");
    assert_eq!(fs_vars[0].variant_type, "SNV");
    assert!(fs_vars[0]
        .consequences
        .iter()
        .any(|c| c.product == "RdRp" && c.codon_1based == 9 && c.hgvs_p == "RdRp:N9="));
    assert!(fs_vars[0]
        .consequences
        .iter()
        .any(|c| c.product == "RdRp" && c.codon_1based == 10 && c.hgvs_p == "RdRp:R10W"));
    assert!(fs_vars[0]
        .consequences
        .iter()
        .any(|c| c.product == "ORF1b" && c.codon_1based == 1 && c.hgvs_p == "ORF1b:R1W"));

    // Verify 28881..=28883 emitted ONCE as unified 3-bp cross-codon MNM with N:R203K & N:G204R
    let n_vars: Vec<_> = rep
        .variants
        .iter()
        .filter(|v| (28_880..=28_885).contains(&v.pos))
        .collect();
    assert_eq!(n_vars.len(), 1, "28881..28883 must be unified into 1 MNM: {:?}", n_vars);
    assert_eq!(n_vars[0].variant_type, "MNM");
    assert_eq!(n_vars[0].pos, 28_881);
    assert_eq!(n_vars[0].end_pos, 28_883);
    assert_eq!(n_vars[0].positions, vec![28_881, 28_882, 28_883]);
    assert_eq!(n_vars[0].ref_allele, "GGG");
    assert_eq!(n_vars[0].alt_allele, "AAC");
    assert!(n_vars[0]
        .consequences
        .iter()
        .any(|c| c.hgvs_p == "N:R203K"));
    assert!(n_vars[0]
        .consequences
        .iter()
        .any(|c| c.hgvs_p == "N:G204R"));
}

#[test]
fn test_sc2_two_breakpoint_aba_mosaic_vs_50_50_mixture_and_gate_mosaic_cli() {
    let ws = TempWorkspace::new("sc2_mosaic_vs_mix");
    let fix = SyntheticSc2Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).unwrap();
    let bircon_exe = env!("CARGO_BIN_EXE_bircon");

    // --- 1. 2-breakpoint `A -> B -> A` Spike-swap recombinant mosaic ---
    let aba_hap = fix.haplotype_aba_spike_swap();
    let mut aba_builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    // 300-bp outer span with 155-bp paired mates (zero internal gap, ~25x depth, ~20 spanning pairs per junction)
    aba_builder.tile_haplotype_paired("aba", 0, &aba_hap, 300, 155, 12, 1);
    let aba_bam = ws.path("aba_mosaic.bam");
    aba_builder.write_to_path(&aba_bam);

    let (aba_fa, aba_crep) =
        build_consensus_from_bam(&aba_bam, &loaded, None, &ConsensusParams::default()).unwrap();
    assert!(!aba_crep.is_sample_mixture);

    let aba_drep = demix_from_bam(
        "sc2_aba_mosaic",
        &aba_bam,
        &loaded,
        &fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert_eq!(aba_drep.schema_version, "bircon-sample-mixture/2");
    assert_eq!(
        aba_drep.verdict,
        CisTransVerdict::IsolateMosaic,
        "2-breakpoint A->B->A mosaic must classify as ISOLATE_MOSAIC: {:?}",
        aba_drep.phasing_details
    );
    assert_eq!(
        aba_drep.breakpoints.len(),
        2,
        "expected 2 clustered breakpoints (A->B and B->A), got {:?}",
        aba_drep.breakpoints
    );
    assert!(aba_drep.breakpoints[0].donor_5prime.contains("Lineage_A"));
    assert!(aba_drep.breakpoints[0].donor_3prime.contains("Lineage_B"));
    assert!(aba_drep.breakpoints[0].ci_low <= 21_500 && aba_drep.breakpoints[0].ci_high >= 21_501);
    assert!(aba_drep.breakpoints[1].donor_5prime.contains("Lineage_B"));
    assert!(aba_drep.breakpoints[1].donor_3prime.contains("Lineage_A"));
    assert!(aba_drep.breakpoints[1].ci_low <= 25_400 && aba_drep.breakpoints[1].ci_high >= 25_401);

    // Run `bircon gate-mosaic` CLI on clonal recombinant -> must permit FASTA and append trailing '\n'
    let aba_in_fa = ws.path("aba_in.fa");
    let aba_cons_json = ws.path("aba_cons.json");
    let aba_demix_json = ws.path("aba_demix.json");
    let aba_out_fa = ws.path("aba_gated.fa");
    let aba_receipt = ws.path("aba_receipt.json");
    fs::write(&aba_in_fa, &aba_fa).unwrap();
    fs::write(&aba_cons_json, serde_json::to_vec_pretty(&aba_crep).unwrap()).unwrap();
    fs::write(&aba_demix_json, serde_json::to_vec_pretty(&aba_drep).unwrap()).unwrap();

    let status_ok = Command::new(bircon_exe)
        .args([
            "gate-mosaic",
            "--consensus-json",
            aba_cons_json.to_str().unwrap(),
            "--demix-json",
            aba_demix_json.to_str().unwrap(),
            "--in-fasta",
            aba_in_fa.to_str().unwrap(),
            "--out-fasta",
            aba_out_fa.to_str().unwrap(),
            "--out-receipt-json",
            aba_receipt.to_str().unwrap(),
            "--fail-on-mixture",
        ])
        .status()
        .expect("spawn bircon gate-mosaic");
    assert!(status_ok.success());
    assert_eq!(fs::read_to_string(&aba_out_fa).unwrap(), aba_fa);
    let receipt_raw = fs::read_to_string(&aba_receipt).unwrap();
    assert!(receipt_raw.ends_with('\n'), "gate-mosaic receipt JSON must end with newline");
    let receipt_val: serde_json::Value = serde_json::from_str(&receipt_raw).unwrap();
    assert_eq!(receipt_val["mosaic_calling_permitted"], true);

    // --- 2. 50:50 `Lineage_A + Lineage_B` co-infection mixture ---
    let hap_a = fix.haplotype_lineage_a();
    let hap_b = fix.haplotype_lineage_b();
    let mut mix_builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    mix_builder.tile_haplotype_paired("mix_a", 0, &hap_a, 300, 155, 20, 1);
    mix_builder.tile_haplotype_paired("mix_b", 0, &hap_b, 300, 155, 20, 1);
    let mix_bam = ws.path("mix_50_50.bam");
    mix_builder.write_to_path(&mix_bam);

    let (mix_fa, mix_crep) =
        build_consensus_from_bam(&mix_bam, &loaded, None, &ConsensusParams::default()).unwrap();
    assert!(mix_crep.is_sample_mixture);

    let mix_drep = demix_from_bam(
        "sc2_mix_50_50",
        &mix_bam,
        &loaded,
        &fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert_eq!(mix_drep.verdict, CisTransVerdict::SampleMixture);
    assert!(mix_drep.breakpoints.is_empty());
    assert!(mix_drep.identifiability.solver_converged);
    assert_eq!(mix_drep.abundances.len(), 2);
    for ab in &mix_drep.abundances {
        assert!(ab.theta > 0.35 && ab.theta < 0.65, "unexpected theta: {:?}", ab);
        assert!(ab.ci[0] < ab.theta && ab.theta < ab.ci[1], "invalid CI: {:?}", ab);
    }

    // Verify `bircon demix --variants` CLI over `CallReport` JSON (`covered_intervals` -> `coverage_assumed_from_median == false`) and TSV
    let mix_call =
        call_variants_from_bam(&mix_bam, &loaded, None, &CallParams::default()).unwrap();
    let call_json_path = ws.path("mix_call.json");
    let call_tsv_path = ws.path("mix_call.tsv");
    let demix_from_json_out = ws.path("demix_from_call_json.json");
    let demix_from_tsv_out = ws.path("demix_from_call_tsv.json");
    fs::write(&call_json_path, serde_json::to_vec_pretty(&mix_call).unwrap()).unwrap();
    fs::write(&call_tsv_path, format_call_tsv(&mix_call)).unwrap();

    let st_vjson = Command::new(bircon_exe)
        .args([
            "demix",
            "--run-id",
            "from_json",
            "--variants",
            call_json_path.to_str().unwrap(),
            "--pack",
            fix.pack_dir.to_str().unwrap(),
            "--barcodes",
            fix.sidecar_path.to_str().unwrap(),
            "--out-json",
            demix_from_json_out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st_vjson.success());
    let vjson_res: SampleMixtureResult =
        serde_json::from_slice(&fs::read(&demix_from_json_out).unwrap()).unwrap();
    assert!(
        !vjson_res.identifiability.coverage_assumed_from_median,
        "CallReport/2 covered_intervals must set coverage_assumed_from_median = false"
    );
    assert_eq!(vjson_res.abundances.len(), 2);

    let st_vtsv = Command::new(bircon_exe)
        .args([
            "demix",
            "--run-id",
            "from_tsv",
            "--variants",
            call_tsv_path.to_str().unwrap(),
            "--pack",
            fix.pack_dir.to_str().unwrap(),
            "--barcodes",
            fix.sidecar_path.to_str().unwrap(),
            "--out-json",
            demix_from_tsv_out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st_vtsv.success());
    let vtsv_res: SampleMixtureResult =
        serde_json::from_slice(&fs::read(&demix_from_tsv_out).unwrap()).unwrap();
    assert!(vtsv_res.identifiability.coverage_assumed_from_median);
    assert_eq!(vtsv_res.abundances.len(), 2);

    // Verify `bircon gate-mosaic` upfront `in_fasta.is_file()` check + joint block reason + exit code 2
    let mix_in_fa = ws.path("mix_in.fa");
    let mix_cons_json = ws.path("mix_cons.json");
    let mix_demix_json = ws.path("mix_demix.json");
    let mix_out_fa = ws.path("mix_gated.fa");
    let mix_receipt = ws.path("mix_receipt.json");
    fs::write(&mix_cons_json, serde_json::to_vec_pretty(&mix_crep).unwrap()).unwrap();
    fs::write(&mix_demix_json, serde_json::to_vec_pretty(&mix_drep).unwrap()).unwrap();

    // Missing `in_fasta` must fail upfront even when blocked == true!
    let st_missing_fa = Command::new(bircon_exe)
        .args([
            "gate-mosaic",
            "--consensus-json",
            mix_cons_json.to_str().unwrap(),
            "--demix-json",
            mix_demix_json.to_str().unwrap(),
            "--in-fasta",
            ws.path("nonexistent_input.fa").to_str().unwrap(),
            "--out-fasta",
            mix_out_fa.to_str().unwrap(),
            "--out-receipt-json",
            mix_receipt.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(!st_missing_fa.success());

    // Now write `mix_in.fa` and verify joint block + `--fail-on-mixture` exit code 2
    fs::write(&mix_in_fa, &mix_fa).unwrap();
    let st_blocked = Command::new(bircon_exe)
        .args([
            "gate-mosaic",
            "--consensus-json",
            mix_cons_json.to_str().unwrap(),
            "--demix-json",
            mix_demix_json.to_str().unwrap(),
            "--in-fasta",
            mix_in_fa.to_str().unwrap(),
            "--out-fasta",
            mix_out_fa.to_str().unwrap(),
            "--out-receipt-json",
            mix_receipt.to_str().unwrap(),
            "--fail-on-mixture",
        ])
        .status()
        .unwrap();
    assert_eq!(st_blocked.code(), Some(2));
    assert_eq!(fs::read(&mix_out_fa).unwrap().len(), 0);
    let mix_rec_txt = fs::read_to_string(&mix_receipt).unwrap();
    assert!(mix_rec_txt.ends_with('\n'));
    let mix_rec_val: serde_json::Value = serde_json::from_str(&mix_rec_txt).unwrap();
    assert_eq!(mix_rec_val["mosaic_calling_permitted"], false);
    assert!(mix_rec_val["reason"]
        .as_str()
        .unwrap()
        .contains("SAMPLE_MIXTURE"));
}
