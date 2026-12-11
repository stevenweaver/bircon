mod common;

use common::{
    BgzfBamBuilder, SyntheticH5n1Fixture, TempWorkspace, CIGAR_D, CIGAR_M, FLU_SEGMENTS,
};

use bircon::call::{call_variants_from_bam, format_call_tsv, CallParams};
use bircon::consensus::{build_consensus_from_bam, ConsensusParams};
use bircon::demix::{demix_from_bam, DemixParams};
use bircon::pack::{load_pack_and_ref, parse_fasta_map};
use bircon::phasing::CisTransVerdict;
use bircon::primers::{analyze_bam_primers, PrimerDetectParams};

const FLU_GENBANK_REFS: [(&str, &str, u32); 8] = [
    ("PB2", "PP755596.1", 2280),
    ("PB1", "PP755595.1", 2274),
    ("PA", "PP755594.1", 2151),
    ("HA", "PP755589.1", 1704),
    ("NP", "PP755592.1", 1497),
    ("NA", "PP755591.1", 1410),
    ("MP", "PP755590.1", 982),
    ("NS", "PP755593.1", 838),
];

#[test]
fn test_h5n1_mbtuni12_13_termini_and_rescue_tile_m2_s31n() {
    let ws = TempWorkspace::new("h5n1_primers_m2s31n");
    let fix = SyntheticH5n1Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).expect("load synthetic H5N1 pack");

    let bam_refs: Vec<(&str, u32)> = FLU_GENBANK_REFS
        .iter()
        .map(|&(_, gb, len)| (gb, len))
        .collect();

    // 1. Pure MBTuni12/13 whole-segment RT-PCR BAM using GenBank @SQ accessions (PP755589.1..PP755596.1)
    let mut builder = BgzfBamBuilder::new(&bam_refs);
    for (tid, &(seg, _gb, len)) in FLU_GENBANK_REFS.iter().enumerate() {
        let mut hap = fix.seg_seqs[seg].clone();
        if seg == "MP" {
            // True biological sample has M2:S31N (MP pos 780 G -> A, codon [779..=781] AGT -> AAT)
            hap[779] = b'A';
        }
        builder.tile_haplotype_paired(
            &format!("tmpl_{}", seg),
            tid as i32,
            &hap,
            260,
            140,
            20,
            2,
        );
        // Terminal MBTuni12 (+) and MBTuni13 (-) read-start cliffs at 1 and `len`
        let term_len = 150usize;
        let cg = [(term_len as u32, CIGAR_M)];
        for k in 0..25 {
            builder.add_unpaired(
                &format!("uni12_{}_{}", seg, k),
                tid as i32,
                1,
                false,
                &hap[0..term_len],
                &cg,
            );
            let rev_pos1 = len - (term_len as u32) + 1;
            builder.add_unpaired(
                &format!("uni13_{}_{}", seg, k),
                tid as i32,
                rev_pos1,
                true,
                &hap[(rev_pos1 - 1) as usize..len as usize],
                &cg,
            );
        }
    }

    let termini_bam = ws.path("termini.bam");
    builder.write_to_path(&termini_bam);

    let prep_term =
        analyze_bam_primers(&termini_bam, &loaded.ref_seqs, None, &PrimerDetectParams::default())
            .expect("analyze H5N1 MBTuni12/13 termini");
    assert_eq!(prep_term.primer_scheme_inferred, "flu_h5n1_universal");
    assert_eq!(prep_term.library_structure_inferred, "segment_end_amplicon");
    assert_eq!(
        prep_term
            .soft_mask_intervals
            .iter()
            .filter(|m| m.has_overlapping_through_coverage)
            .count(),
        0,
        "MBTuni12/13 unoverlapped termini must NEVER actively mask start/stop codons"
    );

    // 2. Add internal rescue-tile amplicon starting at MP:765+ carrying untrimmed primer ref `780G`
    let mp_tid = FLU_GENBANK_REFS
        .iter()
        .position(|&(s, _, _)| s == "MP")
        .unwrap() as i32;
    let mp_ref = &fix.seg_seqs["MP"]; // has reference 780G!
    let rescue_len = 120usize;
    let rescue_cg = [(rescue_len as u32, CIGAR_M)];
    for k in 0..45 {
        builder.add_unpaired(
            &format!("rescue_mp765_{}", k),
            mp_tid,
            765,
            false,
            &mp_ref[764..764 + rescue_len],
            &rescue_cg,
        );
    }
    let rescue_bam = ws.path("rescue_m2s31n.bam");
    builder.write_to_path(&rescue_bam);

    let prep_rescue =
        analyze_bam_primers(&rescue_bam, &loaded.ref_seqs, None, &PrimerDetectParams::default())
            .expect("analyze H5N1 with internal rescue tile");
    assert_eq!(prep_rescue.primer_scheme_inferred, "flu_h5n1_universal");
    assert!(
        prep_rescue
            .soft_mask_intervals
            .iter()
            .any(|m| m.contig == "MP"
                && m.has_overlapping_through_coverage
                && m.start <= 780
                && m.end >= 780),
        "Expected active de novo soft-mask covering MP:780 rescue primer footprint"
    );

    // Without soft-masking, untrimmed rescue primer drags MP:780 AF below 0.50; with soft-masking, M2:S31N is ~1.0!
    let call_rep =
        call_variants_from_bam(&rescue_bam, &loaded, Some(&prep_rescue), &CallParams::default())
            .expect("call variants with rescue soft-mask");
    let m2_s31n = call_rep
        .variants
        .iter()
        .find(|v| v.contig == "MP" && v.pos == 780 && v.alt_allele == "A")
        .expect("M2:S31N must be called");
    assert_eq!(m2_s31n.primary_consequence, "M2:S31N");
    assert!(m2_s31n.alt_freq > 0.95, "expected clean AF > 0.95, got {}", m2_s31n.alt_freq);
    assert!(
        m2_s31n.raw_alt_freq < 0.60,
        "expected primer-dragged raw AF < 0.60, got {}",
        m2_s31n.raw_alt_freq
    );
    assert!(m2_s31n.primer_masked_reads_excluded >= 40);

    let (fasta, cons_rep) = build_consensus_from_bam(
        &rescue_bam,
        &loaded,
        Some(&prep_rescue),
        &ConsensusParams::default(),
    )
    .expect("consensus with rescue soft-mask");
    assert!(cons_rep.n_primer_drag_rescued_sites >= 1);
    let assembled = parse_fasta_map(&fasta).unwrap();
    let mp_cons = assembled
        .iter()
        .find(|(k, _)| k.contains("MP"))
        .map(|(_, v)| v)
        .expect("MP consensus record");
    assert_eq!(mp_cons[779], b'A', "MP:780 must be rescued to clean 'A'");
}

#[test]
fn test_h5n1_pb2_l77_cis_vs_trans_and_spliced_m2_pb1f2_pax() {
    let ws = TempWorkspace::new("h5n1_codons");
    let fix = SyntheticH5n1Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).unwrap();

    // Verify PB1-F2 and PA-X products exist in loaded 13,136-nt FluA pack (Task P0.3)
    assert!(loaded.products.iter().any(|p| p.name == "PB1-F2"));
    assert!(loaded.products.iter().any(|p| p.name == "PA-X"));

    // --- Part A: `cis` PB2:L77= (`CTC -> TTA`), spliced M2 codon 9 `[25, 26, 715]`, PB1-F2, and PA-X ---
    let mut cis_builder = BgzfBamBuilder::new(&FLU_SEGMENTS);
    for (tid, &(seg, _len)) in FLU_SEGMENTS.iter().enumerate() {
        let mut hap = fix.seg_seqs[seg].clone();
        if seg == "PB2" {
            // Codon 77 [229..=231]: CTC (Leu) -> TTA (Leu, synonymous PB2:L77= in cis!)
            hap[228] = b'T';
            hap[230] = b'A';
        } else if seg == "PB1" {
            // Mutate pos 110 inside overlapping PB1 (frame 1) & PB1-F2 (`95..=367`)
            hap[109] = b'T';
        } else if seg == "PA" {
            // Mutate pos 600 inside overlapping PA & +1-frameshifted PA-X (`(1..=573), (575..=760)`)
            hap[599] = b'T';
        }
        cis_builder.tile_haplotype_paired(
            &format!("cis_{}", seg),
            tid as i32,
            &hap,
            260,
            140,
            20,
            2,
        );
    }

    // Add paired molecules bridging spliced M2 split codon 9 `[25, 26, 715]` across the MP intron (`R1` 1..=130, `R2` 690..=820)
    let mp_tid = FLU_SEGMENTS.iter().position(|&(s, _)| s == "MP").unwrap() as i32;
    let mut mp_spliced = fix.seg_seqs["MP"].clone();
    // Mutate [25, 26, 715] `GCA` (Ala) -> `TGT` (Cys) at positions 25 (`G->T`) and 715 (`A->T`)
    mp_spliced[24] = b'T';
    mp_spliced[714] = b'T';
    let cg130 = [(130u32, CIGAR_M)];
    for k in 0..35 {
        cis_builder.add_paired_fragment(
            &format!("m2_splice_{}", k),
            mp_tid,
            1,
            &mp_spliced[0..130],
            &cg130,
            690,
            &mp_spliced[689..819],
            &cg130,
        );
    }

    let cis_bam = ws.path("cis.bam");
    cis_builder.write_to_path(&cis_bam);

    let cis_rep = call_variants_from_bam(&cis_bam, &loaded, None, &CallParams::default()).unwrap();

    // 1. PB2:L77= emitted as one unified synonymous MNM (never split into false PB2:L77F!)
    let pb2_vars: Vec<_> = cis_rep
        .variants
        .iter()
        .filter(|v| v.contig == "PB2" && v.pos >= 229 && v.pos <= 231)
        .collect();
    assert_eq!(pb2_vars.len(), 1, "expected single cis MNM at PB2 codon 77: {:?}", pb2_vars);
    assert_eq!(pb2_vars[0].variant_type, "MNM");
    assert_eq!(pb2_vars[0].ref_allele, "CTC");
    assert_eq!(pb2_vars[0].alt_allele, "TTA");
    assert_eq!(pb2_vars[0].primary_consequence, "PB2:L77=");
    assert!(pb2_vars[0].consequences.iter().all(|c| c.is_synonymous));

    // 2. Spliced M2 split codon 9 `[25, 26, 715]` emitted as `SPLIT_CODON_MNM` with `25,715` in TSV `POSITIONS`
    let m2_split = cis_rep
        .variants
        .iter()
        .find(|v| v.contig == "MP" && v.variant_type == "SPLIT_CODON_MNM")
        .expect("expected SPLIT_CODON_MNM on spliced M2 codon 9");
    assert_eq!(m2_split.positions, vec![25, 715]);
    assert!(
        m2_split.consequences.iter().any(|c| c.product == "M2" && c.codon_1based == 9),
        "missing M2 codon 9 consequence: {:?}",
        m2_split.consequences
    );
    let tsv = format_call_tsv(&cis_rep);
    assert!(tsv.contains("\t25,715\tSPLIT_CODON_MNM\t"), "TSV missing POSITIONS 25,715:\n{}", tsv);

    // 3. PB1:110 and PA:600 emitted ONCE each (no duplicate overlapping-ORF emission, H2) with PB1-F2 & PA-X consequences
    let pb1_110: Vec<_> = cis_rep
        .variants
        .iter()
        .filter(|v| v.contig == "PB1" && v.pos == 110)
        .collect();
    assert_eq!(pb1_110.len(), 1);
    assert!(pb1_110[0].consequences.iter().any(|c| c.product == "PB1"));
    assert!(pb1_110[0].consequences.iter().any(|c| c.product == "PB1-F2"));

    let pa_600: Vec<_> = cis_rep
        .variants
        .iter()
        .filter(|v| v.contig == "PA" && v.pos == 600)
        .collect();
    assert_eq!(pa_600.len(), 1);
    assert!(pa_600[0].consequences.iter().any(|c| c.product == "PA"));
    assert!(pa_600[0].consequences.iter().any(|c| c.product == "PA-X"));

    // --- Part B: `60/40 trans` at PB2 codon 77 (`229 C>A` [ATC=Ile] vs `231 C>G` [CTG=Leu]) ---
    let mut trans_builder = BgzfBamBuilder::new(&[("PB2", 2280)]);
    let mut hap_60 = fix.seg_seqs["PB2"].clone();
    hap_60[228] = b'A'; // 229 C->A (`ATC` = Ile, PB2:L77I)
    let mut hap_40 = fix.seg_seqs["PB2"].clone();
    hap_40[230] = b'G'; // 231 C->G (`CTG` = Leu, PB2:L77=)

    trans_builder.tile_haplotype_paired("trans60", 0, &hap_60, 240, 130, 20, 3);
    trans_builder.tile_haplotype_paired("trans40", 0, &hap_40, 240, 130, 20, 2);

    let trans_bam = ws.path("trans.bam");
    trans_builder.write_to_path(&trans_bam);

    let trans_rep =
        call_variants_from_bam(&trans_bam, &loaded, None, &CallParams::default()).unwrap();
    let trans_pb2: Vec<_> = trans_rep
        .variants
        .iter()
        .filter(|v| v.contig == "PB2")
        .collect();
    assert_eq!(
        trans_pb2.len(),
        2,
        "60/40 trans mutations must emit 2 separate SNVs with zero chimeric MNM: {:?}",
        trans_pb2
    );
    assert!(trans_pb2.iter().all(|v| v.variant_type == "SNV"));
    assert!(trans_pb2.iter().any(|v| v.pos == 229 && v.primary_consequence == "PB2:L77I"));
    assert!(trans_pb2.iter().any(|v| v.pos == 231 && v.primary_consequence == "PB2:L77="));
    assert!(
        !trans_pb2.iter().any(|v| v.primary_consequence == "PB2:L77M"),
        "chimeric ATG (PB2:L77M) must never be fabricated from trans fragments"
    );
}

#[test]
fn test_h5n1_dvg_85pct_deletion_and_no_consensus_indels() {
    let ws = TempWorkspace::new("h5n1_dvg");
    let fix = SyntheticH5n1Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).unwrap();

    let mut builder = BgzfBamBuilder::new(&FLU_SEGMENTS);
    for (tid, &(seg, _len)) in FLU_SEGMENTS.iter().enumerate() {
        let hap = &fix.seg_seqs[seg];
        if seg != "PA" {
            builder.tile_haplotype_paired(&format!("seg_{}", seg), tid as i32, hap, 260, 140, 25, 2);
            continue;
        }
        // Tile PA flanking regions, then cover junction `701..=900` with 6 intact (15%) + 34 DVG `-11 nt` (`801..=811` deleted, 85%)
        builder.tile_haplotype_paired("pa_bg", tid as i32, hap, 240, 130, 40, 1);

        let intact_seq = &hap[700..861]; // 161 bp covering 701..=861
        let intact_cg = [(161u32, CIGAR_M)];
        for k in 0..3 {
            builder.add_unpaired(
                &format!("pa_intact_{}", k),
                tid as i32,
                701,
                false,
                intact_seq,
                &intact_cg,
            );
        }

        // DVG read: 100M (`701..=800`) + 11D (`801..=811`) + 50M (`812..=861`)
        let mut dvg_seq = Vec::with_capacity(150);
        dvg_seq.extend_from_slice(&hap[700..800]);
        dvg_seq.extend_from_slice(&hap[811..861]);
        let dvg_cg = [(100u32, CIGAR_M), (11u32, CIGAR_D), (50u32, CIGAR_M)];
        for k in 0..55 {
            builder.add_unpaired(
                &format!("pa_dvg_{}", k),
                tid as i32,
                701,
                k % 2 == 1,
                &dvg_seq,
                &dvg_cg,
            );
        }
    }

    let dvg_bam = ws.path("pa_dvg.bam");
    builder.write_to_path(&dvg_bam);

    // 1. Default mode (`no_consensus_indels = false`): applies the >=80% 11-nt deletion
    let (_fa_default, rep_default) =
        build_consensus_from_bam(&dvg_bam, &loaded, None, &ConsensusParams::default()).unwrap();
    let pa_sum_def = rep_default
        .contigs
        .iter()
        .find(|c| c.contig == "PA")
        .unwrap();
    assert_eq!(pa_sum_def.assembled_length, 2151 - 11);
    assert!(pa_sum_def.length_invariant_verified);
    assert!(rep_default
        .indels_applied
        .iter()
        .any(|i| i.contig == "PA" && i.indel_type == "DEL" && i.anchor_pos == 800));

    // 2. `--no-consensus-indels`: preserves frame (`2151` nt), emits `'N'` across `801..=811` (`H7b`), and logs `sub_consensus_deletions`
    let (fa_no_indels, rep_no_indels) = build_consensus_from_bam(
        &dvg_bam,
        &loaded,
        None,
        &ConsensusParams {
            no_consensus_indels: true,
            ..ConsensusParams::default()
        },
    )
    .unwrap();
    assert!(rep_no_indels.no_consensus_indels);
    assert!(rep_no_indels.indels_applied.is_empty());
    let pa_sum_ni = rep_no_indels
        .contigs
        .iter()
        .find(|c| c.contig == "PA")
        .unwrap();
    assert_eq!(pa_sum_ni.assembled_length, 2151);

    let fa_map = parse_fasta_map(&fa_no_indels).unwrap();
    let pa_seq = fa_map
        .iter()
        .find(|(k, _)| k.contains("PA"))
        .map(|(_, v)| v)
        .unwrap();
    assert_eq!(pa_seq.len(), 2151);
    for pos1 in 801..=811 {
        assert_eq!(
            pa_seq[pos1 - 1],
            b'N',
            "majority deletion at PA:{} under --no-consensus-indels must emit 'N', not 15% minority base",
            pos1
        );
    }
    assert_ne!(pa_seq[799], b'N');
    assert_ne!(pa_seq[811], b'N');
    assert!(
        rep_no_indels
            .sub_consensus_deletions
            .iter()
            .filter(|d| d.contig == "PA" && (801..=811).contains(&d.pos))
            .count()
            == 11
    );
}

#[test]
fn test_h5n1_missing_segment_reassortant_vs_coinfection() {
    let ws = TempWorkspace::new("h5n1_demix");
    let fix = SyntheticH5n1Fixture::create(&ws);
    let loaded = load_pack_and_ref(&fix.pack_dir, None).unwrap();

    // --- 1. 1-of-8 missing segment (`NA` absent) ---
    let mut miss_builder = BgzfBamBuilder::new(&FLU_SEGMENTS);
    for (tid, &(seg, _)) in FLU_SEGMENTS.iter().enumerate() {
        if seg == "NA" {
            continue;
        }
        let hap = fix.segment_haplotype(seg, "B3.13");
        miss_builder.tile_haplotype_paired(&format!("m_{}", seg), tid as i32, &hap, 260, 140, 20, 2);
    }
    let miss_bam = ws.path("missing_na.bam");
    miss_builder.write_to_path(&miss_bam);

    let (_fa_miss, crep_miss) =
        build_consensus_from_bam(&miss_bam, &loaded, None, &ConsensusParams::default()).unwrap();
    assert_eq!(crep_miss.n_contigs_expected, 8);
    assert_eq!(crep_miss.contigs_missing, vec!["NA".to_string()]);

    let drep_miss = demix_from_bam(
        "h5n1_miss_na",
        &miss_bam,
        &loaded,
        &fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    let conc_miss = drep_miss.segment_concordance.as_ref().unwrap();
    assert_eq!(conc_miss.n_segments_expected, 8);
    assert_eq!(conc_miss.segments_evaluated, 7);
    assert!(conc_miss.segments_missing.contains(&"NA".to_string()));
    assert_eq!(conc_miss.concordance_summary, "PARTIAL_SEGMENT_COVERAGE");
    assert_eq!(drep_miss.verdict, CisTransVerdict::Indeterminate);
    assert!(
        drep_miss.abundances[0].lineage.contains("B3.13") && drep_miss.abundances[0].theta > 0.95,
        "missing segment must not dilute mean abundance across evaluated segments: {:?}",
        drep_miss.abundances
    );

    // --- 2. 4+4 Reassortant (`PB2,PB1,PA,NP` = B3.13; `HA,NA,MP,NS` = D1.1) ---
    let mut reassort_builder = BgzfBamBuilder::new(&FLU_SEGMENTS);
    for (tid, &(seg, _)) in FLU_SEGMENTS.iter().enumerate() {
        let donor = if matches!(seg, "PB2" | "PB1" | "PA" | "NP") {
            "B3.13"
        } else {
            "D1.1"
        };
        let hap = fix.segment_haplotype(seg, donor);
        reassort_builder.tile_haplotype_paired(
            &format!("re_{}", seg),
            tid as i32,
            &hap,
            260,
            140,
            20,
            2,
        );
    }
    let reassort_bam = ws.path("reassort_4plus4.bam");
    reassort_builder.write_to_path(&reassort_bam);

    let (_fa_re, crep_re) =
        build_consensus_from_bam(&reassort_bam, &loaded, None, &ConsensusParams::default())
            .unwrap();
    assert!(
        !crep_re.is_sample_mixture,
        "clonal 4+4 reassortant isolate must not trigger consensus mixture gate"
    );

    let drep_re = demix_from_bam(
        "h5n1_reassort_4x4",
        &reassort_bam,
        &loaded,
        &fix.sidecar,
        None,
        &DemixParams::default(),
    )
    .unwrap();
    assert_eq!(drep_re.verdict, CisTransVerdict::IsolateMosaic);
    let conc_re = drep_re.segment_concordance.as_ref().unwrap();
    assert!(conc_re.all_segments_single_dominant);
    assert!(conc_re.is_unlisted_reassortant);
    assert!(conc_re.matched_compendium_genotype.is_none());

    // --- 3. 60:40 Co-Infection (`B3.13` + `D1.1` in `trans` on every segment) ---
    let mut coinf_builder = BgzfBamBuilder::new(&FLU_SEGMENTS);
    for (tid, &(seg, _)) in FLU_SEGMENTS.iter().enumerate() {
        let hap_b = fix.segment_haplotype(seg, "B3.13");
        let hap_d = fix.segment_haplotype(seg, "D1.1");
        coinf_builder.tile_haplotype_paired(
            &format!("co_b_{}", seg),
            tid as i32,
            &hap_b,
            260,
            140,
            25,
            3,
        );
        coinf_builder.tile_haplotype_paired(
            &format!("co_d_{}", seg),
            tid as i32,
            &hap_d,
            260,
            140,
            25,
            2,
        );
    }
    let coinf_bam = ws.path("coinfection_60_40.bam");
    coinf_builder.write_to_path(&coinf_bam);

    let (_fa_co, crep_co) =
        build_consensus_from_bam(&coinf_bam, &loaded, None, &ConsensusParams::default()).unwrap();
    assert!(crep_co.is_sample_mixture);

    let drep_co = demix_from_bam(
        "h5n1_coinf_60_40",
        &coinf_bam,
        &loaded,
        &fix.sidecar,
        None,
        &DemixParams {
            consensus_mixture_gate_blocked: crep_co.is_sample_mixture,
            ..DemixParams::default()
        },
    )
    .unwrap();
    assert_eq!(drep_co.verdict, CisTransVerdict::SampleMixture);
    assert!(drep_co.consensus_mixture_gate_blocked);
    assert_eq!(drep_co.abundances.len(), 2);
}
