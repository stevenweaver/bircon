#[cfg(not(target_arch = "wasm32"))]
mod cli {
    use anyhow::{bail, Context, Result};
    use clap::{ArgAction, Parser, Subcommand};
    use std::collections::BTreeMap;
    use std::fs;
    use std::path::{Path, PathBuf};

    use bircon::call::{call_variants_from_bam, format_call_tsv, CallParams};
    use bircon::consensus::{build_consensus_from_bam, ConsensusParams, ConsensusReport};
    use bircon::demix::{
        demix_from_bam, demix_from_observations, observations_from_variant_table_str, DemixParams,
        SampleMixtureResult,
    };
    use bircon::pack::{load_pack_and_ref, parse_fasta_map, BarcodeSidecar};
    use bircon::phasing::CisTransVerdict;
    use bircon::primers::{analyze_bam_primers, PrimerDetectParams, PrimerReport};

    #[derive(Parser, Debug)]
    #[command(
        name = "bircon",
        version,
        about = "*eon-native read-level primer cliff masking, codon/MNM variant calling, mixture-aware consensus, cis/trans phasing, and Beta-Binomial MDL deconvolution"
    )]
    pub struct Cli {
        #[command(subcommand)]
        pub command: Commands,
    }

    #[derive(Subcommand, Debug)]
    pub enum Commands {
        /// Phase 1: Empirical 5'-cliff detection, BED library scheme matching, mate-overlap cross-check, and soft-mask emission
        Primers {
            #[arg(long)]
            bam: PathBuf,
            /// Reference FASTA (or provide `--pack` to load reference from an EGGMAN pack)
            #[arg(long)]
            ref_fasta: Option<PathBuf>,
            #[arg(long)]
            pack: Option<PathBuf>,
            /// Optional directory of primer `.bed` files or single `.bed` file (falls back to embedded schemes when omitted)
            #[arg(long)]
            bed_dir: Option<PathBuf>,
            #[arg(long, default_value_t = 20)]
            min_mapq: u8,
            #[arg(long, default_value_t = 15.0)]
            z_threshold: f64,
            #[arg(long, default_value_t = 0.10)]
            min_start_fraction: f64,
            #[arg(long, default_value_t = 28)]
            footprint_k: u32,
            #[arg(long, default_value_t = 0.45)]
            bed_match_min_frac: f64,
            #[arg(long)]
            out_json: PathBuf,
        },
        /// Phase 2: Soft-mask-respecting, paired-molecule deduplicated, MNM & codon-aware variant caller
        Call {
            #[arg(long)]
            bam: PathBuf,
            #[arg(long)]
            pack: PathBuf,
            #[arg(long)]
            ref_fasta: Option<PathBuf>,
            /// Precomputed `bircon primers` JSON report; if omitted and `--auto-primers true` is set, runs primer detection automatically
            #[arg(long)]
            mask_json: Option<PathBuf>,
            #[arg(long)]
            bed_dir: Option<PathBuf>,
            /// Enable or disable automatic primer cliff detection and soft-masking (`true` or `false`)
            #[arg(long, default_value_t = true, action = ArgAction::Set)]
            auto_primers: bool,
            #[arg(long, default_value_t = 20)]
            min_mapq: u8,
            #[arg(long, default_value_t = 20)]
            min_qual: u8,
            #[arg(long, default_value_t = 0.03)]
            min_freq: f64,
            #[arg(long, default_value_t = 10)]
            min_depth: u32,
            #[arg(long)]
            out_tsv: PathBuf,
            #[arg(long)]
            out_json: Option<PathBuf>,
        },
        /// Phase 2: Soft-mask-respecting, mixture-aware consensus assembler emitting FASTA + ambiguity & mixture-gate report
        Consensus {
            #[arg(long)]
            bam: PathBuf,
            #[arg(long)]
            pack: PathBuf,
            #[arg(long)]
            ref_fasta: Option<PathBuf>,
            #[arg(long)]
            mask_json: Option<PathBuf>,
            #[arg(long)]
            bed_dir: Option<PathBuf>,
            /// Enable or disable automatic primer cliff detection and soft-masking (`true` or `false`)
            #[arg(long, default_value_t = true, action = ArgAction::Set)]
            auto_primers: bool,
            #[arg(long, default_value_t = 20)]
            min_mapq: u8,
            #[arg(long, default_value_t = 20)]
            min_qual: u8,
            #[arg(long, default_value_t = 0.75)]
            min_freq: f64,
            #[arg(long, default_value_t = 0.80)]
            min_indel_freq: f64,
            /// Do not apply indels to the emitted consensus FASTA (majority deletions still emit `'N'` and sub-consensus deletions are recorded)
            #[arg(long, default_value_t = false)]
            no_consensus_indels: bool,
            #[arg(long, default_value_t = 5)]
            min_depth: u32,
            #[arg(long)]
            out_fasta: PathBuf,
            #[arg(long)]
            out_json: Option<PathBuf>,
        },
        /// Phase 3 + 4: Beta-Binomial MDL lineage deconvolution + residual novel mass + cis/trans mosaic phasing
        Demix {
            #[arg(long, default_value = "sample")]
            run_id: String,
            /// Input BAM (enables integrated primer soft-masking, invariant-site rho estimation, and cis/trans fragment phasing)
            #[arg(long, conflicts_with = "variants")]
            bam: Option<PathBuf>,
            /// Alternative input: variant table (`.json` or `.tsv` from `bircon call`)
            #[arg(long)]
            variants: Option<PathBuf>,
            #[arg(long)]
            pack: PathBuf,
            #[arg(long)]
            barcodes: PathBuf,
            #[arg(long)]
            ref_fasta: Option<PathBuf>,
            #[arg(long)]
            mask_json: Option<PathBuf>,
            /// Optional `bircon consensus` JSON report; when `is_sample_mixture == true`, gates off `ISOLATE_MOSAIC` calling
            #[arg(long)]
            consensus_json: Option<PathBuf>,
            #[arg(long)]
            bed_dir: Option<PathBuf>,
            /// Enable or disable automatic primer cliff detection and soft-masking (`true` or `false`)
            #[arg(long, default_value_t = true, action = ArgAction::Set)]
            auto_primers: bool,
            #[arg(long, default_value_t = 20)]
            min_mapq: u8,
            #[arg(long, default_value_t = 20)]
            min_qual: u8,
            #[arg(long, default_value_t = 10)]
            min_site_depth: u32,
            #[arg(long, default_value_t = 0.01)]
            min_abundance: f64,
            #[arg(long, default_value_t = 8)]
            max_support: usize,
            #[arg(long)]
            override_rho: Option<f64>,
            #[arg(long)]
            out_json: PathBuf,
        },
        /// Hard workflow edge gate: reads `ConsensusReport.is_sample_mixture` (and optional `SampleMixtureResult`)
        /// and withholds chimeric mixture consensus FASTAs from downstream mosaic callers (`eggman` / `rhiztype`).
        GateMosaic {
            #[arg(long)]
            consensus_json: PathBuf,
            #[arg(long)]
            demix_json: Option<PathBuf>,
            #[arg(long)]
            in_fasta: PathBuf,
            #[arg(long)]
            out_fasta: PathBuf,
            #[arg(long)]
            out_receipt_json: PathBuf,
            /// Exit with non-zero code (2) when sample is a mixture instead of emitting an empty gated FASTA
            #[arg(long, default_value_t = false)]
            fail_on_mixture: bool,
        },
    }

    pub(crate) fn validate_unit_interval_positive(flag: &str, val: f64) -> Result<()> {
        if !(val.is_finite() && val > 0.0 && val <= 1.0) {
            bail!(
                "`{}` must be finite and in (0.0, 1.0] (got {})",
                flag,
                val
            );
        }
        Ok(())
    }

    pub(crate) fn validate_positive_f64(flag: &str, val: f64) -> Result<()> {
        if !(val.is_finite() && val > 0.0) {
            bail!("`{}` must be finite and > 0.0 (got {})", flag, val);
        }
        Ok(())
    }

    pub(crate) fn validate_positive_u32(flag: &str, val: u32) -> Result<()> {
        if val == 0 {
            bail!("`{}` must be >= 1 (got 0)", flag);
        }
        Ok(())
    }

    pub(crate) fn validate_positive_usize(flag: &str, val: usize) -> Result<()> {
        if val == 0 {
            bail!("`{}` must be >= 1 (got 0)", flag);
        }
        Ok(())
    }

    pub(crate) fn validate_override_rho(val: Option<f64>) -> Result<()> {
        if let Some(r) = val {
            if !(r.is_finite() && (0.0..1.0).contains(&r)) {
                bail!(
                    "`--override-rho` must be finite and in [0.0, 1.0) (got {})",
                    r
                );
            }
        }
        Ok(())
    }

    pub(crate) fn compose_gate_mosaic_reason(
        consensus_is_mixture: bool,
        demix_is_mixture: bool,
        consensus_reason: &str,
    ) -> String {
        match (consensus_is_mixture, demix_is_mixture) {
            (true, true) => format!(
                "Blocked by both consensus mixture gate ({}) and demix SAMPLE_MIXTURE verdict",
                consensus_reason
            ),
            (true, false) => format!("Blocked by consensus mixture gate: {}", consensus_reason),
            (false, true) => {
                "Blocked by demix physical phasing verdict: SAMPLE_MIXTURE".to_string()
            }
            (false, false) => consensus_reason.to_string(),
        }
    }

    fn ensure_parent_dir(path: &Path) -> Result<()> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        Ok(())
    }

    fn resolve_primer_report(
        bam: &Path,
        ref_seqs: &BTreeMap<String, Vec<u8>>,
        mask_json: Option<&Path>,
        bed_dir: Option<&Path>,
        auto_primers: bool,
        min_mapq: u8,
    ) -> Result<Option<PrimerReport>> {
        if let Some(mj) = mask_json {
            let rep: PrimerReport = serde_json::from_slice(
                &fs::read(mj).with_context(|| format!("reading mask JSON {}", mj.display()))?,
            )?;
            return Ok(Some(rep));
        }
        if auto_primers {
            let p = PrimerDetectParams {
                min_mapq,
                ..PrimerDetectParams::default()
            };
            let rep = analyze_bam_primers(bam, ref_seqs, bed_dir, &p)?;
            return Ok(Some(rep));
        }
        Ok(None)
    }

    pub fn run() -> Result<()> {
        let cli = Cli::parse();
        match cli.command {
            Commands::Primers {
                bam,
                ref_fasta,
                pack,
                bed_dir,
                min_mapq,
                z_threshold,
                min_start_fraction,
                footprint_k,
                bed_match_min_frac,
                out_json,
            } => {
                validate_positive_f64("--z-threshold", z_threshold)?;
                validate_unit_interval_positive("--min-start-fraction", min_start_fraction)?;
                validate_positive_u32("--footprint-k", footprint_k)?;
                validate_unit_interval_positive("--bed-match-min-frac", bed_match_min_frac)?;

                let ref_seqs = if let Some(pdir) = pack {
                    load_pack_and_ref(&pdir, ref_fasta.as_deref())?.ref_seqs
                } else if let Some(rf) = ref_fasta {
                    parse_fasta_map(&fs::read_to_string(&rf)?)?
                } else {
                    bail!("Provide either `--ref-fasta` or `--pack` to `bircon primers`");
                };
                let params = PrimerDetectParams {
                    min_mapq,
                    z_threshold,
                    min_start_fraction,
                    footprint_k,
                    bed_match_min_frac,
                    ..PrimerDetectParams::default()
                };
                let report = analyze_bam_primers(&bam, &ref_seqs, bed_dir.as_deref(), &params)?;
                ensure_parent_dir(&out_json)?;
                let mut json_txt = serde_json::to_string_pretty(&report)?;
                json_txt.push('\n');
                fs::write(&out_json, json_txt)?;
            }
            Commands::Call {
                bam,
                pack,
                ref_fasta,
                mask_json,
                bed_dir,
                auto_primers,
                min_mapq,
                min_qual,
                min_freq,
                min_depth,
                out_tsv,
                out_json,
            } => {
                validate_unit_interval_positive("--min-freq", min_freq)?;
                validate_positive_u32("--min-depth", min_depth)?;

                let loaded = load_pack_and_ref(&pack, ref_fasta.as_deref())?;
                let prep = resolve_primer_report(
                    &bam,
                    &loaded.ref_seqs,
                    mask_json.as_deref(),
                    bed_dir.as_deref(),
                    auto_primers,
                    min_mapq,
                )?;
                let params = CallParams {
                    min_mapq,
                    min_qual,
                    min_freq,
                    min_depth,
                    ..CallParams::default()
                };
                let report = call_variants_from_bam(&bam, &loaded, prep.as_ref(), &params)?;
                ensure_parent_dir(&out_tsv)?;
                fs::write(&out_tsv, format_call_tsv(&report))?;
                if let Some(oj) = out_json {
                    ensure_parent_dir(&oj)?;
                    let mut j = serde_json::to_string_pretty(&report)?;
                    j.push('\n');
                    fs::write(&oj, j)?;
                }
            }
            Commands::Consensus {
                bam,
                pack,
                ref_fasta,
                mask_json,
                bed_dir,
                auto_primers,
                min_mapq,
                min_qual,
                min_freq,
                min_indel_freq,
                no_consensus_indels,
                min_depth,
                out_fasta,
                out_json,
            } => {
                validate_unit_interval_positive("--min-freq", min_freq)?;
                validate_unit_interval_positive("--min-indel-freq", min_indel_freq)?;
                validate_positive_u32("--min-depth", min_depth)?;

                let loaded = load_pack_and_ref(&pack, ref_fasta.as_deref())?;
                let prep = resolve_primer_report(
                    &bam,
                    &loaded.ref_seqs,
                    mask_json.as_deref(),
                    bed_dir.as_deref(),
                    auto_primers,
                    min_mapq,
                )?;
                let params = ConsensusParams {
                    min_mapq,
                    min_qual,
                    min_freq,
                    min_indel_freq,
                    no_consensus_indels,
                    min_depth,
                    ..ConsensusParams::default()
                };
                let (fasta, report) =
                    build_consensus_from_bam(&bam, &loaded, prep.as_ref(), &params)?;
                ensure_parent_dir(&out_fasta)?;
                fs::write(&out_fasta, fasta)?;
                if let Some(oj) = out_json {
                    ensure_parent_dir(&oj)?;
                    let mut j = serde_json::to_string_pretty(&report)?;
                    j.push('\n');
                    fs::write(&oj, j)?;
                }
            }
            Commands::Demix {
                run_id,
                bam,
                variants,
                pack,
                barcodes,
                ref_fasta,
                mask_json,
                consensus_json,
                bed_dir,
                auto_primers,
                min_mapq,
                min_qual,
                min_site_depth,
                min_abundance,
                max_support,
                override_rho,
                out_json,
            } => {
                validate_positive_u32("--min-site-depth", min_site_depth)?;
                validate_unit_interval_positive("--min-abundance", min_abundance)?;
                validate_positive_usize("--max-support", max_support)?;
                validate_override_rho(override_rho)?;

                let sidecar: BarcodeSidecar = serde_json::from_slice(
                    &fs::read(&barcodes)
                        .with_context(|| format!("reading barcodes {}", barcodes.display()))?,
                )?;
                let gate_blocked = if let Some(cj) = consensus_json {
                    let crep: ConsensusReport = serde_json::from_slice(
                        &fs::read(&cj)
                            .with_context(|| format!("reading consensus JSON {}", cj.display()))?,
                    )?;
                    crep.is_sample_mixture
                } else {
                    false
                };
                let params = DemixParams {
                    min_mapq,
                    min_qual,
                    min_site_depth,
                    min_abundance,
                    max_support,
                    override_rho,
                    consensus_mixture_gate_blocked: gate_blocked,
                    ..DemixParams::default()
                };
                let result = if let Some(bam_path) = bam {
                    let loaded = load_pack_and_ref(&pack, ref_fasta.as_deref())?;
                    let prep = resolve_primer_report(
                        &bam_path,
                        &loaded.ref_seqs,
                        mask_json.as_deref(),
                        bed_dir.as_deref(),
                        auto_primers,
                        min_mapq,
                    )?;
                    demix_from_bam(
                        &run_id,
                        &bam_path,
                        &loaded,
                        &sidecar,
                        prep.as_ref(),
                        &params,
                    )?
                } else if let Some(var_path) = variants {
                    let txt = fs::read_to_string(&var_path)?;
                    let table_obs = observations_from_variant_table_str(&txt, &sidecar, 100)?;
                    demix_from_observations(
                        &run_id,
                        &sidecar,
                        &table_obs.obs_by_contig,
                        None,
                        table_obs.rho_estimate,
                        &table_obs.primer_scheme_inferred,
                        &table_obs.library_structure_inferred,
                        &table_obs.mask_policy,
                        table_obs.coverage_assumed_from_median,
                        &params,
                    )?
                } else {
                    bail!("Provide either `--bam` or `--variants` to `bircon demix`");
                };

                ensure_parent_dir(&out_json)?;
                let mut j = serde_json::to_string_pretty(&result)?;
                j.push('\n');
                fs::write(&out_json, j)?;
            }
            Commands::GateMosaic {
                consensus_json,
                demix_json,
                in_fasta,
                out_fasta,
                out_receipt_json,
                fail_on_mixture,
            } => {
                if !in_fasta.is_file() {
                    bail!(
                        "Input FASTA `{}` does not exist or is not a regular file",
                        in_fasta.display()
                    );
                }
                let crep: ConsensusReport = serde_json::from_slice(
                    &fs::read(&consensus_json).with_context(|| {
                        format!("reading consensus JSON {}", consensus_json.display())
                    })?,
                )?;
                let demix_mixture = if let Some(dj) = demix_json {
                    let drep: SampleMixtureResult = serde_json::from_slice(
                        &fs::read(&dj)
                            .with_context(|| format!("reading demix JSON {}", dj.display()))?,
                    )?;
                    drep.verdict == CisTransVerdict::SampleMixture
                } else {
                    false
                };
                let blocked = crep.is_sample_mixture || demix_mixture;
                let reason = compose_gate_mosaic_reason(
                    crep.is_sample_mixture,
                    demix_mixture,
                    &crep.mixture_gate_reason,
                );
                let receipt = serde_json::json!({
                    "mosaic_calling_permitted": !blocked,
                    "consensus_is_sample_mixture": crep.is_sample_mixture,
                    "demix_is_sample_mixture": demix_mixture,
                    "reason": reason,
                });
                ensure_parent_dir(&out_receipt_json)?;
                let mut receipt_txt = serde_json::to_string_pretty(&receipt)?;
                receipt_txt.push('\n');
                fs::write(&out_receipt_json, receipt_txt)?;
                ensure_parent_dir(&out_fasta)?;
                if blocked {
                    fs::write(&out_fasta, b"")?;
                    if fail_on_mixture {
                        std::process::exit(2);
                    }
                } else {
                    fs::copy(&in_fasta, &out_fasta)?;
                }
            }
        }
        Ok(())
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn test_cli_flag_parsing_conflicts_and_auto_primers_bool() {
            let parsed = Cli::try_parse_from([
                "bircon",
                "consensus",
                "--bam",
                "in.bam",
                "--pack",
                "pack_dir",
                "--auto-primers",
                "false",
                "--no-consensus-indels",
                "--min-mapq",
                "30",
                "--out-fasta",
                "out.fa",
            ])
            .expect("valid consensus CLI flags must parse");

            match parsed.command {
                Commands::Consensus {
                    auto_primers,
                    no_consensus_indels,
                    min_mapq,
                    ..
                } => {
                    assert!(!auto_primers);
                    assert!(no_consensus_indels);
                    assert_eq!(min_mapq, 30);
                }
                _ => panic!("expected Consensus command"),
            }

            // Legacy `--no-auto-primers` must no longer exist
            assert!(Cli::try_parse_from([
                "bircon",
                "call",
                "--bam",
                "in.bam",
                "--pack",
                "pack_dir",
                "--no-auto-primers",
                "--out-tsv",
                "out.tsv",
            ])
            .is_err());

            // `--bam` and `--variants` on `demix` must conflict
            assert!(Cli::try_parse_from([
                "bircon",
                "demix",
                "--bam",
                "in.bam",
                "--variants",
                "in.tsv",
                "--pack",
                "pack_dir",
                "--barcodes",
                "barcodes.json",
                "--out-json",
                "out.json",
            ])
            .is_err());
        }

        #[test]
        fn test_cli_numeric_validation_and_gate_mosaic_reasons() {
            assert!(validate_unit_interval_positive("--min-indel-freq", 0.0).is_err());
            assert!(validate_unit_interval_positive("--min-indel-freq", f64::NAN).is_err());
            assert!(validate_unit_interval_positive("--min-indel-freq", f64::INFINITY).is_err());
            assert!(validate_unit_interval_positive("--min-indel-freq", 1.01).is_err());
            assert!(validate_unit_interval_positive("--min-indel-freq", 1.0).is_ok());

            assert!(validate_positive_f64("--z-threshold", 0.0).is_err());
            assert!(validate_positive_f64("--z-threshold", -5.0).is_err());
            assert!(validate_positive_f64("--z-threshold", f64::NAN).is_err());
            assert!(validate_positive_f64("--z-threshold", 15.0).is_ok());

            assert!(validate_override_rho(Some(-0.01)).is_err());
            assert!(validate_override_rho(Some(1.0)).is_err());
            assert!(validate_override_rho(Some(f64::NAN)).is_err());
            assert!(validate_override_rho(Some(0.0)).is_ok());
            assert!(validate_override_rho(Some(0.025)).is_ok());

            assert!(validate_positive_u32("--min-depth", 0).is_err());
            assert!(validate_positive_usize("--max-support", 0).is_err());

            let r_joint = compose_gate_mosaic_reason(true, true, "12_polymorphic_sites");
            assert!(r_joint.contains("both consensus mixture gate"));
            assert!(r_joint.contains("12_polymorphic_sites"));
            assert!(r_joint.contains("SAMPLE_MIXTURE"));

            let r_demix_only = compose_gate_mosaic_reason(false, true, "clonal_consensus");
            assert!(r_demix_only.contains("demix"));
            assert!(r_demix_only.contains("SAMPLE_MIXTURE"));
            assert!(!r_demix_only.contains("clonal_consensus"));

            let r_cons_only = compose_gate_mosaic_reason(true, false, "12_polymorphic_sites");
            assert!(r_cons_only.contains("consensus mixture gate"));

            let r_ok = compose_gate_mosaic_reason(false, false, "clonal_consensus");
            assert_eq!(r_ok, "clonal_consensus");
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn main() -> anyhow::Result<()> {
    cli::run()
}

#[cfg(target_arch = "wasm32")]
fn main() {}
