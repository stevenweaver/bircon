#[cfg(not(target_arch = "wasm32"))]
mod cli {
    use anyhow::{ bail, Context, Result };
    use clap::{ Parser, Subcommand };
    use std::fs;
    use std::path::PathBuf;

    use bircon::call::{ call_variants_from_bam, format_call_tsv, CallParams };
    use bircon::consensus::{ build_consensus_from_bam, ConsensusParams, ConsensusReport };
    use bircon::demix::{
        demix_from_bam, demix_from_observations, observations_from_variant_table_str, DemixParams,
        SampleMixtureResult,
    };
    use bircon::pack::{ load_pack_and_ref, parse_fasta_map, BarcodeSidecar };
    use bircon::phasing::CisTransVerdict;
    use bircon::primers::{ analyze_bam_primers, PrimerDetectParams, PrimerReport };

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
            /// Optional directory of primer `.bed` files or single `.bed` file
            #[arg(long)]
            bed_dir: Option<PathBuf>,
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
            /// Precomputed `bircon primers` JSON report; if omitted and `--auto-primers` is set, runs primer detection automatically
            #[arg(long)]
            mask_json: Option<PathBuf>,
            #[arg(long)]
            bed_dir: Option<PathBuf>,
            #[arg(long, default_value_t = true)]
            auto_primers: bool,
            /// Explicitly disable automatic primer cliff detection and soft-masking
            #[arg(long, default_value_t = false)]
            no_auto_primers: bool,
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
            #[arg(long, default_value_t = true)]
            auto_primers: bool,
            /// Explicitly disable automatic primer cliff detection and soft-masking
            #[arg(long, default_value_t = false)]
            no_auto_primers: bool,
            #[arg(long, default_value_t = 20)]
            min_qual: u8,
            #[arg(long, default_value_t = 0.75)]
            min_freq: f64,
            #[arg(long, default_value_t = 0.80)]
            min_indel_freq: f64,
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
            #[arg(long)]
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
            #[arg(long, default_value_t = true)]
            auto_primers: bool,
            /// Explicitly disable automatic primer cliff detection and soft-masking
            #[arg(long, default_value_t = false)]
            no_auto_primers: bool,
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

    fn resolve_primer_report(
        bam: &PathBuf,
        ref_seqs: &std::collections::BTreeMap<String, Vec<u8>>,
        mask_json: Option<&PathBuf>,
        bed_dir: Option<&PathBuf>,
        auto_primers: bool,
    ) -> Result<Option<PrimerReport>> {
        if let Some(mj) = mask_json {
            let rep: PrimerReport = serde_json::from_slice(
                &fs::read(mj).with_context(|| format!("reading mask JSON {}", mj.display()))?,
            )?;
            return Ok(Some(rep));
        }
        if auto_primers {
            let p = PrimerDetectParams::default();
            let rep = analyze_bam_primers(bam, ref_seqs, bed_dir.map(|x| x.as_path()), &p)?;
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
                z_threshold,
                min_start_fraction,
                footprint_k,
                bed_match_min_frac,
                out_json,
            } => {
                let ref_seqs = if let Some(pdir) = pack {
                    load_pack_and_ref(&pdir, ref_fasta.as_deref())?.ref_seqs
                } else if let Some(rf) = ref_fasta {
                    parse_fasta_map(&fs::read_to_string(&rf)?)?
                } else {
                    bail!("Provide either `--ref-fasta` or `--pack` to `bircon primers`");
                };
                let params = PrimerDetectParams {
                    z_threshold,
                    min_start_fraction,
                    footprint_k,
                    bed_match_min_frac,
                    ..PrimerDetectParams::default()
                };
                let report = analyze_bam_primers(&bam, &ref_seqs, bed_dir.as_deref(), &params)?;
                if let Some(parent) = out_json.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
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
                no_auto_primers,
                min_qual,
                min_freq,
                min_depth,
                out_tsv,
                out_json,
            } => {
                let loaded = load_pack_and_ref(&pack, ref_fasta.as_deref())?;
                let prep = resolve_primer_report(
                    &bam,
                    &loaded.ref_seqs,
                    mask_json.as_ref(),
                    bed_dir.as_ref(),
                    auto_primers && !no_auto_primers,
                )?;
                let params = CallParams {
                    min_qual,
                    min_freq,
                    min_depth,
                    ..CallParams::default()
                };
                let report = call_variants_from_bam(&bam, &loaded, prep.as_ref(), &params)?;
                if let Some(parent) = out_tsv.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
                fs::write(&out_tsv, format_call_tsv(&report))?;
                if let Some(oj) = out_json {
                    if let Some(parent) = oj.parent() {
                        if !parent.as_os_str().is_empty() {
                            fs::create_dir_all(parent)?;
                        }
                    }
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
                no_auto_primers,
                min_qual,
                min_freq,
                min_indel_freq,
                min_depth,
                out_fasta,
                out_json,
            } => {
                let loaded = load_pack_and_ref(&pack, ref_fasta.as_deref())?;
                let prep = resolve_primer_report(
                    &bam,
                    &loaded.ref_seqs,
                    mask_json.as_ref(),
                    bed_dir.as_ref(),
                    auto_primers && !no_auto_primers,
                )?;
                let params = ConsensusParams {
                    min_qual,
                    min_freq,
                    min_indel_freq,
                    min_depth,
                    ..ConsensusParams::default()
                };
                let (fasta, report) =
                    build_consensus_from_bam(&bam, &loaded, prep.as_ref(), &params)?;
                if let Some(parent) = out_fasta.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
                fs::write(&out_fasta, fasta)?;
                if let Some(oj) = out_json {
                    if let Some(parent) = oj.parent() {
                        if !parent.as_os_str().is_empty() {
                            fs::create_dir_all(parent)?;
                        }
                    }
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
                no_auto_primers,
                min_qual,
                min_site_depth,
                min_abundance,
                max_support,
                override_rho,
                out_json,
            } => {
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
                        mask_json.as_ref(),
                        bed_dir.as_ref(),
                        auto_primers && !no_auto_primers,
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
                    let (obs, rho_est, scheme, m_pol) =
                        observations_from_variant_table_str(&txt, &sidecar, 100)?;
                    demix_from_observations(
                        &run_id,
                        &sidecar,
                        &obs,
                        None,
                        rho_est,
                        &scheme,
                        &m_pol,
                        &params,
                    )?
                } else {
                    bail!("Provide either `--bam` or `--variants` to `bircon demix`");
                };

                if let Some(parent) = out_json.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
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
                let crep: ConsensusReport = serde_json::from_slice(&fs::read(&consensus_json)?)?;
                let demix_mixture = if let Some(dj) = demix_json {
                    let drep: SampleMixtureResult = serde_json::from_slice(&fs::read(&dj)?)?;
                    drep.verdict == CisTransVerdict::SampleMixture
                } else {
                    false
                };
                let blocked = crep.is_sample_mixture || demix_mixture;
                let receipt = serde_json::json!({
                    "mosaic_calling_permitted": !blocked,
                    "consensus_is_sample_mixture": crep.is_sample_mixture,
                    "demix_is_sample_mixture": demix_mixture,
                    "reason": crep.mixture_gate_reason,
                });
                if let Some(p) = out_receipt_json.parent() {
                    if !p.as_os_str().is_empty() {
                        fs::create_dir_all(p)?;
                    }
                }
                fs::write(&out_receipt_json, serde_json::to_vec_pretty(&receipt)?)?;
                if let Some(p) = out_fasta.parent() {
                    if !p.as_os_str().is_empty() {
                        fs::create_dir_all(p)?;
                    }
                }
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
}

#[cfg(not(target_arch = "wasm32"))]
fn main() -> anyhow::Result<()> {
    cli::run()
}

#[cfg(target_arch = "wasm32")]
fn main() {}
