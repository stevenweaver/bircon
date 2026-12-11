use anyhow::{ bail, Result };
use clap::{ Parser, Subcommand };
use std::fs;
use std::path::PathBuf;

use bircon_barcodes::{
    build_sidecar_from_pack, format_sidecar_tsv, parse_fasta_ordered, sha256::sha256_bytes,
    tree_walk::{expand_pango_alias, walk_root_to_node_alleles, UsherNode},
    BarcodeSidecar, BuildOptions,
};

#[derive(Parser)]
#[command(name = "bircon-barcodes", version, about = "Deterministic barcode sidecar builder for EGGMAN packs")]
struct Cli {
    #[command(subcommand)]
    cmd: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Derive deterministic JSON (+ optional TSV) barcode sidecar from a read-only EGGMAN pack
    Build {
        #[arg(long)]
        pack: PathBuf,
        #[arg(long)]
        ref_fasta: Option<PathBuf>,
        #[arg(long)]
        out_json: PathBuf,
        #[arg(long)]
        out_tsv: Option<PathBuf>,
        #[arg(long, default_value_t = false)]
        include_certified_recombinants: bool,
        #[arg(long)]
        designation_release: Option<String>,
        #[arg(long)]
        usher_tree_date: Option<String>,
    },
    /// Verify an existing sidecar JSON's internal matrix_sha256 and rebuild parity
    Verify {
        #[arg(long)]
        sidecar: PathBuf,
        #[arg(long)]
        pack: PathBuf,
        #[arg(long)]
        ref_fasta: Option<PathBuf>,
    },
    /// Walk a JSON UShER mutation tree + Pango alias_key.json with reversion-aware root-to-tip allele tracking
    WalkUsher {
        #[arg(long)]
        tree_json: PathBuf,
        #[arg(long)]
        alias_key_json: PathBuf,
        #[arg(long)]
        ref_fasta: PathBuf,
        #[arg(long)]
        lineage: String,
        #[arg(long)]
        node_id: String,
        #[arg(long)]
        out_json: PathBuf,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Commands::Build {
            pack,
            ref_fasta,
            out_json,
            out_tsv,
            include_certified_recombinants,
            designation_release,
            usher_tree_date,
        } => {
            let opts = BuildOptions {
                include_certified_recombinants,
                designation_release,
                usher_tree_date,
            };
            let sidecar = build_sidecar_from_pack(&pack, ref_fasta.as_deref(), &opts)?;
            let mut json_bytes = serde_json::to_vec_pretty(&sidecar)?;
            json_bytes.push(b'\n');
            if let Some(parent) = out_json.parent() {
                if !parent.as_os_str().is_empty() {
                    fs::create_dir_all(parent)?;
                }
            }
            fs::write(&out_json, &json_bytes)?;
            let file_sha = sha256_bytes(&json_bytes);
            if let Some(tsv_path) = out_tsv {
                if let Some(parent) = tsv_path.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
                let mut tsv_txt = format_sidecar_tsv(&sidecar);
                if !tsv_txt.ends_with('\n') {
                    tsv_txt.push('\n');
                }
                fs::write(&tsv_path, tsv_txt)?;
            }
            println!(
                "Built {} (mode={}, contigs={}, matrix_sha256={}, file_sha256={})",
                out_json.display(),
                sidecar.derivation_mode,
                sidecar.contigs.len(),
                sidecar.provenance.matrix_sha256,
                file_sha
            );
        }
        Commands::Verify {
            sidecar: sidecar_path,
            pack,
            ref_fasta,
        } => {
            let existing_bytes = fs::read(&sidecar_path)?;
            let parsed: BarcodeSidecar = serde_json::from_slice(&existing_bytes)?;
            let include_crf = parsed.derivation_mode == "eggman_coarse_with_crf";
            let opts = BuildOptions {
                include_certified_recombinants: include_crf,
                designation_release: parsed.provenance.designation_release.clone(),
                usher_tree_date: parsed.provenance.usher_tree_date.clone(),
            };
            let rebuilt = build_sidecar_from_pack(&pack, ref_fasta.as_deref(), &opts)?;
            let mut rebuilt_bytes = serde_json::to_vec_pretty(&rebuilt)?;
            rebuilt_bytes.push(b'\n');
            if existing_bytes != rebuilt_bytes {
                bail!(
                    "Byte-identity check FAILED for {}",
                    sidecar_path.display()
                );
            }
            println!(
                "Verified byte-identical rebuild for {} (sha256={})",
                sidecar_path.display(),
                sha256_bytes(&existing_bytes)
            );
        }
        Commands::WalkUsher {
            tree_json,
            alias_key_json,
            ref_fasta,
            lineage,
            node_id,
            out_json,
        } => {
            let nodes_vec: Vec<UsherNode> = serde_json::from_slice(&fs::read(&tree_json)?)?;
            let nodes_map: std::collections::HashMap<String, UsherNode> = nodes_vec
                .into_iter()
                .map(|n| (n.node_id.clone(), n))
                .collect();
            let alias_map: std::collections::BTreeMap<String, serde_json::Value> =
                serde_json::from_slice(&fs::read(&alias_key_json)?)?;
            let refs = parse_fasta_ordered(&fs::read_to_string(&ref_fasta)?)?;
            let Some((_, ref_seq)) = refs.first() else {
                bail!("Empty reference FASTA");
            };
            let (expanded, is_recomb) = expand_pango_alias(&lineage, &alias_map);
            let alleles = walk_root_to_node_alleles(&nodes_map, &node_id, ref_seq)?;
            let payload = serde_json::json!({
                "lineage": lineage,
                "expanded_alias": expanded,
                "is_recombinant": is_recomb,
                "node_id": node_id,
                "alleles": alleles,
            });
            let mut walk_bytes = serde_json::to_vec_pretty(&payload)?;
            walk_bytes.push(b'\n');
            if let Some(parent) = out_json.parent() {
                if !parent.as_os_str().is_empty() {
                    fs::create_dir_all(parent)?;
                }
            }
            fs::write(&out_json, &walk_bytes)?;
        }
    }
    Ok(())
}
