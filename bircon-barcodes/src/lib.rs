//! Deterministic barcode sidecar derivation consuming read-only EGGMAN packs.

pub use bircon_sha256 as sha256;
pub mod tree_walk;

use anyhow::{ bail, Context, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, BTreeSet };
use std::fs;
use std::path::Path;

use crate::sha256::sha256_bytes;
use crate::tree_walk::{
    derive_recombinant_alleles, parse_splice_barcode, NucMut, RecombinantSpec,
};

pub type AlleleMap = BTreeMap<u32, char>;
type CertifiedProfileMap = BTreeMap<String, (String, Vec<u8>)>;
type LineageAlleleRecord = (String, String, Option<String>, AlleleMap);
type DonorSignatureGroup = (Vec<String>, AlleleMap);

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EggmanLandmark {
    pub short_name: String,
    pub start: u32,
    pub end: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EggmanBasalTrunk {
    pub name: String,
    pub is_pure_basal: bool,
    pub display_alias: Option<String>,
    pub clonal_certified_label: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EggmanManifest {
    pub pathogen_name: String,
    pub reference_name: String,
    pub pack_version: String,
    pub snapshot_date: String,
    pub ref_full_len: u32,
    pub coding_start: u32,
    pub coding_end: u32,
    pub is_segmented: bool,
    pub forbid_intra_segment_recomb: bool,
    pub landmarks: Vec<EggmanLandmark>,
    #[serde(default)]
    pub basal_trunks: Vec<EggmanBasalTrunk>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompendiumEntry {
    pub label: String,
    pub short_code: String,
    pub category: String,
    pub status: String,
    pub descriptive_name: String,
    pub structural_formula: String,
    pub backbone: String,
    pub hxb2_barcode: String,
    pub scope: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SidecarProvenance {
    pub profile_pack: String,
    pub pack_version: String,
    pub snapshot_date: String,
    pub designation_release: Option<String>,
    pub usher_tree_date: Option<String>,
    pub input_sha256: BTreeMap<String, String>,
    pub matrix_sha256: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LineageEntry {
    pub id: String,
    pub category: String,
    pub eggman_crosswalk: Option<String>,
    /// For segmented equivalence classes where multiple donors share identical sequence on one segment
    pub member_profiles: Vec<String>,
    pub n_defining_alleles: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiagnosticAlleleRow {
    pub pos: u32, // 1-based contig-local coordinate
    pub ref_base: char,
    pub alt_base: char,
    /// Sorted indices into `ContigBarcodeMatrix::lineages` that carry `(pos, alt_base)`
    pub lineage_indices: Vec<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContigBarcodeMatrix {
    pub contig: String,
    pub length: u32,
    pub coding_start: u32,
    pub coding_end: u32,
    /// Crucial MDL invariant: true |L| of the candidate lineage space searched (never post-pruning!)
    pub total_lineages_searched: usize,
    pub invariant_coding_sites: u32,
    pub lineages: Vec<LineageEntry>,
    pub sites: Vec<DiagnosticAlleleRow>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConstellationMapEntry {
    pub genotype_label: String,
    pub category: String,
    pub structural_formula: String,
    /// {segment_name -> donor_profile_name}
    pub segment_donors: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BarcodeSidecar {
    pub schema_version: String,
    pub derivation_mode: String,
    pub pathogen_name: String,
    pub is_segmented: bool,
    pub forbid_intra_segment_recomb: bool,
    pub provenance: SidecarProvenance,
    pub contigs: Vec<ContigBarcodeMatrix>,
    #[serde(default)]
    pub constellations: Vec<ConstellationMapEntry>,
}

#[derive(Debug, Clone)]
pub struct BuildOptions {
    pub include_certified_recombinants: bool,
    pub designation_release: Option<String>,
    pub usher_tree_date: Option<String>,
}

pub fn parse_fasta_ordered(text: &str) -> Result<Vec<(String, Vec<u8>)>> {
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    for raw_line in text.lines() {
        let line = raw_line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                records.push((name, std::mem::take(&mut cur_seq)));
            }
            let id = rest
                .split('|')
                .next()
                .unwrap_or(rest)
                .split_whitespace()
                .next()
                .unwrap_or(rest)
                .to_string();
            cur_name = Some(id);
        } else {
            for b in line.bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(name) = cur_name {
        records.push((name, cur_seq));
    }
    if records.is_empty() {
        bail!("No FASTA records found");
    }
    Ok(records)
}

fn parse_certified_tsv(text: &str) -> Result<CertifiedProfileMap> {
    let mut out = BTreeMap::new();
    for line in text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        out.insert(
            cols[0].to_string(),
            (
                cols[1].to_string(),
                cols[5].bytes().map(|b| b.to_ascii_uppercase()).collect(),
            ),
        );
    }
    Ok(out)
}

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

pub fn build_sidecar_from_pack(
    pack_dir: &Path,
    mapping_ref_fasta: Option<&Path>,
    opts: &BuildOptions,
) -> Result<BarcodeSidecar> {
    let pack_name = pack_dir
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown_pack")
        .to_string();

    let mut input_sha256 = BTreeMap::new();

    let manifest_bytes = fs::read(pack_dir.join("manifest.json"))
        .with_context(|| format!("reading {}/manifest.json", pack_dir.display()))?;
    input_sha256.insert("manifest.json".to_string(), sha256_bytes(&manifest_bytes));
    let manifest: EggmanManifest = serde_json::from_slice(&manifest_bytes)?;

    let profiles_bytes = fs::read(pack_dir.join("profiles.fasta"))
        .with_context(|| format!("reading {}/profiles.fasta", pack_dir.display()))?;
    input_sha256.insert("profiles.fasta".to_string(), sha256_bytes(&profiles_bytes));
    let profiles = parse_fasta_ordered(std::str::from_utf8(&profiles_bytes)?)?;

    let comp_path = pack_dir.join("compendium.json");
    let compendium: Vec<CompendiumEntry> = if comp_path.is_file() {
        let comp_bytes = fs::read(&comp_path)?;
        input_sha256.insert("compendium.json".to_string(), sha256_bytes(&comp_bytes));
        serde_json::from_slice(&comp_bytes)?
    } else {
        Vec::new()
    };

    let cert_path = pack_dir.join("certified_profiles.tsv");
    let certified_map = if cert_path.is_file() {
        let cert_bytes = fs::read(&cert_path)?;
        input_sha256.insert("certified_profiles.tsv".to_string(), sha256_bytes(&cert_bytes));
        parse_certified_tsv(std::str::from_utf8(&cert_bytes)?)?
    } else {
        BTreeMap::new()
    };

    let ref_records: BTreeMap<String, Vec<u8>> = if let Some(rf) = mapping_ref_fasta {
        let rb = fs::read(rf).with_context(|| format!("reading ref fasta {}", rf.display()))?;
        let fname = rf
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("reference.fasta");
        input_sha256.insert(format!("ref:{}", fname), sha256_bytes(&rb));
        parse_fasta_ordered(std::str::from_utf8(&rb)?)?
            .into_iter()
            .collect()
    } else {
        BTreeMap::new()
    };

    let mut crosswalk_by_trunk: BTreeMap<String, String> = BTreeMap::new();
    for bt in &manifest.basal_trunks {
        if let Some(lbl) = &bt.clonal_certified_label {
            crosswalk_by_trunk.insert(bt.name.clone(), lbl.clone());
        } else if let Some(alias) = &bt.display_alias {
            crosswalk_by_trunk.insert(bt.name.clone(), alias.clone());
        }
    }

    let mut contigs_out = Vec::new();
    let mut constellations_out = Vec::new();

    if !manifest.is_segmented {
        // Single-chromosome pathogen (e.g. SARS-CoV-2 NC_045512.2)
        let (contig_name, ref_seq) = if let Some((rn, rs)) = ref_records.iter().next() {
            (rn.clone(), rs.clone())
        } else {
            // Fall back to first profile (Wuhan-Hu-1 'B')
            ("NC_045512.2".to_string(), profiles[0].1.clone())
        };
        if ref_seq.len() != manifest.ref_full_len as usize {
            bail!(
                "Reference length {} != manifest ref_full_len {}",
                ref_seq.len(),
                manifest.ref_full_len
            );
        }

        let c_start = manifest.coding_start;
        let c_end = manifest.coding_end;
        if c_start < 1 || c_end < c_start || c_end > manifest.ref_full_len {
            bail!(
                "Invalid manifest coding interval {}..={} for ref_full_len {}",
                c_start,
                c_end,
                manifest.ref_full_len
            );
        }

        // Build parental allele maps in 1-based coordinates across coding_start..=coding_end
        let mut lineage_alleles: Vec<LineageAlleleRecord> = Vec::new();
        let mut donor_map: BTreeMap<String, AlleleMap> = BTreeMap::new();

        for (pname, pseq) in &profiles {
            if pseq.len() != ref_seq.len() {
                bail!("Profile {} length {} != ref {}", pname, pseq.len(), ref_seq.len());
            }
            let mut amap = BTreeMap::new();
            for pos in c_start..=c_end {
                let idx = (pos - 1) as usize;
                let rb = ref_seq[idx];
                let pb = pseq[idx];
                if is_acgt(rb) && is_acgt(pb) && pb != rb {
                    amap.insert(pos, pb as char);
                }
            }
            donor_map.insert(pname.clone(), amap.clone());
            let xw = Some(
                crosswalk_by_trunk
                    .get(pname)
                    .cloned()
                    .unwrap_or_else(|| pname.clone()),
            );
            lineage_alleles.push((pname.clone(), "Parental_Trunk".to_string(), xw, amap));
        }

        if opts.include_certified_recombinants {
            for ce in &compendium {
                if ce.category != "Certified_CRF" {
                    continue;
                }
                let segs = parse_splice_barcode(&ce.hxb2_barcode)?;
                // Compute post-recombination private substitutions by comparing spliced backbone vs certified_profiles.tsv
                let mut post_muts = Vec::new();
                let base_spec = RecombinantSpec {
                    lineage: ce.label.clone(),
                    segments: segs.clone(),
                    post_recomb_mutations: Vec::new(),
                };
                let spliced_only = derive_recombinant_alleles(&base_spec, &donor_map, &ref_seq)?;

                if let Some((_cat, cert_coding_seq)) = certified_map.get(&ce.label) {
                    let expected_coding_len = (c_end - c_start + 1) as usize;
                    if cert_coding_seq.len() == expected_coding_len {
                        for (offset, &cb) in cert_coding_seq
                            .iter()
                            .enumerate()
                            .take(expected_coding_len)
                        {
                            let pos = c_start + offset as u32;
                            if !is_acgt(cb) {
                                continue;
                            }
                            let ref_b = ref_seq[(pos - 1) as usize] as char;
                            let cur_b = spliced_only.get(&pos).copied().unwrap_or(ref_b);
                            let target_b = cb as char;
                            if target_b != cur_b {
                                post_muts.push(NucMut {
                                    pos,
                                    ref_base: cur_b,
                                    alt_base: target_b,
                                });
                            }
                        }
                    }
                }
                let full_spec = RecombinantSpec {
                    lineage: ce.label.clone(),
                    segments: segs,
                    post_recomb_mutations: post_muts,
                };
                let rec_alleles = derive_recombinant_alleles(&full_spec, &donor_map, &ref_seq)?;
                lineage_alleles.push((
                    ce.label.clone(),
                    "Certified_CRF".to_string(),
                    Some(ce.label.clone()),
                    rec_alleles,
                ));
            }
        }

        // Collect all diagnostic (pos, alt_base) rows in deterministic sorted order
        let mut all_alleles: BTreeMap<(u32, char), Vec<usize>> = BTreeMap::new();
        let mut var_positions: BTreeSet<u32> = BTreeSet::new();
        for (l_idx, (_id, _cat, _xw, amap)) in lineage_alleles.iter().enumerate() {
            for (&pos, &alt) in amap {
                all_alleles.entry((pos, alt)).or_default().push(l_idx);
                var_positions.insert(pos);
            }
        }

        let coding_len = c_end - c_start + 1;
        let invariant_coding_sites = coding_len.saturating_sub(var_positions.len() as u32);

        let lineages: Vec<LineageEntry> = lineage_alleles
            .iter()
            .map(|(id, cat, xw, amap)| LineageEntry {
                id: id.clone(),
                category: cat.clone(),
                eggman_crosswalk: xw.clone(),
                member_profiles: vec![id.clone()],
                n_defining_alleles: amap.len(),
            })
            .collect();

        let sites: Vec<DiagnosticAlleleRow> = all_alleles
            .into_iter()
            .map(|((pos, alt_base), lineage_indices)| DiagnosticAlleleRow {
                pos,
                ref_base: ref_seq[(pos - 1) as usize] as char,
                alt_base,
                lineage_indices,
            })
            .collect();

        contigs_out.push(ContigBarcodeMatrix {
            contig: contig_name,
            length: manifest.ref_full_len,
            coding_start: c_start,
            coding_end: c_end,
            total_lineages_searched: lineages.len(),
            invariant_coding_sites,
            lineages,
            sites,
        });
    } else {
        // Multi-segment pathogen (e.g. Influenza A 8-segment pack)
        for (dname, dseq_full) in &profiles {
            if dseq_full.len() != manifest.ref_full_len as usize {
                bail!(
                    "Profile {} length {} != manifest ref_full_len {}",
                    dname,
                    dseq_full.len(),
                    manifest.ref_full_len
                );
            }
        }
        let n_donors = profiles.len();
        for lm in &manifest.landmarks {
            let seg_name = &lm.short_name;
            if lm.start < 1 || lm.end < lm.start || lm.end > manifest.ref_full_len {
                bail!(
                    "Invalid landmark '{}' interval {}..={} for ref_full_len {}",
                    seg_name,
                    lm.start,
                    lm.end,
                    manifest.ref_full_len
                );
            }
            let seg_len = lm.end - lm.start + 1;
            let g_start0 = (lm.start - 1) as usize;
            let g_end0 = lm.end as usize;

            let seg_ref: Vec<u8> = if let Some(rs) = ref_records.get(seg_name) {
                if rs.len() != seg_len as usize {
                    bail!(
                        "Segment {} ref length {} != landmark length {}",
                        seg_name,
                        rs.len(),
                        seg_len
                    );
                }
                rs.clone()
            } else {
                profiles[0].1[g_start0..g_end0].to_vec()
            };

            // Group any segment-identical donor profiles into identifiable equivalence classes
            // while preserving total_lineages_searched = n_donors (10) for MDL penalty!
            let mut by_allele_signature: Vec<DonorSignatureGroup> = Vec::new();
            for (dname, dseq_full) in &profiles {
                if dseq_full.len() != manifest.ref_full_len as usize {
                    bail!(
                        "Profile {} length {} != manifest ref_full_len {}",
                        dname,
                        dseq_full.len(),
                        manifest.ref_full_len
                    );
                }
                let dseg = &dseq_full[g_start0..g_end0];
                let acgt_bases = dseg.iter().filter(|&&b| is_acgt(b)).count();
                // Skip unsequenced / N-masked segments in partial reassortant donor profiles so they
                // never masquerade as synthetic zero-allele reference-matching columns!
                if acgt_bases * 2 < (seg_len as usize) {
                    continue;
                }
                let mut amap = BTreeMap::new();
                for (offset, (&rb, &db)) in seg_ref.iter().zip(dseg.iter()).enumerate() {
                    if is_acgt(rb) && is_acgt(db) && db != rb {
                        amap.insert((offset + 1) as u32, db as char);
                    }
                }
                if let Some(existing) = by_allele_signature.iter_mut().find(|(_, m)| *m == amap) {
                    existing.0.push(dname.clone());
                } else {
                    by_allele_signature.push((vec![dname.clone()], amap));
                }
            }

            let mut all_alleles: BTreeMap<(u32, char), Vec<usize>> = BTreeMap::new();
            let mut var_positions: BTreeSet<u32> = BTreeSet::new();
            for (l_idx, (_members, amap)) in by_allele_signature.iter().enumerate() {
                for (&pos, &alt) in amap {
                    all_alleles.entry((pos, alt)).or_default().push(l_idx);
                    var_positions.insert(pos);
                }
            }

            let lineages: Vec<LineageEntry> = by_allele_signature
                .iter()
                .map(|(members, amap)| {
                    let primary = &members[0];
                    let id = if members.len() == 1 {
                        primary.clone()
                    } else {
                        members.join("/")
                    };
                    LineageEntry {
                        id,
                        category: "Segment_Donor".to_string(),
                        eggman_crosswalk: crosswalk_by_trunk.get(primary).cloned(),
                        member_profiles: members.clone(),
                        n_defining_alleles: amap.len(),
                    }
                })
                .collect();

            let sites: Vec<DiagnosticAlleleRow> = all_alleles
                .into_iter()
                .map(|((pos, alt_base), lineage_indices)| DiagnosticAlleleRow {
                    pos,
                    ref_base: seg_ref[(pos - 1) as usize] as char,
                    alt_base,
                    lineage_indices,
                })
                .collect();

            contigs_out.push(ContigBarcodeMatrix {
                contig: seg_name.clone(),
                length: seg_len,
                coding_start: 1,
                coding_end: seg_len,
                total_lineages_searched: n_donors,
                invariant_coding_sites: seg_len.saturating_sub(var_positions.len() as u32),
                lineages,
                sites,
            });
        }

        // Parse whole-genome constellations from compendium.json over the 8 landmarks
        for ce in &compendium {
            let segs = parse_splice_barcode(&ce.hxb2_barcode)?;
            let mut seg_donors = BTreeMap::new();
            for lm in &manifest.landmarks {
                for sp in &segs {
                    if sp.start <= lm.start && lm.end <= sp.end {
                        seg_donors.insert(lm.short_name.clone(), sp.donor_lineage.clone());
                        break;
                    }
                }
            }
            constellations_out.push(ConstellationMapEntry {
                genotype_label: ce.label.clone(),
                category: ce.category.clone(),
                structural_formula: ce.structural_formula.clone(),
                segment_donors: seg_donors,
            });
        }
    }

    let mode = if opts.include_certified_recombinants {
        "eggman_coarse_with_crf"
    } else {
        "eggman_coarse"
    };

    // Compute canonical SHA-256 of the contigs + constellations payload
    let canonical_payload = serde_json::to_vec(&(&contigs_out, &constellations_out))?;
    let matrix_sha256 = sha256_bytes(&canonical_payload);

    Ok(BarcodeSidecar {
        schema_version: "bircon-barcode-sidecar/1".to_string(),
        derivation_mode: mode.to_string(),
        pathogen_name: manifest.pathogen_name,
        is_segmented: manifest.is_segmented,
        forbid_intra_segment_recomb: manifest.forbid_intra_segment_recomb,
        provenance: SidecarProvenance {
            profile_pack: pack_name,
            pack_version: manifest.pack_version,
            snapshot_date: manifest.snapshot_date,
            designation_release: opts.designation_release.clone(),
            usher_tree_date: opts.usher_tree_date.clone(),
            input_sha256,
            matrix_sha256,
        },
        contigs: contigs_out,
        constellations: constellations_out,
    })
}

/// Render flat deterministic TSV representation (`contig\tpos\tref\talt\tcarriers`)
pub fn format_sidecar_tsv(sidecar: &BarcodeSidecar) -> String {
    let mut out = String::from("#contig\tpos\tref\talt\ttotal_L\tcarrier_lineages\n");
    for c in &sidecar.contigs {
        for s in &c.sites {
            let names: Vec<&str> = s
                .lineage_indices
                .iter()
                .map(|&idx| c.lineages[idx].id.as_str())
                .collect();
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\n",
                c.contig,
                s.pos,
                s.ref_base,
                s.alt_base,
                c.total_lineages_searched,
                names.join(",")
            ));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

    fn temp_pack_dir(tag: &str) -> std::path::PathBuf {
        let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "bircon_barcodes_test_{}_{}_{}",
            tag,
            std::process::id(),
            id
        ));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_single_contig_coding_bounds_and_truncated_profile() {
        let opts = BuildOptions {
            include_certified_recombinants: false,
            designation_release: None,
            usher_tree_date: None,
        };

        // 1. coding_start == 0
        let d0 = temp_pack_dir("c_start_zero");
        fs::write(
            d0.join("manifest.json"),
            r#"{
                "pathogen_name": "SC2",
                "reference_name": "NC_045512.2",
                "pack_version": "0.2.0",
                "snapshot_date": "2026-01-01",
                "ref_full_len": 12,
                "coding_start": 0,
                "coding_end": 12,
                "is_segmented": false,
                "forbid_intra_segment_recomb": false,
                "landmarks": []
            }"#,
        )
        .unwrap();
        fs::write(d0.join("profiles.fasta"), ">B\nAAAAAAAAAAAA\n").unwrap();
        assert!(build_sidecar_from_pack(&d0, None, &opts).is_err());
        let _ = fs::remove_dir_all(&d0);

        // 2. coding_start > coding_end (guards against c_end - c_start + 1 underflow)
        let d1 = temp_pack_dir("c_inverted");
        fs::write(
            d1.join("manifest.json"),
            r#"{
                "pathogen_name": "SC2",
                "reference_name": "NC_045512.2",
                "pack_version": "0.2.0",
                "snapshot_date": "2026-01-01",
                "ref_full_len": 12,
                "coding_start": 10,
                "coding_end": 5,
                "is_segmented": false,
                "forbid_intra_segment_recomb": false,
                "landmarks": []
            }"#,
        )
        .unwrap();
        fs::write(d1.join("profiles.fasta"), ">B\nAAAAAAAAAAAA\n").unwrap();
        assert!(build_sidecar_from_pack(&d1, None, &opts).is_err());
        let _ = fs::remove_dir_all(&d1);

        // 3. coding_end > ref_full_len
        let d2 = temp_pack_dir("c_exceeds");
        fs::write(
            d2.join("manifest.json"),
            r#"{
                "pathogen_name": "SC2",
                "reference_name": "NC_045512.2",
                "pack_version": "0.2.0",
                "snapshot_date": "2026-01-01",
                "ref_full_len": 12,
                "coding_start": 1,
                "coding_end": 15,
                "is_segmented": false,
                "forbid_intra_segment_recomb": false,
                "landmarks": []
            }"#,
        )
        .unwrap();
        fs::write(d2.join("profiles.fasta"), ">B\nAAAAAAAAAAAA\n").unwrap();
        assert!(build_sidecar_from_pack(&d2, None, &opts).is_err());
        let _ = fs::remove_dir_all(&d2);

        // 4. Truncated secondary profile
        let d3 = temp_pack_dir("c_trunc_prof");
        fs::write(
            d3.join("manifest.json"),
            r#"{
                "pathogen_name": "SC2",
                "reference_name": "NC_045512.2",
                "pack_version": "0.2.0",
                "snapshot_date": "2026-01-01",
                "ref_full_len": 12,
                "coding_start": 1,
                "coding_end": 12,
                "is_segmented": false,
                "forbid_intra_segment_recomb": false,
                "landmarks": []
            }"#,
        )
        .unwrap();
        fs::write(
            d3.join("profiles.fasta"),
            ">B\nAAAAAAAAAAAA\n>BA.1\nAAAAAA\n",
        )
        .unwrap();
        assert!(build_sidecar_from_pack(&d3, None, &opts).is_err());
        let _ = fs::remove_dir_all(&d3);
    }

    #[test]
    fn test_segmented_landmark_bounds_and_truncated_profile() {
        let opts = BuildOptions {
            include_certified_recombinants: false,
            designation_release: None,
            usher_tree_date: None,
        };

        // 1. Inverted landmark lm.start > lm.end (must error cleanly BEFORE lm.end - lm.start + 1)
        let d_inv = temp_pack_dir("seg_inv_lm");
        fs::write(
            d_inv.join("manifest.json"),
            r#"{
                "pathogen_name": "FluA",
                "reference_name": "FluA-8seg",
                "pack_version": "0.2.0",
                "snapshot_date": "2026-01-01",
                "ref_full_len": 12,
                "coding_start": 1,
                "coding_end": 12,
                "is_segmented": true,
                "forbid_intra_segment_recomb": true,
                "landmarks": [
                    {"short_name": "HA", "start": 8, "end": 4}
                ]
            }"#,
        )
        .unwrap();
        fs::write(d_inv.join("profiles.fasta"), ">D1\nAAAAAAAAAAAA\n").unwrap();
        assert!(build_sidecar_from_pack(&d_inv, None, &opts).is_err());
        let _ = fs::remove_dir_all(&d_inv);

        // 2. Landmark start == 0 and landmark end > ref_full_len
        for (start, end, tag) in [(0u32, 6u32, "seg_zero_lm"), (7u32, 16u32, "seg_oob_lm")] {
            let d = temp_pack_dir(tag);
            fs::write(
                d.join("manifest.json"),
                format!(
                    r#"{{
                        "pathogen_name": "FluA",
                        "reference_name": "FluA-8seg",
                        "pack_version": "0.2.0",
                        "snapshot_date": "2026-01-01",
                        "ref_full_len": 12,
                        "coding_start": 1,
                        "coding_end": 12,
                        "is_segmented": true,
                        "forbid_intra_segment_recomb": true,
                        "landmarks": [
                            {{"short_name": "HA", "start": {}, "end": {}}}
                        ]
                    }}"#,
                    start, end
                ),
            )
            .unwrap();
            fs::write(d.join("profiles.fasta"), ">D1\nAAAAAAAAAAAA\n").unwrap();
            assert!(build_sidecar_from_pack(&d, None, &opts).is_err());
            let _ = fs::remove_dir_all(&d);
        }

        // 3. Truncated donor profile in segmented pack (must return Err instead of slice panic)
        let d_trunc = temp_pack_dir("seg_trunc_donor");
        fs::write(
            d_trunc.join("manifest.json"),
            r#"{
                "pathogen_name": "FluA",
                "reference_name": "FluA-8seg",
                "pack_version": "0.2.0",
                "snapshot_date": "2026-01-01",
                "ref_full_len": 12,
                "coding_start": 1,
                "coding_end": 12,
                "is_segmented": true,
                "forbid_intra_segment_recomb": true,
                "landmarks": [
                    {"short_name": "HA", "start": 1, "end": 6},
                    {"short_name": "NA", "start": 7, "end": 12}
                ]
            }"#,
        )
        .unwrap();
        fs::write(
            d_trunc.join("profiles.fasta"),
            ">D1\nAAAAAAAAAAAA\n>D2_TRUNCATED\nAAAAAA\n",
        )
        .unwrap();
        let err = build_sidecar_from_pack(&d_trunc, None, &opts).unwrap_err();
        assert!(err.to_string().contains("D2_TRUNCATED"));
        let _ = fs::remove_dir_all(&d_trunc);
    }
}
