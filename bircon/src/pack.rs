//! EGGMAN pack reader, BarcodeSidecar schema, genetic code translation (referencing `cawlign`),
//! and spliced / ribosomal-frameshift exon-to-codon coordinate mapping:
//!   - SARS-CoV-2 `NC_045512.2`: 28 products including the `nt 13,468` `-1` ribosomal frameshift
//!     on `RdRp` (`13442..=13468` + `13468..=16236`) and `ORF1b` (`13468..=21552`)
//!   - Influenza A `PP755589-PP755596`: 10 products across 8 segments including spliced `M2`
//!     (`MP 1..=26` + `715..=979`, split codon 9 at `[25, 26, 715]`) and spliced `NS2`
//!     (`NS 1..=30` + `503..=835`).

use anyhow::{ bail, Context, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, HashMap };
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EggmanLandmark {
    pub short_name: String,
    pub start: u32,
    pub end: u32,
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
    pub member_profiles: Vec<String>,
    pub n_defining_alleles: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiagnosticAlleleRow {
    pub pos: u32,
    pub ref_base: char,
    pub alt_base: char,
    pub lineage_indices: Vec<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContigBarcodeMatrix {
    pub contig: String,
    pub length: u32,
    pub coding_start: u32,
    pub coding_end: u32,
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

/// One translated coding product on a single contig/segment.
#[derive(Debug, Clone)]
pub struct CodingProduct {
    pub name: String,
    pub contig: String,
    pub is_primary_orf: bool,
    /// Ordered list of 1-based genomic coordinates `(pos1, pos2, pos3)` for each codon `1..=N_codons`
    /// (may include terminal stop codon if present). Handles ribosomal frameshifts (shared base `13468`)
    /// and spliced junction split codons (e.g. `M2` codon 9 `(25, 26, 715)`).
    pub codons: Vec<[u32; 3]>,
}

#[derive(Debug, Clone, Copy)]
pub struct CodonHit {
    pub product_idx: usize,
    pub codon_1based: u32,
    pub offset_in_codon: u8, // 0, 1, or 2
}

pub struct LoadedPack {
    pub pack_name: String,
    pub manifest: EggmanManifest,
    /// Contig sequences `{contig_name -> 0-indexed uppercase bytes}`
    pub ref_seqs: BTreeMap<String, Vec<u8>>,
    pub products: Vec<CodingProduct>,
    /// Fast lookup: `(contig_name, pos_1based) -> Vec<CodonHit>`
    pub pos_to_codons: HashMap<(String, u32), Vec<CodonHit>>,
}

pub fn parse_fasta_map(text: &str) -> Result<BTreeMap<String, Vec<u8>>> {
    let mut out = BTreeMap::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                out.insert(name, std::mem::take(&mut cur_seq));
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
        out.insert(name, cur_seq);
    }
    if out.is_empty() {
        bail!("Empty FASTA input");
    }
    Ok(out)
}

fn exons_to_codons(exons: &[(u32, u32)]) -> Vec<[u32; 3]> {
    let mut coords = Vec::new();
    for &(s, e) in exons {
        for p in s..=e {
            coords.push(p);
        }
    }
    coords
        .chunks_exact(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect()
}

pub fn load_pack_and_ref(pack_dir: &Path, ref_fasta: Option<&Path>) -> Result<LoadedPack> {
    let pack_name = pack_dir
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown_pack")
        .to_string();
    let manifest_bytes = fs::read(pack_dir.join("manifest.json"))
        .with_context(|| format!("reading {}/manifest.json", pack_dir.display()))?;
    let manifest: EggmanManifest = serde_json::from_slice(&manifest_bytes)?;

    let ref_seqs = if let Some(rf) = ref_fasta {
        parse_fasta_map(&fs::read_to_string(rf)?)?
    } else {
        let prof_text = fs::read_to_string(pack_dir.join("profiles.fasta"))?;
        let prof_map = parse_fasta_map(&prof_text)?;
        let first_seq = prof_map
            .values()
            .next()
            .ok_or_else(|| anyhow::anyhow!("No profiles in profiles.fasta"))?;
        if !manifest.is_segmented {
            BTreeMap::from([("NC_045512.2".to_string(), first_seq.clone())])
        } else {
            let mut m = BTreeMap::new();
            for lm in &manifest.landmarks {
                let s0 = (lm.start - 1) as usize;
                let e0 = lm.end as usize;
                m.insert(lm.short_name.clone(), first_seq[s0..e0].to_vec());
            }
            m
        }
    };

    let mut products = Vec::new();
    if !manifest.is_segmented && manifest.ref_full_len == 29903 {
        // SARS-CoV-2 NC_045512.2 exact coding products including the nt 13,468 -1 ribosomal frameshift!
        let contig = ref_seqs
            .keys()
            .next()
            .cloned()
            .unwrap_or_else(|| "NC_045512.2".to_string());
        let sc2_defs: &[(&str, bool, &[(u32, u32)])] = &[
            ("leader", false, &[(266, 805)]),
            ("nsp2", false, &[(806, 2719)]),
            ("nsp3", false, &[(2720, 8554)]),
            ("nsp4", false, &[(8555, 10054)]),
            ("3C", false, &[(10055, 10972)]),
            ("nsp6", false, &[(10973, 11842)]),
            ("nsp7", false, &[(11843, 12091)]),
            ("nsp8", false, &[(12092, 12685)]),
            ("nsp9", false, &[(12686, 13024)]),
            ("nsp10", false, &[(13025, 13441)]),
            // RdRp (nsp12) -1 programmed ribosomal frameshift at slippery C13468:
            // Exon 1 = 13442..=13468 (9 codons), Exon 2 = 13468..=16236 (923 codons) -> 932 aa
            ("RdRp", true, &[(13442, 13468), (13468, 16236)]),
            ("helicase", false, &[(16237, 18039)]),
            ("exonuclease", false, &[(18040, 19620)]),
            ("endornase", false, &[(19621, 20658)]),
            ("methyltransferase", false, &[(20659, 21552)]),
            ("nsp11", false, &[(13442, 13480)]),
            ("ORF1a", true, &[(266, 13483)]),
            ("ORF1b", true, &[(13468, 21555)]),
            ("S", true, &[(21563, 25384)]),
            ("ORF3a", true, &[(25393, 26220)]),
            ("E", true, &[(26245, 26472)]),
            ("M", true, &[(26523, 27191)]),
            ("ORF6", true, &[(27202, 27387)]),
            ("ORF7a", true, &[(27394, 27759)]),
            ("ORF7b", false, &[(27756, 27887)]),
            ("ORF8", true, &[(27894, 28259)]),
            ("N", true, &[(28274, 29533)]),
            ("ORF10", true, &[(29558, 29674)]),
        ];
        for &(pname, primary, exons) in sc2_defs {
            products.push(CodingProduct {
                name: pname.to_string(),
                contig: contig.clone(),
                is_primary_orf: primary,
                codons: exons_to_codons(exons),
            });
        }
    } else if manifest.is_segmented && manifest.ref_full_len == 13136 {
        // Influenza A 8-segment coding pack including spliced M2 (split codon 9) and spliced NS2!
        let flu_defs: &[(&str, &str, bool, &[(u32, u32)])] = &[
            ("PB2", "PB2", true, &[(1, 2280)]),
            ("PB1", "PB1", true, &[(1, 2274)]),
            ("PA", "PA", true, &[(1, 2151)]),
            ("HA", "HA", true, &[(1, 1704)]),
            ("NP", "NP", true, &[(1, 1497)]),
            ("NA", "NA", true, &[(1, 1410)]),
            ("M1", "MP", true, &[(1, 759)]),
            // Spliced M2: exon1 1..=26 + exon2 715..=982 (97 aa + stop 980..=982; split codon 9 = [25, 26, 715])
            ("M2", "MP", true, &[(1, 26), (715, 982)]),
            ("NS1", "NS", true, &[(1, 693)]),
            // Spliced NS2/NEP: exon1 1..=30 + exon2 503..=838 (121 aa + stop 836..=838)
            ("NS2", "NS", true, &[(1, 30), (503, 838)]),
        ];
        for &(pname, seg, primary, exons) in flu_defs {
            products.push(CodingProduct {
                name: pname.to_string(),
                contig: seg.to_string(),
                is_primary_orf: primary,
                codons: exons_to_codons(exons),
            });
        }
    } else {
        // Generic pack landmarks
        for lm in &manifest.landmarks {
            let cname = if manifest.is_segmented {
                lm.short_name.clone()
            } else {
                ref_seqs.keys().next().cloned().unwrap_or_else(|| lm.short_name.clone())
            };
            let (s, e) = if manifest.is_segmented {
                (1, lm.end - lm.start + 1)
            } else {
                (lm.start, lm.end)
            };
            products.push(CodingProduct {
                name: lm.short_name.clone(),
                contig: cname,
                is_primary_orf: true,
                codons: exons_to_codons(&[(s, e)]),
            });
        }
    }

    let mut pos_to_codons: HashMap<(String, u32), Vec<CodonHit>> = HashMap::new();
    for (p_idx, prod) in products.iter().enumerate() {
        for (c_idx, trip) in prod.codons.iter().enumerate() {
            for (off, &gpos) in trip.iter().enumerate() {
                pos_to_codons
                    .entry((prod.contig.clone(), gpos))
                    .or_default()
                    .push(CodonHit {
                        product_idx: p_idx,
                        codon_1based: (c_idx + 1) as u32,
                        offset_in_codon: off as u8,
                    });
            }
        }
    }

    Ok(LoadedPack {
        pack_name,
        manifest,
        ref_seqs,
        products,
        pos_to_codons,
    })
}

/// Standard genetic code translation (matching `cawlign` universal genetic code).
pub fn translate_codon(c: [u8; 3]) -> char {
    match &[c[0].to_ascii_uppercase(), c[1].to_ascii_uppercase(), c[2].to_ascii_uppercase()] {
        b"TTT" | b"TTC" => 'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => 'L',
        b"ATT" | b"ATC" | b"ATA" => 'I',
        b"ATG" => 'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => 'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => 'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => 'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => 'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => 'A',
        b"TAT" | b"TAC" => 'Y',
        b"TAA" | b"TAG" | b"TGA" => '*',
        b"CAT" | b"CAC" => 'H',
        b"CAA" | b"CAG" => 'Q',
        b"AAT" | b"AAC" => 'N',
        b"AAA" | b"AAG" => 'K',
        b"GAT" | b"GAC" => 'D',
        b"GAA" | b"GAG" => 'E',
        b"TGT" | b"TGC" => 'C',
        b"TGG" => 'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => 'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => 'G',
        _ => 'X',
    }
}

/// IUPAC ambiguity symbol from bitmask `bit 0=A, 1=C, 2=G, 3=T`.
pub fn iupac_from_mask(mask: u8) -> char {
    match mask & 0x0f {
        0b0001 => 'A',
        0b0010 => 'C',
        0b0100 => 'G',
        0b1000 => 'T',
        0b0101 => 'R', // A/G
        0b1010 => 'Y', // C/T
        0b0110 => 'S', // C/G
        0b1001 => 'W', // A/T
        0b1100 => 'K', // G/T
        0b0011 => 'M', // A/C
        0b1110 => 'B', // C/G/T
        0b1101 => 'D', // A/G/T
        0b1011 => 'H', // A/C/T
        0b0111 => 'V', // A/C/G
        0b1111 => 'N',
        _ => 'N',
    }
}

/// Canonicalize contig aliases (e.g. `MN908947.3` <-> `NC_045512.2` for Wuhan-Hu-1 SARS-CoV-2).
pub fn canonical_contig_alias<'a>(name: &'a str, known_contigs: &BTreeMap<String, Vec<u8>>) -> String {
    let trimmed = name.split('|').next().unwrap_or(name).trim();
    if known_contigs.contains_key(trimmed) {
        return trimmed.to_string();
    }
    if matches!(trimmed, "MN908947.3" | "MN908947" | "NC_045512.2" | "NC_045512" | "Wuhan-Hu-1") {
        for k in known_contigs.keys() {
            if k.starts_with("NC_045512") || k.starts_with("MN908947") {
                return k.clone();
            }
        }
    }
    trimmed.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_frameshift_and_spliced_codons() {
        // Check SC2 RdRp -1 frameshift at 13468: codon 9 ends at 13468, codon 10 starts at 13468
        let rdrp = exons_to_codons(&[(13442, 13468), (13468, 16236)]);
        assert_eq!(rdrp.len(), 932);
        assert_eq!(rdrp[8], [13466, 13467, 13468]);
        assert_eq!(rdrp[9], [13468, 13469, 13470]);

        // Check H5N1 spliced M2 split codon 9 at [25, 26, 715]
        let m2 = exons_to_codons(&[(1, 26), (715, 982)]);
        assert_eq!(m2.len(), 98); // 97 aa + stop
        assert_eq!(m2[8], [25, 26, 715]);
        assert_eq!(m2[9], [716, 717, 718]);
    }
}
