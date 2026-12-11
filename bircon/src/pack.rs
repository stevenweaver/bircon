//! EGGMAN pack reader, BarcodeSidecar schema, genetic code translation (referencing `cawlign`),
//! and declarative / spliced / ribosomal-frameshift exon-to-codon coordinate mapping:
//!   - Declarative `manifest.json` `coding_products` (checked first for custom / UTR-inclusive frames)
//!   - SARS-CoV-2 `NC_045512.2`: 28 products including the `nt 13,468` `-1` ribosomal frameshift
//!     on `RdRp` (`13442..=13468` + `13468..=16236`) and `ORF1b` (`13468..=21555`)
//!   - Influenza A `PP755589-PP755596`: 12 products across 8 segments including overlapping `PB1-F2`
//!     (`PB1 95..=367`), `+1` frameshifted `PA-X` (`PA 1..=573` + `575..=760`), spliced `M2`
//!     (`MP 1..=26` + `715..=982`, split codon 9 at `[25, 26, 715]`), and spliced `NS2`
//!     (`NS 1..=30` + `503..=838`).

use anyhow::{ bail, Context, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, HashMap };
use std::fs;
use std::path::Path;

fn default_true() -> bool {
    true
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EggmanLandmark {
    pub short_name: String,
    pub start: u32,
    pub end: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ManifestCodingProduct {
    pub name: String,
    pub contig: String,
    #[serde(default = "default_true")]
    pub is_primary_orf: bool,
    pub exons: Vec<(u32, u32)>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EggmanManifest {
    pub pathogen_name: String,
    #[serde(default)]
    pub reference_name: Option<String>,
    pub pack_version: String,
    pub snapshot_date: String,
    pub ref_full_len: u32,
    pub coding_start: u32,
    pub coding_end: u32,
    pub is_segmented: bool,
    pub forbid_intra_segment_recomb: bool,
    pub landmarks: Vec<EggmanLandmark>,
    #[serde(default)]
    pub coding_products: Vec<ManifestCodingProduct>,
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
    /// (may include terminal stop codon if present). Handles ribosomal frameshifts (shared base `13468`
    /// or `+1` skipped base `574`) and spliced junction split codons (e.g. `M2` codon 9 `(25, 26, 715)`).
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

/// Parse a FASTA string preserving original record order and rejecting empty records/inputs.
pub fn parse_fasta_ordered(content: &str) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    for raw in content.lines() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                if cur_seq.is_empty() {
                    bail!("Empty FASTA sequence for record '{}'", name);
                }
                out.push((name, std::mem::take(&mut cur_seq)));
            }
            let id = rest
                .split('|')
                .next()
                .unwrap_or(rest)
                .split_whitespace()
                .next()
                .unwrap_or(rest)
                .trim()
                .to_string();
            if id.is_empty() {
                bail!("Empty FASTA record header");
            }
            cur_name = Some(id);
        } else if cur_name.is_some() {
            for b in line.bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(name) = cur_name {
        if cur_seq.is_empty() {
            bail!("Empty FASTA sequence for record '{}'", name);
        }
        out.push((name, cur_seq));
    }
    if out.is_empty() {
        bail!("Empty FASTA input");
    }
    Ok(out)
}

pub fn parse_fasta_map(text: &str) -> Result<BTreeMap<String, Vec<u8>>> {
    let ordered = parse_fasta_ordered(text)?;
    let mut out = BTreeMap::new();
    for (name, seq) in ordered {
        out.insert(name, seq);
    }
    Ok(out)
}

#[inline]
fn is_wuhan_alias(tok: &str) -> bool {
    matches!(
        tok,
        "Wuhan-Hu-1" | "NC_045512.2" | "NC_045512" | "MN908947.3" | "MN908947"
    ) || tok.starts_with("NC_045512.")
        || tok.starts_with("MN908947.")
}

/// Bidirectional H5N1 segment <-> GenBank `PP755589[.1]..PP755596[.1]` lookup table.
const FLU_H5N1_SEGMENT_ALIASES: &[(&str, &str, &str)] = &[
    ("HA", "PP755589", "PP755589.1"),
    ("MP", "PP755590", "PP755590.1"),
    ("NA", "PP755591", "PP755591.1"),
    ("NP", "PP755592", "PP755592.1"),
    ("NS", "PP755593", "PP755593.1"),
    ("PA", "PP755594", "PP755594.1"),
    ("PB1", "PP755595", "PP755595.1"),
    ("PB2", "PP755596", "PP755596.1"),
];

fn exons_to_codons(exons: &[(u32, u32)]) -> Vec<[u32; 3]> {
    let mut coords = Vec::new();
    for &(s, e) in exons {
        for p in s..=e {
            coords.push(p);
        }
    }
    coords.as_chunks::<3>().0.to_vec()
}

fn validate_and_build_codons(
    product_name: &str,
    contig_name: &str,
    contig_len: u32,
    exons: &[(u32, u32)],
    require_multiple_of_3: bool,
) -> Result<Vec<[u32; 3]>> {
    if exons.is_empty() {
        bail!(
            "Coding product '{}' on contig '{}' has empty exons list",
            product_name,
            contig_name
        );
    }
    let mut total_exon_nt = 0u64;
    for &(s, e) in exons {
        if s == 0 || s > e || e > contig_len {
            bail!(
                "Coding product '{}' exon {}..={} out of bounds for contig '{}' (length {} nt)",
                product_name,
                s,
                e,
                contig_name,
                contig_len
            );
        }
        total_exon_nt += (e - s + 1) as u64;
    }
    if require_multiple_of_3 && (total_exon_nt == 0 || !total_exon_nt.is_multiple_of(3)) {
        bail!(
            "Coding product '{}' on contig '{}' has total exon length {} nt, which is not divisible by 3",
            product_name,
            contig_name,
            total_exon_nt
        );
    }
    Ok(exons_to_codons(exons))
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
        let prof_ordered = parse_fasta_ordered(&prof_text)?;
        let raw_ref_name = manifest
            .reference_name
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty());
        let selected_seq = raw_ref_name
            .and_then(|rn| {
                prof_ordered
                    .iter()
                    .find(|(name, _)| name == rn)
                    .map(|(_, seq)| seq)
            })
            .unwrap_or(&prof_ordered[0].1);

        if !manifest.is_segmented {
            let contig_key = match raw_ref_name {
                Some(rn) if is_wuhan_alias(rn) => "NC_045512.2".to_string(),
                Some(rn) => rn.to_string(),
                None if manifest.ref_full_len == 29903 || is_wuhan_alias(&prof_ordered[0].0) => {
                    "NC_045512.2".to_string()
                }
                None => prof_ordered[0].0.clone(),
            };
            BTreeMap::from([(contig_key, selected_seq.clone())])
        } else {
            if manifest.landmarks.is_empty() {
                bail!("Segmented pack '{}' has no landmarks in manifest.json", pack_name);
            }
            let mut m = BTreeMap::new();
            for lm in &manifest.landmarks {
                if lm.start == 0 || lm.start > lm.end || (lm.end as usize) > selected_seq.len() {
                    bail!(
                        "Landmark '{}' coordinates {}..={} out of bounds for profile length {} in pack '{}'",
                        lm.short_name,
                        lm.start,
                        lm.end,
                        selected_seq.len(),
                        pack_name
                    );
                }
                let s0 = (lm.start - 1) as usize;
                let e0 = lm.end as usize;
                m.insert(lm.short_name.clone(), selected_seq[s0..e0].to_vec());
            }
            m
        }
    };

    let mut products = Vec::new();
    if !manifest.coding_products.is_empty() {
        // Declarative `coding_products` checked BEFORE built-in 29903 / 13136 CDS tables!
        for cp in &manifest.coding_products {
            let contig = canonical_contig_alias(&cp.contig, &ref_seqs);
            let Some(cseq) = ref_seqs.get(&contig) else {
                bail!(
                    "Declarative coding product '{}' references unknown contig '{}' (resolved '{}')",
                    cp.name,
                    cp.contig,
                    contig
                );
            };
            let codons = validate_and_build_codons(
                &cp.name,
                &contig,
                cseq.len() as u32,
                &cp.exons,
                true,
            )?;
            products.push(CodingProduct {
                name: cp.name.clone(),
                contig,
                is_primary_orf: cp.is_primary_orf,
                codons,
            });
        }
    } else if !manifest.is_segmented && manifest.ref_full_len == 29903 {
        // SARS-CoV-2 NC_045512.2 exact coding products including the nt 13,468 -1 ribosomal frameshift!
        let cand_contig = canonical_contig_alias("NC_045512.2", &ref_seqs);
        let contig = if ref_seqs.contains_key(&cand_contig) {
            cand_contig
        } else if ref_seqs.len() == 1 {
            ref_seqs.keys().next().unwrap().clone()
        } else {
            bail!(
                "Could not resolve SARS-CoV-2 reference contig in pack '{}' (contigs: {:?})",
                pack_name,
                ref_seqs.keys().collect::<Vec<_>>()
            );
        };
        let clen = ref_seqs[&contig].len() as u32;
        if clen != 29903 {
            bail!(
                "Reference contig '{}' has length {} nt, expected 29903-nt Wuhan-Hu-1 CDS frame (UTR/length mismatch; define `coding_products` in manifest.json for custom coordinates)",
                contig,
                clen
            );
        }
        type Sc2ProductDef<'a> = (&'a str, bool, &'a [(u32, u32)]);
        let sc2_defs: &[Sc2ProductDef<'_>] = &[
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
            let codons = validate_and_build_codons(pname, &contig, clen, exons, true)?;
            products.push(CodingProduct {
                name: pname.to_string(),
                contig: contig.clone(),
                is_primary_orf: primary,
                codons,
            });
        }
    } else if manifest.is_segmented && manifest.ref_full_len == 13136 {
        // Verify segment reference lengths match CDS-trimmed lengths (`lm.end - lm.start + 1`)!
        let expected_flu_cds: &[(&str, u32)] = &[
            ("PB2", 2280),
            ("PB1", 2274),
            ("PA", 2151),
            ("HA", 1704),
            ("NP", 1497),
            ("NA", 1410),
            ("MP", 982),
            ("NS", 838),
        ];
        for lm in &manifest.landmarks {
            if lm.start == 0 || lm.start > lm.end {
                bail!(
                    "Invalid landmark '{}' coordinates {}..={}",
                    lm.short_name,
                    lm.start,
                    lm.end
                );
            }
            let expected_len = lm.end - lm.start + 1;
            let resolved = canonical_contig_alias(&lm.short_name, &ref_seqs);
            let Some(cseq) = ref_seqs.get(&resolved) else {
                bail!(
                    "Reference FASTA missing Influenza segment '{}' for pack '{}'",
                    lm.short_name,
                    pack_name
                );
            };
            if (cseq.len() as u32) != expected_len {
                bail!(
                    "Reference segment '{}' (contig '{}') has length {} nt, expected CDS length {} nt (UTR mismatch; provide `coding_products` in manifest.json for UTR-inclusive references)",
                    lm.short_name,
                    resolved,
                    cseq.len(),
                    expected_len
                );
            }
        }
        for &(seg_name, expected_len) in expected_flu_cds {
            let resolved = canonical_contig_alias(seg_name, &ref_seqs);
            let Some(cseq) = ref_seqs.get(&resolved) else {
                bail!(
                    "Reference FASTA missing Influenza segment '{}' for 13136-nt CDS pack '{}'",
                    seg_name,
                    pack_name
                );
            };
            if (cseq.len() as u32) != expected_len {
                bail!(
                    "Reference segment '{}' (contig '{}') has length {} nt, expected CDS length {} nt (UTR mismatch; provide `coding_products` in manifest.json for UTR-inclusive references)",
                    seg_name,
                    resolved,
                    cseq.len(),
                    expected_len
                );
            }
        }

        // Influenza A 8-segment coding pack (12 products including PB1-F2, +1 frameshifted PA-X, spliced M2, and spliced NS2)
        type FluProductDef<'a> = (&'a str, &'a str, bool, &'a [(u32, u32)]);
        let flu_defs: &[FluProductDef<'_>] = &[
            ("PB2", "PB2", true, &[(1, 2280)]),
            ("PB1", "PB1", true, &[(1, 2274)]),
            // PB1-F2: overlapping +1 reading frame on PB1 (95..=367 -> 90 aa + stop 365..=367)
            ("PB1-F2", "PB1", false, &[(95, 367)]),
            ("PA", "PA", true, &[(1, 2151)]),
            // PA-X: +1 programmed ribosomal frameshift skipping C574 on PA (1..=573 + 575..=760 -> 252 aa + stop 758..=760)
            ("PA-X", "PA", false, &[(1, 573), (575, 760)]),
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
            let contig = canonical_contig_alias(seg, &ref_seqs);
            let clen = ref_seqs[&contig].len() as u32;
            let codons = validate_and_build_codons(pname, &contig, clen, exons, true)?;
            products.push(CodingProduct {
                name: pname.to_string(),
                contig,
                is_primary_orf: primary,
                codons,
            });
        }
    } else {
        // Generic pack landmarks
        for lm in &manifest.landmarks {
            if lm.start == 0 || lm.start > lm.end {
                bail!(
                    "Invalid landmark '{}' coordinates {}..={} in pack '{}'",
                    lm.short_name,
                    lm.start,
                    lm.end,
                    pack_name
                );
            }
            let cname = if manifest.is_segmented {
                canonical_contig_alias(&lm.short_name, &ref_seqs)
            } else {
                ref_seqs
                    .keys()
                    .next()
                    .cloned()
                    .unwrap_or_else(|| lm.short_name.clone())
            };
            let Some(cseq) = ref_seqs.get(&cname) else {
                bail!(
                    "Reference FASTA missing contig '{}' for landmark '{}' in pack '{}'",
                    cname,
                    lm.short_name,
                    pack_name
                );
            };
            let clen = cseq.len() as u32;
            let (s, e) = if manifest.is_segmented {
                let expected_len = lm.end - lm.start + 1;
                if clen != expected_len {
                    bail!(
                        "Reference contig '{}' for landmark '{}' has length {} nt, expected {} nt (UTR/length mismatch; define `coding_products` in manifest.json)",
                        cname,
                        lm.short_name,
                        clen,
                        expected_len
                    );
                }
                (1, expected_len)
            } else {
                (lm.start, lm.end)
            };
            let codons = validate_and_build_codons(&lm.short_name, &cname, clen, &[(s, e)], false)?;
            products.push(CodingProduct {
                name: lm.short_name.clone(),
                contig: cname,
                is_primary_orf: true,
                codons,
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
    match &[
        c[0].to_ascii_uppercase(),
        c[1].to_ascii_uppercase(),
        c[2].to_ascii_uppercase(),
    ] {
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

/// Canonicalize contig aliases across `|`-delimited tokens against an iterator of known contig names:
/// - Wuhan-Hu-1 SARS-CoV-2 (`Wuhan-Hu-1`, `NC_045512[.2]`, `MN908947[.3]`)
/// - Bidirectional Influenza A H5N1 (`PP755589[.1]..PP755596[.1]` <-> `HA..PB2`)
pub fn canonical_contig_alias_names<'a, I>(raw: &str, known_names: I) -> String
where
    I: IntoIterator<Item = &'a str>,
{
    let known: Vec<&'a str> = known_names.into_iter().collect();
    let raw_trimmed = raw.trim();
    if known.contains(&raw_trimmed) {
        return raw_trimmed.to_string();
    }

    let tokens: Vec<&str> = raw_trimmed
        .split('|')
        .map(|t| t.split_whitespace().next().unwrap_or(t).trim())
        .filter(|t| !t.is_empty())
        .collect();

    for &tok in &tokens {
        if known.contains(&tok) {
            return tok.to_string();
        }
    }

    for &tok in &tokens {
        if is_wuhan_alias(tok) {
            for &k in &known {
                if is_wuhan_alias(k) {
                    return k.to_string();
                }
            }
        }
        for &(seg, acc, acc_v1) in FLU_H5N1_SEGMENT_ALIASES {
            if tok == seg || tok == acc || tok == acc_v1 {
                for &k in &known {
                    if k == seg || k == acc || k == acc_v1 {
                        return k.to_string();
                    }
                }
            }
        }
    }

    tokens.first().copied().unwrap_or(raw_trimmed).to_string()
}

/// Canonicalize contig aliases against a `BTreeMap` of known reference sequences.
pub fn canonical_contig_alias(raw: &str, known_contigs: &BTreeMap<String, Vec<u8>>) -> String {
    canonical_contig_alias_names(raw, known_contigs.keys().map(String::as_str))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{ AtomicUsize, Ordering };

    static PACK_TMP_COUNTER: AtomicUsize = AtomicUsize::new(0);

    fn make_temp_pack_dir() -> std::path::PathBuf {
        let id = PACK_TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "bircon_pack_unit_{}_{}",
            std::process::id(),
            id
        ));
        fs::create_dir_all(&dir).expect("create temp pack dir");
        dir
    }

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

    #[test]
    fn test_declarative_coding_products_utr_flu() {
        let dir = make_temp_pack_dir();
        let flu_segs: &[(&str, u32)] = &[
            ("PB2", 2280),
            ("PB1", 2274),
            ("PA", 2151),
            ("HA", 1704),
            ("NP", 1497),
            ("NA", 1410),
            ("MP", 982),
            ("NS", 838),
        ];
        let mut landmarks = Vec::new();
        let mut cur = 1u32;
        for &(s, len) in flu_segs {
            landmarks.push(serde_json::json!({
                "short_name": s,
                "start": cur,
                "end": cur + len - 1,
            }));
            cur += len;
        }
        assert_eq!(cur - 1, 13136);

        // Write 13,136-nt concatenated profile without coding_products first:
        let prof_fa = format!(">EA1\n{}\n", "A".repeat(13136));
        fs::write(dir.join("profiles.fasta"), &prof_fa).unwrap();

        // Build UTR-inclusive --ref-fasta (+20 nt 5' UTR and +25 nt 3' UTR on every segment):
        let mut utr_fa = String::new();
        for &(s, len) in flu_segs {
            utr_fa.push_str(&format!(">{}\n{}\n", s, "A".repeat((len + 45) as usize)));
        }
        let utr_ref_path = dir.join("utr_ref.fasta");
        fs::write(&utr_ref_path, &utr_fa).unwrap();

        let manifest_no_cp = serde_json::json!({
            "pathogen_name": "Influenza A",
            "reference_name": "FluA-2.3.4.4b-8seg",
            "pack_version": "test",
            "snapshot_date": "2026-11-16",
            "ref_full_len": 13136,
            "coding_start": 1,
            "coding_end": 13136,
            "is_segmented": true,
            "forbid_intra_segment_recomb": true,
            "landmarks": landmarks,
        });
        fs::write(
            dir.join("manifest.json"),
            serde_json::to_vec(&manifest_no_cp).unwrap(),
        )
        .unwrap();

        // Passing UTR-inclusive --ref-fasta without declarative `coding_products` MUST bail on length mismatch!
        assert!(
            load_pack_and_ref(&dir, Some(&utr_ref_path)).is_err(),
            "UTR-inclusive --ref-fasta without coding_products must fail closed"
        );

        // Now add declarative `coding_products` shifted by +20 nt 5' UTR (and referencing PP755589.1 / PP755590.1 aliases):
        let manifest_with_cp = serde_json::json!({
            "pathogen_name": "Influenza A",
            "reference_name": "FluA-2.3.4.4b-8seg",
            "pack_version": "test",
            "snapshot_date": "2026-11-16",
            "ref_full_len": 13136,
            "coding_start": 1,
            "coding_end": 13136,
            "is_segmented": true,
            "forbid_intra_segment_recomb": true,
            "landmarks": landmarks,
            "coding_products": [
                {
                    "name": "HA",
                    "contig": "PP755589.1",
                    "is_primary_orf": true,
                    "exons": [[21, 1724]]
                },
                {
                    "name": "M2",
                    "contig": "PP755590.1",
                    "is_primary_orf": true,
                    "exons": [[21, 46], [735, 1002]]
                }
            ]
        });
        fs::write(
            dir.join("manifest.json"),
            serde_json::to_vec(&manifest_with_cp).unwrap(),
        )
        .unwrap();

        let loaded = load_pack_and_ref(&dir, Some(&utr_ref_path)).expect("declarative UTR pack");
        let _ = fs::remove_dir_all(&dir);

        assert_eq!(loaded.products.len(), 2);
        assert_eq!(loaded.products[0].name, "HA");
        assert_eq!(loaded.products[0].contig, "HA");
        assert_eq!(loaded.products[0].codons[0], [21, 22, 23]);
        assert_eq!(loaded.products[1].name, "M2");
        assert_eq!(loaded.products[1].contig, "MP");
        assert_eq!(loaded.products[1].codons[8], [45, 46, 735]);
    }

    #[test]
    fn test_exon_out_of_bounds_returns_err() {
        // 1. Empty FASTA sequence rejected:
        assert!(parse_fasta_ordered(">empty\n").is_err());
        assert!(parse_fasta_ordered(">empty1\n>ok\nACGT\n").is_err());
        assert!(parse_fasta_ordered("").is_err());

        // 2. Exon bounds & % 3 == 0 checks:
        assert!(validate_and_build_codons("P", "C", 100, &[], true).is_err());
        assert!(validate_and_build_codons("P", "C", 100, &[(0, 3)], true).is_err());
        assert!(validate_and_build_codons("P", "C", 100, &[(10, 8)], true).is_err());
        assert!(validate_and_build_codons("P", "C", 100, &[(1, 102)], true).is_err());
        assert!(validate_and_build_codons("P", "C", 100, &[(1, 10)], true).is_err()); // 10 % 3 != 0

        // 3. Out-of-bounds landmark in manifest returns Err instead of panicking:
        let dir = make_temp_pack_dir();
        fs::write(dir.join("profiles.fasta"), ">EA1\nACGTACGTACGT\n").unwrap();
        let bad_lm_manifest = serde_json::json!({
            "pathogen_name": "TestSeg",
            "pack_version": "0.2.0",
            "snapshot_date": "2026-11-16",
            "ref_full_len": 12,
            "coding_start": 1,
            "coding_end": 12,
            "is_segmented": true,
            "forbid_intra_segment_recomb": true,
            "landmarks": [{ "short_name": "SEG1", "start": 1, "end": 50 }]
        });
        fs::write(
            dir.join("manifest.json"),
            serde_json::to_vec(&bad_lm_manifest).unwrap(),
        )
        .unwrap();
        assert!(load_pack_and_ref(&dir, None).is_err());

        // 4. Out-of-bounds declarative `coding_products` exon returns Err:
        let bad_cp_manifest = serde_json::json!({
            "pathogen_name": "TestMono",
            "reference_name": "Wuhan-Hu-1",
            "pack_version": "0.2.0",
            "snapshot_date": "2026-11-16",
            "ref_full_len": 12,
            "coding_start": 1,
            "coding_end": 12,
            "is_segmented": false,
            "forbid_intra_segment_recomb": false,
            "landmarks": [],
            "coding_products": [{ "name": "ORF", "contig": "NC_045512.2", "exons": [[1, 15]] }]
        });
        fs::write(
            dir.join("manifest.json"),
            serde_json::to_vec(&bad_cp_manifest).unwrap(),
        )
        .unwrap();
        assert!(load_pack_and_ref(&dir, None).is_err());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_pb1_f2_and_pa_x_translations() {
        let dir = make_temp_pack_dir();
        let flu_segs: &[(&str, usize)] = &[
            ("PB2", 2280),
            ("PB1", 2274),
            ("PA", 2151),
            ("HA", 1704),
            ("NP", 1497),
            ("NA", 1410),
            ("MP", 982),
            ("NS", 838),
        ];

        let mut pb1_seq = vec![b'G'; 2274];
        // PB1-F2 spans 1-based 95..=367 (91 codons: ATG, GAA, ..., TGA at 365..=367)
        pb1_seq[94..97].copy_from_slice(b"ATG");
        pb1_seq[97..100].copy_from_slice(b"GAA");
        pb1_seq[364..367].copy_from_slice(b"TGA");

        let mut pa_seq = vec![b'G'; 2151];
        // PA-X spans 1-based 1..=573 (191 codons) + 575..=760 (62 codons) = 253 codons (252 aa + stop)
        pa_seq[0..3].copy_from_slice(b"ATG");
        pa_seq[570..573].copy_from_slice(b"TTT"); // codon 191 -> 'F'
        pa_seq[573] = b'C'; // slippery C574 skipped by +1 frameshift!
        pa_seq[574..577].copy_from_slice(b"GTC"); // codon 192 -> 'V'
        pa_seq[757..760].copy_from_slice(b"TGA"); // codon 253 -> '*'

        let mut concat = Vec::with_capacity(13136);
        let mut landmarks = Vec::new();
        let mut cur = 1u32;
        for &(name, len) in flu_segs {
            landmarks.push(serde_json::json!({
                "short_name": name,
                "start": cur,
                "end": cur + (len as u32) - 1,
            }));
            cur += len as u32;
            match name {
                "PB1" => concat.extend_from_slice(&pb1_seq),
                "PA" => concat.extend_from_slice(&pa_seq),
                _ => concat.extend(std::iter::repeat_n(b'A', len)),
            }
        }
        fs::write(
            dir.join("profiles.fasta"),
            format!(">EA1\n{}\n", std::str::from_utf8(&concat).unwrap()),
        )
        .unwrap();
        let manifest = serde_json::json!({
            "pathogen_name": "Influenza A",
            "reference_name": "FluA-2.3.4.4b-8seg",
            "pack_version": "0.2.0",
            "snapshot_date": "2026-11-16",
            "ref_full_len": 13136,
            "coding_start": 1,
            "coding_end": 13136,
            "is_segmented": true,
            "forbid_intra_segment_recomb": true,
            "landmarks": landmarks,
        });
        fs::write(dir.join("manifest.json"), serde_json::to_vec(&manifest).unwrap()).unwrap();

        let pack = load_pack_and_ref(&dir, None).expect("load 12-product H5N1 pack");
        let _ = fs::remove_dir_all(&dir);

        assert_eq!(pack.products.len(), 12);

        let pb1_f2 = pack
            .products
            .iter()
            .find(|p| p.name == "PB1-F2")
            .expect("PB1-F2 product");
        assert_eq!(pb1_f2.contig, "PB1");
        assert!(!pb1_f2.is_primary_orf);
        assert_eq!(pb1_f2.codons.len(), 91); // 90 aa + stop
        let pb1_ref = &pack.ref_seqs["PB1"];
        let aa_f2: Vec<char> = pb1_f2
            .codons
            .iter()
            .map(|t| {
                translate_codon([
                    pb1_ref[(t[0] - 1) as usize],
                    pb1_ref[(t[1] - 1) as usize],
                    pb1_ref[(t[2] - 1) as usize],
                ])
            })
            .collect();
        assert_eq!(aa_f2[0], 'M');
        assert_eq!(aa_f2[1], 'E');
        assert_eq!(aa_f2[90], '*');

        let pa_x = pack
            .products
            .iter()
            .find(|p| p.name == "PA-X")
            .expect("PA-X product");
        assert_eq!(pa_x.contig, "PA");
        assert!(!pa_x.is_primary_orf);
        assert_eq!(pa_x.codons.len(), 253); // 252 aa + stop
        assert_eq!(pa_x.codons[190], [571, 572, 573]);
        assert_eq!(pa_x.codons[191], [575, 576, 577]);
        let pa_ref = &pack.ref_seqs["PA"];
        let aa_pax: Vec<char> = pa_x
            .codons
            .iter()
            .map(|t| {
                translate_codon([
                    pa_ref[(t[0] - 1) as usize],
                    pa_ref[(t[1] - 1) as usize],
                    pa_ref[(t[2] - 1) as usize],
                ])
            })
            .collect();
        assert_eq!(aa_pax[0], 'M');
        assert_eq!(aa_pax[190], 'F');
        assert_eq!(aa_pax[191], 'V');
        assert_eq!(aa_pax[252], '*');
    }

    #[test]
    fn test_ordered_reference_selection_and_wuhan_contig_key() {
        let dir = make_temp_pack_dir();
        // `SARS2_Wuhan` is first in file order, while `Bat_BM48` would sort first alphabetically in a BTreeMap!
        let first_seq = "ATG".repeat(100);
        let second_seq = "TTT".repeat(100);
        let fasta = format!(">SARS2_Wuhan\n{}\n>Bat_BM48\n{}\n", first_seq, second_seq);
        fs::write(dir.join("profiles.fasta"), &fasta).unwrap();

        let manifest = serde_json::json!({
            "pathogen_name": "Sarbecovirus",
            "reference_name": "Wuhan-Hu-1",
            "pack_version": "0.2.0",
            "snapshot_date": "2026-11-16",
            "ref_full_len": 300,
            "coding_start": 1,
            "coding_end": 300,
            "is_segmented": false,
            "forbid_intra_segment_recomb": false,
            "landmarks": [{ "short_name": "ORF1", "start": 1, "end": 300 }]
        });
        fs::write(dir.join("manifest.json"), serde_json::to_vec(&manifest).unwrap()).unwrap();

        let pack = load_pack_and_ref(&dir, None).expect("ordered profile load");
        let _ = fs::remove_dir_all(&dir);

        assert!(
            pack.ref_seqs.contains_key("NC_045512.2"),
            "Wuhan-Hu-1 reference_name must normalize to NC_045512.2"
        );
        assert_eq!(
            pack.ref_seqs["NC_045512.2"],
            first_seq.as_bytes(),
            "first FASTA record in file order must be selected over lexicographically earlier profile"
        );

        // Bidirectional multi-token contig aliasing checks:
        let flu_names = ["HA", "MP", "NA", "NP", "NS", "PA", "PB1", "PB2"];
        assert_eq!(
            canonical_contig_alias_names("gb|PP755589.1|H5N1", flu_names),
            "HA"
        );
        assert_eq!(canonical_contig_alias_names("PP755595", flu_names), "PB1");
        assert_eq!(canonical_contig_alias_names("PP755596.1", flu_names), "PB2");

        let acc_names = ["PP755589.1", "PP755594.1", "PP755595.1"];
        assert_eq!(canonical_contig_alias_names("HA", acc_names), "PP755589.1");
        assert_eq!(
            canonical_contig_alias_names("seg|PA|flu", acc_names),
            "PP755594.1"
        );
        assert_eq!(
            canonical_contig_alias_names("gi|123|ref|MN908947.3|", ["NC_045512.2"]),
            "NC_045512.2"
        );
    }
}
