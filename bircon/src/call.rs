//! Phase 2 — `call`: Paired-molecule deduplicated, soft-mask-respecting, MNM & codon-aware
//! sub-consensus and fixed variant caller (`replaces ivar_variants`).
//!
//! Key guarantees:
//! - Overlapping mate bases from the same DNA molecule (`QNAME`) are merged once per fragment
//!   using full paired-fragment `[frag_left, frag_right]` span for `CompiledSoftMask` evaluation.
//! - Multi-nucleotide substitutions co-occurring in `cis` on the same fragments — whether inside
//!   the same codon (`[p0, p1, p2]`, including `1st+3rd` base pairs and spliced split codons) or
//!   contiguous across adjacent codon boundaries (e.g. `N` `28881..28883 GGG->AAC`) — are emitted
//!   as unified `MNM` haplotype variants rather than split into independent single-nt pileup rows.
//! - Co-infections carrying `trans` mutations in the same codon on *different* fragments remain
//!   separate per-molecule haplotype calls instead of being fused into a chimeric amino acid.
//! - Translates all overlapping coding products in `LoadedPack`, handling the SARS-CoV-2 `nt 13,468`
//!   `-1` ribosomal frameshift (`RdRp` codons 9 & 10 + `ORF1a` + `ORF1b`) and spliced Influenza A
//!   `M2` (split codon 9 `[25, 26, 715]`) and `NS2`.

use anyhow::Result;
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, BTreeSet, HashMap };
use std::path::Path;

use crate::bam::{ stream_bam_primary_reads, AlignedBaseObs, BamRead, IndelKind, IndelObs };
use crate::pack::{ translate_codon, LoadedPack };
use crate::primers::{ CompiledSoftMask, PrimerReport };
use crate::stats::estimate_overdispersion_from_invariant;

#[derive(Debug, Clone)]
pub struct CallParams {
    pub min_qual: u8,         // default 20
    pub min_freq: f64,        // default 0.03
    pub min_depth: u32,       // default 10
    pub mnm_cis_frac: f64,    // default 0.80 co-occurrence on co-spanning fragments
}

impl Default for CallParams {
    fn default() -> Self {
        Self {
            min_qual: 20,
            min_freq: 0.03,
            min_depth: 10,
            mnm_cis_frac: 0.80,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CodonConsequence {
    pub product: String,
    pub is_primary_orf: bool,
    pub codon_1based: u32,
    pub codon_coords: [u32; 3],
    pub ref_codon: String,
    pub alt_codon: String,
    pub ref_aa: char,
    pub alt_aa: char,
    pub hgvs_p: String,
    pub is_synonymous: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CalledVariant {
    pub contig: String,
    pub pos: u32,           // 1-based start (or anchor for indels)
    pub end_pos: u32,       // 1-based inclusive end
    pub positions: Vec<u32>, // Exact 1-based reference positions in this event (supports split codons)
    pub variant_type: String, // "SNV", "MNM", "SPLIT_CODON_MNM", "INS", "DEL"
    pub ref_allele: String,
    pub alt_allele: String,
    pub alt_depth: u32,
    pub depth: u32,
    pub raw_alt_depth: u32,
    pub raw_depth: u32,
    pub alt_freq: f64,
    pub raw_alt_freq: f64,
    pub mean_qual: f64,
    pub primer_masked_reads_excluded: u32,
    pub primary_consequence: String,
    pub consequences: Vec<CodonConsequence>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CallReport {
    pub schema_version: String,
    pub profile_pack: String,
    pub pack_version: String,
    pub snapshot_date: String,
    pub primer_scheme_inferred: String,
    pub mask_policy: String,
    pub min_qual: u8,
    pub min_freq: f64,
    pub min_depth: u32,
    pub contig_median_depths: BTreeMap<String, u32>,
    pub invariant_rho_estimate: f64,
    pub variants: Vec<CalledVariant>,
}

/// Merged single-molecule observation from one read or paired-end read pair.
#[derive(Debug, Clone)]
pub(crate) struct MergedFragment {
    pub contig_idx: usize,
    pub unmasked_q_bases: Vec<AlignedBaseObs>, // Sorted by r_pos, qual >= min_qual, unmasked
    pub raw_q_bases: Vec<AlignedBaseObs>,      // Sorted by r_pos, qual >= min_qual, before soft-mask
    pub unmasked_indels: Vec<IndelObs>,
    pub raw_indels: Vec<IndelObs>,
}

pub(crate) fn merge_read_pair_observations(
    m1: &BamRead,
    m2: Option<&BamRead>,
    mask: &CompiledSoftMask,
    min_qual: u8,
) -> MergedFragment {
    let cidx = m1.contig_idx;
    let (frag_left, frag_right, valid_pair_span) = if let Some(r2) = m2 {
        let fl = m1.left_pos.min(r2.left_pos);
        let fr = m1.right_pos.max(r2.right_pos);
        if fr.saturating_sub(fl) <= 2500 {
            (fl, fr, true)
        } else {
            (m1.left_pos, m1.right_pos, false)
        }
    } else {
        (m1.left_pos, m1.right_pos, false)
    };

    let mut raw_q_bases = Vec::new();
    let mut unmasked_q_bases = Vec::new();

    if let Some(r2) = m2 {
        let mut i1 = 0usize;
        let mut i2 = 0usize;
        while i1 < m1.bases.len() || i2 < r2.bases.len() {
            let take = match (m1.bases.get(i1), r2.bases.get(i2)) {
                (Some(&b1), Some(&b2)) => {
                    if b1.r_pos < b2.r_pos {
                        i1 += 1;
                        let (l, r) = if valid_pair_span {
                            (frag_left, frag_right)
                        } else {
                            (m1.left_pos, m1.right_pos)
                        };
                        Some((b1, mask.is_masked(cidx, b1.r_pos, l, r)))
                    } else if b2.r_pos < b1.r_pos {
                        i2 += 1;
                        let (l, r) = if valid_pair_span {
                            (frag_left, frag_right)
                        } else {
                            (r2.left_pos, r2.right_pos)
                        };
                        Some((b2, mask.is_masked(cidx, b2.r_pos, l, r)))
                    } else {
                        i1 += 1;
                        i2 += 1;
                        let (l1, r1) = if valid_pair_span {
                            (frag_left, frag_right)
                        } else {
                            (m1.left_pos, m1.right_pos)
                        };
                        let (l2, r2p) = if valid_pair_span {
                            (frag_left, frag_right)
                        } else {
                            (r2.left_pos, r2.right_pos)
                        };
                        let msk1 = mask.is_masked(cidx, b1.r_pos, l1, r1);
                        let msk2 = mask.is_masked(cidx, b2.r_pos, l2, r2p);
                        // Prefer unmasked mate when one mate is primer-masked (e.g. non-valid span edge)
                        if msk1 && !msk2 {
                            Some((b2, false))
                        } else if msk2 && !msk1 {
                            Some((b1, false))
                        } else if b1.base == b2.base {
                            Some((
                                AlignedBaseObs {
                                    r_pos: b1.r_pos,
                                    base: b1.base,
                                    qual: b1.qual.max(b2.qual),
                                },
                                msk1 && msk2,
                            ))
                        } else if b1.qual >= b2.qual + 10 {
                            Some((
                                AlignedBaseObs {
                                    r_pos: b1.r_pos,
                                    base: b1.base,
                                    qual: b1.qual - b2.qual,
                                },
                                msk1,
                            ))
                        } else if b2.qual >= b1.qual + 10 {
                            Some((
                                AlignedBaseObs {
                                    r_pos: b2.r_pos,
                                    base: b2.base,
                                    qual: b2.qual - b1.qual,
                                },
                                msk2,
                            ))
                        } else {
                            None // Discordant overlapping sequencing error; drop
                        }
                    }
                }
                (Some(&b1), None) => {
                    i1 += 1;
                    let (l, r) = if valid_pair_span {
                        (frag_left, frag_right)
                    } else {
                        (m1.left_pos, m1.right_pos)
                    };
                    Some((b1, mask.is_masked(cidx, b1.r_pos, l, r)))
                }
                (None, Some(&b2)) => {
                    i2 += 1;
                    let (l, r) = if valid_pair_span {
                        (frag_left, frag_right)
                    } else {
                        (r2.left_pos, r2.right_pos)
                    };
                    Some((b2, mask.is_masked(cidx, b2.r_pos, l, r)))
                }
                (None, None) => break,
            };
            if let Some((obs, is_msk)) = take {
                if obs.qual >= min_qual {
                    raw_q_bases.push(obs);
                    if !is_msk {
                        unmasked_q_bases.push(obs);
                    }
                }
            }
        }
    } else {
        for &b in &m1.bases {
            if b.qual >= min_qual {
                raw_q_bases.push(b);
                if !mask.is_masked(cidx, b.r_pos, m1.left_pos, m1.right_pos) {
                    unmasked_q_bases.push(b);
                }
            }
        }
    }

    // Deduplicate indels across overlapping mates on the same fragment
    let mut raw_indel_map: BTreeMap<(u32, IndelKind), (u8, bool)> = BTreeMap::new();
    for rd in std::iter::once(m1).chain(m2.into_iter()) {
        let (l, r) = if valid_pair_span {
            (frag_left, frag_right)
        } else {
            (rd.left_pos, rd.right_pos)
        };
        for ind in &rd.indels {
            if ind.mean_qual < min_qual {
                continue;
            }
            let msk = mask.is_masked(cidx, ind.anchor_pos, l, r);
            let ent = raw_indel_map
                .entry((ind.anchor_pos, ind.kind.clone()))
                .or_insert((ind.mean_qual, msk));
            ent.0 = ent.0.max(ind.mean_qual);
            ent.1 = ent.1 && msk;
        }
    }

    let mut raw_indels = Vec::new();
    let mut unmasked_indels = Vec::new();
    for ((anchor_pos, kind), (mean_qual, is_msk)) in raw_indel_map {
        let obs = IndelObs {
            anchor_pos,
            kind,
            mean_qual,
        };
        if !is_msk {
            unmasked_indels.push(obs.clone());
        }
        raw_indels.push(obs);
    }

    MergedFragment {
        contig_idx: cidx,
        unmasked_q_bases,
        raw_q_bases,
        unmasked_indels,
        raw_indels,
    }
}

fn annotate_substitution_consequences(
    pack: &LoadedPack,
    contig_name: &str,
    ref_seq: &[u8],
    pos_to_alt_base: &BTreeMap<u32, u8>,
    major_consensus_override: &HashMap<u32, u8>,
) -> (String, Vec<CodonConsequence>) {
    // Collect all unique (product_idx, codon_1based) touched by any position in this variant event
    let mut touched: BTreeSet<(usize, u32)> = BTreeSet::new();
    for &p in pos_to_alt_base.keys() {
        if let Some(hits) = pack.pos_to_codons.get(&(contig_name.to_string(), p)) {
            for h in hits {
                touched.insert((h.product_idx, h.codon_1based));
            }
        }
    }

    let mut consequences = Vec::new();
    for (p_idx, c_1b) in touched {
        let prod = &pack.products[p_idx];
        let trip = prod.codons[(c_1b - 1) as usize];
        let ref_trip = [
            ref_seq[(trip[0] - 1) as usize],
            ref_seq[(trip[1] - 1) as usize],
            ref_seq[(trip[2] - 1) as usize],
        ];
        // Build mutant codon using this fragment haplotype's mutated positions;
        // for split spliced codons (like M2 [25, 26, 715]) where an unspanned partner base
        // is fixed in the sample, apply major_consensus_override so split codons translate accurately.
        let mut alt_trip = ref_trip;
        for (k, &gp) in trip.iter().enumerate() {
            if let Some(&ab) = pos_to_alt_base.get(&gp) {
                alt_trip[k] = ab;
            } else if let Some(&ov) = major_consensus_override.get(&gp) {
                alt_trip[k] = ov;
            }
        }
        let ref_aa = translate_codon(ref_trip);
        let alt_aa = translate_codon(alt_trip);
        let is_syn = ref_aa == alt_aa;
        let hgvs_p = if is_syn {
            format!("{}:{}{}=", prod.name, ref_aa, c_1b)
        } else {
            format!("{}:{}{}{}", prod.name, ref_aa, c_1b, alt_aa)
        };
        consequences.push(CodonConsequence {
            product: prod.name.clone(),
            is_primary_orf: prod.is_primary_orf,
            codon_1based: c_1b,
            codon_coords: trip,
            ref_codon: String::from_utf8_lossy(&ref_trip).into_owned(),
            alt_codon: String::from_utf8_lossy(&alt_trip).into_owned(),
            ref_aa,
            alt_aa,
            hgvs_p,
            is_synonymous: is_syn,
        });
    }

    // Pick primary consequence: prefer primary ORF non-synonymous (prioritizing RdRp over ORF1a/ORF1b at 13468, M2/NS2 over M1/NS1 when non-synonymous)
    let primary = consequences
        .iter()
        .find(|c| c.is_primary_orf && !c.is_synonymous)
        .or_else(|| consequences.iter().find(|c| !c.is_synonymous))
        .or_else(|| consequences.iter().find(|c| c.is_primary_orf))
        .or_else(|| consequences.first())
        .map(|c| c.hgvs_p.clone())
        .unwrap_or_else(|| "noncoding".to_string());

    (primary, consequences)
}

pub fn call_variants_from_bam(
    bam_path: &Path,
    pack: &LoadedPack,
    primer_report: Option<&PrimerReport>,
    params: &CallParams,
) -> Result<CallReport> {
    let contig_names: Vec<String> = pack.ref_seqs.keys().cloned().collect();
    let n_c = contig_names.len();
    let mask = CompiledSoftMask::from_report(primer_report, &contig_names, &pack.ref_seqs);

    // Pass 1: Paired-molecule unmasked + raw base counts and indel counts.
    // Canonical Depth Invariant (`DP(p)`): everywhere in `bircon`, `DP(p)` is ONE single quantity:
    // the count of paired-molecule deduplicated, primer-soft-masked DNA fragments contributing either
    // a quality-passing (`qual >= min_qual`) aligned base `[A,C,G,T]` at `p` OR a quality-passing
    // (`mean_qual >= min_qual`) CIGAR deletion spanning `p`!
    let mut counts_unmasked: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut qsum_unmasked: Vec<Vec<[u64; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u64; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut counts_raw: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_unmasked: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_raw: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();

    let mut indels_unmasked: HashMap<(usize, u32, IndelKind), (u32, u64)> = HashMap::new();
    let mut indels_raw: HashMap<(usize, u32, IndelKind), u32> = HashMap::new();

    let mut mate_cache: HashMap<(usize, String), BamRead> = HashMap::new();
    let mut n_mapped_reads = 0u64;

    let mut process_frag = |frag: MergedFragment| {
        let cidx = frag.contig_idx;
        let clen = counts_unmasked[cidx].len() as u32;
        for b in &frag.raw_q_bases {
            counts_raw[cidx][(b.r_pos - 1) as usize][b.base as usize] += 1;
        }
        for b in &frag.unmasked_q_bases {
            let idx = (b.r_pos - 1) as usize;
            counts_unmasked[cidx][idx][b.base as usize] += 1;
            qsum_unmasked[cidx][idx][b.base as usize] += b.qual as u64;
        }
        for ind in frag.raw_indels {
            if let IndelKind::Deletion(dlen) = ind.kind {
                let s1 = ind.anchor_pos + 1;
                let e1 = (ind.anchor_pos + dlen).min(clen);
                for p in s1..=e1 {
                    del_cov_raw[cidx][(p - 1) as usize] += 1;
                }
            }
            *indels_raw
                .entry((cidx, ind.anchor_pos, ind.kind))
                .or_insert(0) += 1;
        }
        for ind in frag.unmasked_indels {
            if let IndelKind::Deletion(dlen) = ind.kind {
                let s1 = ind.anchor_pos + 1;
                let e1 = (ind.anchor_pos + dlen).min(clen);
                for p in s1..=e1 {
                    del_cov_unmasked[cidx][(p - 1) as usize] += 1;
                }
            }
            let ent = indels_unmasked
                .entry((cidx, ind.anchor_pos, ind.kind))
                .or_insert((0, 0));
            ent.0 += 1;
            ent.1 += ind.mean_qual as u64;
        }
    };

    stream_bam_primary_reads(bam_path, &contig_names, &pack.ref_seqs, |r: BamRead| {
        n_mapped_reads += 1;
        if r.can_pair_same_contig {
            let key = (r.contig_idx, r.qname.clone());
            if let Some(m1) = mate_cache.remove(&key) {
                process_frag(merge_read_pair_observations(
                    &m1,
                    Some(&r),
                    &mask,
                    params.min_qual,
                ));
            } else {
                mate_cache.insert(key, r);
            }
        } else {
            process_frag(merge_read_pair_observations(&r, None, &mask, params.min_qual));
        }
        Ok(())
    })?;
    for (_k, orphan) in mate_cache {
        process_frag(merge_read_pair_observations(
            &orphan,
            None,
            &mask,
            params.min_qual,
        ));
    }
    if n_mapped_reads == 0 {
        anyhow::bail!(
            "Zero primary mapped reads in BAM {}; refusing to exit 0 on empty input",
            bam_path.display()
        );
    }

    // Identify candidate substitution sites per contig (`DP >= min_depth` & `alt_freq >= min_freq`)
    let mut cand_sites_per_contig: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); n_c];
    let mut major_consensus_per_contig: Vec<HashMap<u32, u8>> = vec![HashMap::new(); n_c];
    let mut contig_median_depths = BTreeMap::new();
    let mut invariant_counts: Vec<(u32, u32)> = Vec::new();

    for cidx in 0..n_c {
        let cname = &contig_names[cidx];
        let rseq = &pack.ref_seqs[cname];
        let mut depths_for_med = Vec::with_capacity(rseq.len());

        for i in 0..rseq.len() {
            let pos1 = (i + 1) as u32;
            let c = counts_unmasked[cidx][i];
            let dp: u32 = c.iter().sum::<u32>() + del_cov_unmasked[cidx][i];
            depths_for_med.push(dp);
            let rb = rseq[i];
            let ref_idx = match rb {
                b'A' => 0usize,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            };
            if dp >= params.min_depth && ref_idx < 4 {
                let mut has_cand = false;
                for b_idx in 0..4 {
                    if b_idx == ref_idx {
                        continue;
                    }
                    let af = (c[b_idx] as f64) / (dp as f64);
                    if af >= params.min_freq && c[b_idx] >= 2 {
                        cand_sites_per_contig[cidx].insert(pos1);
                        has_cand = true;
                    }
                    if af >= 0.50 {
                        major_consensus_per_contig[cidx].insert(pos1, b"ACGT"[b_idx]);
                    }
                }
                if !has_cand && dp >= 20 {
                    let non_ref = dp.saturating_sub(c[ref_idx]);
                    invariant_counts.push((non_ref, dp));
                }
            }
        }
        depths_for_med.sort_unstable();
        let med = if depths_for_med.is_empty() {
            0
        } else {
            depths_for_med[depths_for_med.len() / 2]
        };
        contig_median_depths.insert(cname.clone(), med);
    }

    let invariant_rho_estimate = estimate_overdispersion_from_invariant(&invariant_counts);

    // Build candidate MNM / intra-codon pair edges to test on physical fragments in Pass 2:
    // Two candidate variant positions `p1 < p2` on contig `cidx` are tested for cis MNM linkage iff:
    //   (a) `p2 == p1 + 1` (immediately adjacent nucleotide positions, e.g. 28881..28883), OR
    //   (b) `p1` and `p2` share at least one `(product_idx, codon_1based)` in `pack.pos_to_codons`
    //       (covering [p0, p2] 1st+3rd codon base changes, frameshift codons at 13468, and spliced M2/NS2 split codons!).
    let mut pair_edges: Vec<BTreeMap<(u32, u32), [u32; 4]>> = vec![BTreeMap::new(); n_c];
    // [n_ref_ref, n_alt1_only, n_alt2_only, n_both_alt]
    for cidx in 0..n_c {
        let cname = &contig_names[cidx];
        let cands: Vec<u32> = cand_sites_per_contig[cidx].iter().copied().collect();
        for a in 0..cands.len() {
            for b in (a + 1)..cands.len() {
                let p1 = cands[a];
                let p2 = cands[b];
                let adjacent = p2 == p1 + 1;
                let same_codon = if let (Some(h1), Some(h2)) = (
                    pack.pos_to_codons.get(&(cname.clone(), p1)),
                    pack.pos_to_codons.get(&(cname.clone(), p2)),
                ) {
                    h1.iter()
                        .any(|x| h2.iter().any(|y| x.product_idx == y.product_idx && x.codon_1based == y.codon_1based))
                } else {
                    false
                };
                if adjacent || same_codon {
                    pair_edges[cidx].insert((p1, p2), [0u32; 4]);
                }
            }
        }
    }

    let any_mnm_edges = pair_edges.iter().any(|m| !m.is_empty());

    // Pass 2 (only if multi-site/codon candidates exist): measure cis co-occurrence & extract multi-site haplotypes!
    let mut cluster_haplotypes: Vec<Vec<(Vec<u32>, BTreeMap<Vec<u8>, (u32, u64)>, u32, BTreeMap<Vec<u8>, u32>, u32)>> =
        vec![Vec::new(); n_c];

    if any_mnm_edges {
        let mut mate_cache2: HashMap<(usize, String), BamRead> = HashMap::new();
        // Store compact candidate-site observations per fragment (`(cidx, unmasked_vec, raw_vec)`)
        let mut frag_cand_obs: Vec<(usize, Vec<(u32, u8, u8)>, Vec<(u32, u8)>)> = Vec::new();

        let mut collect_cand = |frag: MergedFragment| {
            let cidx = frag.contig_idx;
            if cand_sites_per_contig[cidx].is_empty() {
                return;
            }
            let cset = &cand_sites_per_contig[cidx];
            let u_obs: Vec<(u32, u8, u8)> = frag
                .unmasked_q_bases
                .iter()
                .filter(|b| cset.contains(&b.r_pos))
                .map(|b| (b.r_pos, b"ACGT"[b.base as usize], b.qual))
                .collect();
            let r_obs: Vec<(u32, u8)> = frag
                .raw_q_bases
                .iter()
                .filter(|b| cset.contains(&b.r_pos))
                .map(|b| (b.r_pos, b"ACGT"[b.base as usize]))
                .collect();

            if u_obs.len() >= 2 && !pair_edges[cidx].is_empty() {
                let rseq = &pack.ref_seqs[&contig_names[cidx]];
                for i in 0..u_obs.len() {
                    for j in (i + 1)..u_obs.len() {
                        let (p1, b1, _) = u_obs[i];
                        let (p2, b2, _) = u_obs[j];
                        if let Some(tab) = pair_edges[cidx].get_mut(&(p1, p2)) {
                            let a1 = b1 != rseq[(p1 - 1) as usize];
                            let a2 = b2 != rseq[(p2 - 1) as usize];
                            let slot = match (a1, a2) {
                                (false, false) => 0,
                                (true, false) => 1,
                                (false, true) => 2,
                                (true, true) => 3,
                            };
                            tab[slot] += 1;
                        }
                    }
                }
            }
            if !u_obs.is_empty() || !r_obs.is_empty() {
                frag_cand_obs.push((cidx, u_obs, r_obs));
            }
        };

        stream_bam_primary_reads(bam_path, &contig_names, &pack.ref_seqs, |r: BamRead| {
            if r.can_pair_same_contig {
                let key = (r.contig_idx, r.qname.clone());
                if let Some(m1) = mate_cache2.remove(&key) {
                    collect_cand(merge_read_pair_observations(
                        &m1,
                        Some(&r),
                        &mask,
                        params.min_qual,
                    ));
                } else {
                    mate_cache2.insert(key, r);
                }
            } else {
                collect_cand(merge_read_pair_observations(&r, None, &mask, params.min_qual));
            }
            Ok(())
        })?;
        for (_k, orphan) in mate_cache2 {
            collect_cand(merge_read_pair_observations(
                &orphan,
                None,
                &mask,
                params.min_qual,
            ));
        }

        // Connected components of cis-linked MNM positions (`n_both >= min_depth/2` & `n_both / min(alt1, alt2) >= mnm_cis_frac`)
        for cidx in 0..n_c {
            let mut adj: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            for (&(p1, p2), &tab) in &pair_edges[cidx] {
                let tot = tab[0] + tab[1] + tab[2] + tab[3];
                let alt1 = tab[1] + tab[3];
                let alt2 = tab[2] + tab[3];
                let min_alt = alt1.min(alt2);
                if tot >= params.min_depth
                    && tab[3] >= 2
                    && min_alt > 0
                    && ((tab[3] as f64) / (min_alt as f64)) >= params.mnm_cis_frac
                {
                    adj.entry(p1).or_default().push(p2);
                    adj.entry(p2).or_default().push(p1);
                }
            }
            let mut visited: BTreeSet<u32> = BTreeSet::new();
            let mut clusters: Vec<Vec<u32>> = Vec::new();
            for &start_p in adj.keys() {
                if visited.contains(&start_p) {
                    continue;
                }
                let mut comp = Vec::new();
                let mut stack = vec![start_p];
                visited.insert(start_p);
                while let Some(u) = stack.pop() {
                    comp.push(u);
                    if let Some(neis) = adj.get(&u) {
                        for &v in neis {
                            if visited.insert(v) {
                                stack.push(v);
                            }
                        }
                    }
                }
                comp.sort_unstable();
                if comp.len() >= 2 {
                    // Expand contiguous internal gaps ONLY if same codon (e.g. [p0, p2] -> [p0, p1, p2] when p2 == p0 + 2)
                    if comp.len() == 2 && comp[1] == comp[0] + 2 {
                        comp = vec![comp[0], comp[0] + 1, comp[1]];
                    }
                    clusters.push(comp);
                }
            }

            if !clusters.is_empty() {
                let mut c_states: Vec<(
                    Vec<u32>,
                    BTreeMap<Vec<u8>, (u32, u64)>,
                    u32,
                    BTreeMap<Vec<u8>, u32>,
                    u32,
                )> = clusters
                    .into_iter()
                    .map(|cl| (cl, BTreeMap::new(), 0u32, BTreeMap::new(), 0u32))
                    .collect();

                // Note: for middle base `comp[0]+1` when `[p0, p2]` expanded, middle base wasn't in `cand_sites` so fill from ref if absent in `u_obs`
                let rseq = &pack.ref_seqs[&contig_names[cidx]];

                for (fc, u_obs, r_obs) in &frag_cand_obs {
                    if *fc != cidx {
                        continue;
                    }
                    for (cl_pos, u_haps, u_dp, r_haps, r_dp) in &mut c_states {
                        // Check if fragment spans `[cl_pos[0], cl_pos.last()]` and observed all candidate positions in `cl_pos`
                        let p_first = cl_pos[0];
                        let p_last = *cl_pos.last().unwrap();
                        let u_covers_ends = u_obs.iter().any(|x| x.0 == p_first)
                            && u_obs.iter().any(|x| x.0 == p_last);
                        if u_covers_ends {
                            let mut hap = Vec::with_capacity(cl_pos.len());
                            let mut q_acc = 0u64;
                            let mut q_n = 0u64;
                            let mut ok = true;
                            for &cp in cl_pos.iter() {
                                if let Some(&(_, bch, qv)) = u_obs.iter().find(|x| x.0 == cp) {
                                    hap.push(bch);
                                    q_acc += qv as u64;
                                    q_n += 1;
                                } else if !cand_sites_per_contig[cidx].contains(&cp) {
                                    hap.push(rseq[(cp - 1) as usize]);
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok {
                                *u_dp += 1;
                                let ent = u_haps.entry(hap).or_insert((0, 0));
                                ent.0 += 1;
                                ent.1 += if q_n > 0 { q_acc / q_n } else { 30 };
                            }
                        }

                        let r_covers_ends = r_obs.iter().any(|x| x.0 == p_first)
                            && r_obs.iter().any(|x| x.0 == p_last);
                        if r_covers_ends {
                            let mut rhap = Vec::with_capacity(cl_pos.len());
                            let mut ok = true;
                            for &cp in cl_pos.iter() {
                                if let Some(&(_, bch)) = r_obs.iter().find(|x| x.0 == cp) {
                                    rhap.push(bch);
                                } else if !cand_sites_per_contig[cidx].contains(&cp) {
                                    rhap.push(rseq[(cp - 1) as usize]);
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok {
                                *r_dp += 1;
                                *r_haps.entry(rhap).or_insert(0) += 1;
                            }
                        }
                    }
                }
                cluster_haplotypes[cidx] = c_states;
            }
        }
    }

    // Assemble final sorted list of CalledVariant records
    let mut variants = Vec::new();

    for cidx in 0..n_c {
        let cname = &contig_names[cidx];
        let rseq = &pack.ref_seqs[cname];
        let maj_ov = &major_consensus_per_contig[cidx];

        let mut grouped_positions: BTreeSet<u32> = BTreeSet::new();

        // 1. Emit multi-nucleotide / codon-grouped MNMs
        for (cl_pos, u_haps, u_dp, r_haps, r_dp) in &cluster_haplotypes[cidx] {
            if *u_dp < params.min_depth {
                continue;
            }
            for &p in cl_pos {
                grouped_positions.insert(p);
            }
            let ref_hap: Vec<u8> = cl_pos.iter().map(|&p| rseq[(p - 1) as usize]).collect();
            let is_contiguous = cl_pos.windows(2).all(|w| w[1] == w[0] + 1);
            let vtype = if is_contiguous {
                "MNM"
            } else {
                "SPLIT_CODON_MNM"
            };

            for (hap, &(cnt, qsum)) in u_haps {
                if hap == &ref_hap {
                    continue;
                }
                let af = (cnt as f64) / (*u_dp as f64);
                if af < params.min_freq || cnt < 2 {
                    continue;
                }
                let raw_cnt = r_haps.get(hap).copied().unwrap_or(cnt);
                let raw_d = (*r_dp).max(*u_dp);
                let raw_af = (raw_cnt as f64) / (raw_d.max(1) as f64);
                let mut pos_to_alt = BTreeMap::new();
                for (&p, &ab) in cl_pos.iter().zip(hap.iter()) {
                    if ab != rseq[(p - 1) as usize] {
                        pos_to_alt.insert(p, ab);
                    }
                }
                let (prim, cons) =
                    annotate_substitution_consequences(pack, cname, rseq, &pos_to_alt, maj_ov);
                variants.push(CalledVariant {
                    contig: cname.clone(),
                    pos: cl_pos[0],
                    end_pos: *cl_pos.last().unwrap(),
                    positions: cl_pos.clone(),
                    variant_type: vtype.to_string(),
                    ref_allele: String::from_utf8_lossy(&ref_hap).into_owned(),
                    alt_allele: String::from_utf8_lossy(hap).into_owned(),
                    alt_depth: cnt,
                    depth: *u_dp,
                    raw_alt_depth: raw_cnt,
                    raw_depth: raw_d,
                    alt_freq: (af * 1e6).round() / 1e6,
                    raw_alt_freq: (raw_af * 1e6).round() / 1e6,
                    mean_qual: (((qsum as f64) / (cnt as f64)) * 10.0).round() / 10.0,
                    primer_masked_reads_excluded: raw_d.saturating_sub(*u_dp),
                    primary_consequence: prim,
                    consequences: cons,
                });
            }
        }

        // 2. Emit remaining single-nucleotide substitutions using canonical `DP = ACGT + DEL`!
        for &pos1 in &cand_sites_per_contig[cidx] {
            if grouped_positions.contains(&pos1) {
                continue;
            }
            let i = (pos1 - 1) as usize;
            let c_u = counts_unmasked[cidx][i];
            let c_r = counts_raw[cidx][i];
            let dp_u: u32 = c_u.iter().sum::<u32>() + del_cov_unmasked[cidx][i];
            let dp_r: u32 = c_r.iter().sum::<u32>() + del_cov_raw[cidx][i];
            if dp_u < params.min_depth {
                continue;
            }
            let rb = rseq[i];
            for b_idx in 0..4 {
                let ab = b"ACGT"[b_idx];
                if ab == rb {
                    continue;
                }
                let cnt_u = c_u[b_idx];
                let af_u = (cnt_u as f64) / (dp_u as f64);
                if af_u < params.min_freq || cnt_u < 2 {
                    continue;
                }
                let cnt_r = c_r[b_idx];
                let af_r = (cnt_r as f64) / (dp_r.max(1) as f64);
                let mq = (qsum_unmasked[cidx][i][b_idx] as f64) / (cnt_u as f64);
                let mut pos_to_alt = BTreeMap::new();
                pos_to_alt.insert(pos1, ab);
                let (prim, cons) =
                    annotate_substitution_consequences(pack, cname, rseq, &pos_to_alt, maj_ov);
                variants.push(CalledVariant {
                    contig: cname.clone(),
                    pos: pos1,
                    end_pos: pos1,
                    positions: vec![pos1],
                    variant_type: "SNV".to_string(),
                    ref_allele: (rb as char).to_string(),
                    alt_allele: (ab as char).to_string(),
                    alt_depth: cnt_u,
                    depth: dp_u,
                    raw_alt_depth: cnt_r,
                    raw_depth: dp_r,
                    alt_freq: (af_u * 1e6).round() / 1e6,
                    raw_alt_freq: (af_r * 1e6).round() / 1e6,
                    mean_qual: (mq * 10.0).round() / 10.0,
                    primer_masked_reads_excluded: dp_r.saturating_sub(dp_u),
                    primary_consequence: prim,
                    consequences: cons,
                });
            }
        }

        // 3. Emit Indels (`INS` and `DEL`) using the EXACT same canonical `DP = ACGT + DEL`!
        for (&(ic, anchor, ref kind), &(cnt_u, qsum_u)) in &indels_unmasked {
            if ic != cidx || anchor == 0 || (anchor as usize) > rseq.len() {
                continue;
            }
            // For DEL starting at `anchor + 1`, canonical site depth is `DP(anchor + 1)`; for INS after `anchor`, `DP(anchor)`!
            let dp_idx = match kind {
                IndelKind::Deletion(_) => (anchor as usize).min(rseq.len() - 1),
                IndelKind::Insertion(_) => (anchor - 1) as usize,
            };
            let dp_u = counts_unmasked[cidx][dp_idx].iter().sum::<u32>() + del_cov_unmasked[cidx][dp_idx];
            if dp_u < params.min_depth || cnt_u < 2 {
                continue;
            }
            let af_u = (cnt_u as f64) / (dp_u as f64);
            if af_u < params.min_freq {
                continue;
            }
            let cnt_r = indels_raw
                .get(&(ic, anchor, kind.clone()))
                .copied()
                .unwrap_or(cnt_u);
            let dp_r = (counts_raw[cidx][dp_idx].iter().sum::<u32>() + del_cov_raw[cidx][dp_idx]).max(dp_u);
            let af_r = (cnt_r as f64) / (dp_r.max(1) as f64);
            let mq = (qsum_u as f64) / (cnt_u as f64);

            let (vtype, end_pos, ref_str, alt_str, prim) = match kind {
                IndelKind::Insertion(seq) => {
                    let s = String::from_utf8_lossy(seq).into_owned();
                    let anchor_b = rseq[(anchor - 1) as usize] as char;
                    let in_frame = seq.len() % 3 == 0;
                    let note = if let Some(hits) = pack
                        .pos_to_codons
                        .get(&(cname.clone(), anchor))
                    {
                        let h = hits.iter().find(|h| pack.products[h.product_idx].is_primary_orf).unwrap_or(&hits[0]);
                        let pname = &pack.products[h.product_idx].name;
                        if in_frame {
                            format!("{}:ins_codon{}_{}nt", pname, h.codon_1based, seq.len())
                        } else {
                            format!("{}:fs_ins_codon{}_{}nt", pname, h.codon_1based, seq.len())
                        }
                    } else {
                        "noncoding_ins".to_string()
                    };
                    (
                        "INS".to_string(),
                        anchor,
                        anchor_b.to_string(),
                        format!("{}+{}", anchor_b, s),
                        note,
                    )
                }
                IndelKind::Deletion(del_len) => {
                    let del_start = anchor + 1;
                    let del_end = (anchor + *del_len).min(rseq.len() as u32);
                    let deleted = String::from_utf8_lossy(
                        &rseq[(del_start - 1) as usize..del_end as usize],
                    )
                    .into_owned();
                    let anchor_b = rseq[(anchor - 1) as usize] as char;
                    let in_frame = (*del_len) % 3 == 0;
                    let note = if let Some(hits) = pack
                        .pos_to_codons
                        .get(&(cname.clone(), del_start))
                    {
                        let h = hits.iter().find(|h| pack.products[h.product_idx].is_primary_orf).unwrap_or(&hits[0]);
                        let pname = &pack.products[h.product_idx].name;
                        if in_frame {
                            format!("{}:del_codon{}_{}aa", pname, h.codon_1based, del_len / 3)
                        } else {
                            format!("{}:fs_del_codon{}_{}nt", pname, h.codon_1based, del_len)
                        }
                    } else {
                        "noncoding_del".to_string()
                    };
                    (
                        "DEL".to_string(),
                        del_end,
                        format!("{}{}", anchor_b, deleted),
                        format!("{}-{}", anchor_b, deleted),
                        note,
                    )
                }
            };

            variants.push(CalledVariant {
                contig: cname.clone(),
                pos: anchor,
                end_pos,
                positions: vec![anchor],
                variant_type: vtype,
                ref_allele: ref_str,
                alt_allele: alt_str,
                alt_depth: cnt_u,
                depth: dp_u,
                raw_alt_depth: cnt_r,
                raw_depth: dp_r,
                alt_freq: (af_u * 1e6).round() / 1e6,
                raw_alt_freq: (af_r * 1e6).round() / 1e6,
                mean_qual: (mq * 10.0).round() / 10.0,
                primer_masked_reads_excluded: dp_r.saturating_sub(dp_u),
                primary_consequence: prim,
                consequences: Vec::new(),
            });
        }
    }

    variants.sort_by(|a, b| {
        a.contig
            .cmp(&b.contig)
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.variant_type.cmp(&b.variant_type))
            .then_with(|| a.alt_allele.cmp(&b.alt_allele))
    });

    Ok(CallReport {
        schema_version: "bircon-call/1".to_string(),
        profile_pack: pack.pack_name.clone(),
        pack_version: pack.manifest.pack_version.clone(),
        snapshot_date: pack.manifest.snapshot_date.clone(),
        primer_scheme_inferred: primer_report
            .map(|r| r.primer_scheme_inferred.clone())
            .unwrap_or_else(|| "none".to_string()),
        mask_policy: primer_report
            .map(|r| r.mask_policy.clone())
            .unwrap_or_else(|| "none".to_string()),
        min_qual: params.min_qual,
        min_freq: params.min_freq,
        min_depth: params.min_depth,
        contig_median_depths,
        invariant_rho_estimate,
        variants,
    })
}

/// Render tabular TSV compatible with per-segment/per-sample Galaxy collection collapsing (`REGION` first col).
pub fn format_call_tsv(report: &CallReport) -> String {
    let mut out = String::from(
        "REGION\tPOS\tEND_POS\tVARIANT_TYPE\tREF\tALT\tALT_DP\tDP\tRAW_DP\tALT_FREQ\tRAW_ALT_FREQ\tMEAN_QUAL\tMASKED_EXCLUDED\tPRIMARY_AA\tALL_CONSEQUENCES\n",
    );
    for v in &report.variants {
        let all_cons = if v.consequences.is_empty() {
            v.primary_consequence.clone()
        } else {
            v.consequences
                .iter()
                .map(|c| format!("{}({}>{})", c.hgvs_p, c.ref_codon, c.alt_codon))
                .collect::<Vec<_>>()
                .join(";")
        };
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.1}\t{}\t{}\t{}\n",
            v.contig,
            v.pos,
            v.end_pos,
            v.variant_type,
            v.ref_allele,
            v.alt_allele,
            v.alt_depth,
            v.depth,
            v.raw_depth,
            v.alt_freq,
            v.raw_alt_freq,
            v.mean_qual,
            v.primer_masked_reads_excluded,
            v.primary_consequence,
            all_cons
        ));
    }
    out
}
