//! Phase 2 — `call`: Paired-molecule deduplicated, soft-mask-respecting, MNM & codon-aware
//! sub-consensus and fixed variant caller (`replaces ivar_variants`).
//!
//! Key guarantees:
//! - Overlapping mate observations from the same DNA molecule (`QNAME`) are quality-filtered first
//!   and reconciled independently on `raw` and `unmasked` streams across base-vs-base,
//!   base-vs-deletion, and deletion-vs-deletion overlaps so one molecule never contributes `> 1`
//!   count to canonical `DP(p) = ACGT(p) + DEL(p)`.
//! - Overlapping multi-candidate non-split codons (`trip[2] - trip[0] <= 2`) and cis-adjacent sites
//!   are unified into disjoint candidate windows `C`, partitioning each spanning fragment's mutated
//!   subset `M(H)` into connected components `K` (`|K| == 1 -> "SNV"`, `|K| >= 2 -> "MNM"`).
//! - Co-infections carrying `trans` mutations in the same codon on *different* fragments remain
//!   separate per-molecule haplotype calls instead of being fused into a chimeric amino acid.
//! - Translates all overlapping coding products in `LoadedPack`, handling the SARS-CoV-2 `nt 13,468`
//!   `-1` ribosomal frameshift (`RdRp` codons 9 & 10 + `ORF1a` + `ORF1b`) and spliced Influenza A
//!   `M2` (split codon 9 `[25, 26, 715]`), `NS2`, `PB1-F2`, and `PA-X`.

use anyhow::{ bail, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, BTreeSet, HashMap };
use std::path::Path;
use std::sync::OnceLock;

use crate::bam::{ stream_bam_primary_reads, AlignedBaseObs, BamRead, IndelKind, IndelObs };
use crate::pack::{ translate_codon, LoadedPack };
use crate::primers::{ CompiledSoftMask, PrimerReport };
use crate::stats::{
    beta_binomial_tail_pvalue, estimate_error_and_overdispersion_from_invariant, fisher_exact_2x2,
};

fn default_min_mapq() -> u8 {
    20
}

#[derive(Debug, Clone)]
pub struct CallParams {
    pub min_qual: u8,         // default 20
    pub min_mapq: u8,         // default 20
    pub min_freq: f64,        // default 0.03
    pub min_depth: u32,       // default 10
    pub mnm_cis_frac: f64,    // default 0.80 co-occurrence on co-spanning fragments
}

impl Default for CallParams {
    fn default() -> Self {
        Self {
            min_qual: 20,
            min_mapq: 20,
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
    pub pos: u32,            // 1-based start (or anchor for indels)
    pub end_pos: u32,        // 1-based inclusive end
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
    #[serde(default)]
    pub effective_qual: f64,
    pub primer_masked_reads_excluded: u32,
    #[serde(default)]
    pub alt_fwd: u32,
    #[serde(default)]
    pub alt_rev: u32,
    #[serde(default)]
    pub ref_fwd: u32,
    #[serde(default)]
    pub ref_rev: u32,
    #[serde(default)]
    pub strand_bias_p: f64,
    #[serde(default)]
    pub bb_p_value: f64,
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
    #[serde(default)]
    pub library_structure_inferred: String,
    pub mask_policy: String,
    pub min_qual: u8,
    #[serde(default = "default_min_mapq")]
    pub min_mapq: u8,
    pub min_freq: f64,
    pub min_depth: u32,
    pub contig_median_depths: BTreeMap<String, u32>,
    #[serde(default)]
    pub contig_covered_median_depths: BTreeMap<String, u32>,
    #[serde(default)]
    pub covered_intervals: BTreeMap<String, Vec<(u32, u32)>>,
    #[serde(default)]
    pub invariant_error_estimate: f64,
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

fn phred_err_lut() -> &'static [f64; 256] {
    static LUT: OnceLock<[f64; 256]> = OnceLock::new();
    LUT.get_or_init(|| {
        let mut arr = [0.0f64; 256];
        for (q, slot) in arr.iter_mut().enumerate() {
            *slot = 10.0_f64.powf(-(q as f64) / 10.0);
        }
        arr
    })
}

#[inline]
fn phred_err_prob(q: u8) -> f64 {
    phred_err_lut()[q as usize]
}

#[inline]
fn effective_qual_from_err_sum(err_sum: f64, n_obs: u64) -> f64 {
    if n_obs == 0 {
        return 0.0;
    }
    let mean_err = (err_sum / (n_obs as f64)).clamp(1e-30, 1.0);
    let q = (-10.0 * mean_err.log10()).max(0.0);
    (q * 10.0).round() / 10.0
}

#[inline]
fn add_strand_obs(acc: &mut [u32; 3], has_fwd: bool, has_rev: bool) {
    match (has_fwd, has_rev) {
        (true, false) => acc[0] += 1,
        (false, true) => acc[1] += 1,
        _ => acc[2] += 1,
    }
}

/// Split disjoint molecule counts `[n_fwd_only, n_rev_only, n_both]` 50/50 with
/// minority-strand odd rounding so `fwd + rev == n_fwd_only + n_rev_only + n_both`.
#[inline]
fn split_disjoint_strand_counts(counts: [u32; 3]) -> (u32, u32) {
    let n_fwd_only = counts[0];
    let n_rev_only = counts[1];
    let n_both = counts[2];
    let half = n_both / 2;
    if n_both.is_multiple_of(2) {
        (n_fwd_only + half, n_rev_only + half)
    } else if n_rev_only < n_fwd_only {
        (n_fwd_only + half, n_rev_only + half + 1)
    } else {
        (n_fwd_only + half + 1, n_rev_only + half)
    }
}

fn is_indel_masked(
    mask: &CompiledSoftMask,
    cidx: usize,
    clen: u32,
    ind: &IndelObs,
    left_pos: u32,
    right_pos: u32,
) -> bool {
    if clen == 0 {
        return false;
    }
    match ind.kind {
        IndelKind::Deletion(dlen) => {
            let s = ind.anchor_pos + 1;
            let e = (ind.anchor_pos + dlen).min(clen);
            if s <= e {
                (s..=e).any(|p| mask.is_masked(cidx, p, left_pos, right_pos))
            } else {
                mask.is_masked(cidx, ind.anchor_pos.clamp(1, clen), left_pos, right_pos)
            }
        }
        IndelKind::Insertion(_) => {
            let p1 = ind.anchor_pos.clamp(1, clen);
            let p2 = (ind.anchor_pos + 1).clamp(1, clen);
            mask.is_masked(cidx, p1, left_pos, right_pos)
                || mask.is_masked(cidx, p2, left_pos, right_pos)
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum IndelOwner {
    Mate1Only,
    Mate2Only,
    BothMates,
}

fn indels_conflict(a: &IndelObs, b: &IndelObs, clen: u32) -> bool {
    match (&a.kind, &b.kind) {
        (IndelKind::Deletion(d1), IndelKind::Deletion(d2)) => {
            let s1 = a.anchor_pos + 1;
            let e1 = (a.anchor_pos + *d1).min(clen);
            let s2 = b.anchor_pos + 1;
            let e2 = (b.anchor_pos + *d2).min(clen);
            s1 <= e1 && s2 <= e2 && s1 <= e2 && s2 <= e1
        }
        (IndelKind::Insertion(_), IndelKind::Insertion(_)) => a.anchor_pos == b.anchor_pos,
        _ => false,
    }
}

fn reconcile_mate_stream(
    mut b1: Vec<AlignedBaseObs>,
    ind1: Vec<IndelObs>,
    mate2: Option<(Vec<AlignedBaseObs>, Vec<IndelObs>)>,
    clen: u32,
) -> (Vec<AlignedBaseObs>, Vec<IndelObs>) {
    let Some((mut b2, ind2)) = mate2 else {
        return (b1, ind1);
    };

    // 1. Reconcile mate-1 vs mate-2 indels (identical merge + discordant overlap quality resolution)
    let mut used2 = vec![false; ind2.len()];
    let mut reconciled_indels: Vec<(IndelObs, IndelOwner)> = Vec::new();

    for i1 in &ind1 {
        if let Some(eq_idx) = ind2
            .iter()
            .enumerate()
            .position(|(j, i2)| !used2[j] && i2.anchor_pos == i1.anchor_pos && i2.kind == i1.kind)
        {
            used2[eq_idx] = true;
            let i2 = &ind2[eq_idx];
            reconciled_indels.push((
                IndelObs {
                    anchor_pos: i1.anchor_pos,
                    kind: i1.kind.clone(),
                    mean_qual: i1.mean_qual.max(i2.mean_qual),
                    has_fwd: i1.has_fwd || i2.has_fwd,
                    has_rev: i1.has_rev || i2.has_rev,
                },
                IndelOwner::BothMates,
            ));
            continue;
        }

        let conf_js: Vec<usize> = ind2
            .iter()
            .enumerate()
            .filter_map(|(j, i2)| {
                if !used2[j] && indels_conflict(i1, i2, clen) {
                    Some(j)
                } else {
                    None
                }
            })
            .collect();

        if conf_js.is_empty() {
            reconciled_indels.push((i1.clone(), IndelOwner::Mate1Only));
        } else {
            for &j in &conf_js {
                used2[j] = true;
            }
            let max_q2 = conf_js.iter().map(|&j| ind2[j].mean_qual).max().unwrap_or(0);
            if i1.mean_qual >= max_q2.saturating_add(10) {
                reconciled_indels.push((i1.clone(), IndelOwner::Mate1Only));
            } else if conf_js
                .iter()
                .all(|&j| ind2[j].mean_qual >= i1.mean_qual.saturating_add(10))
            {
                for &j in &conf_js {
                    reconciled_indels.push((ind2[j].clone(), IndelOwner::Mate2Only));
                }
            }
        }
    }
    for (j, i2) in ind2.into_iter().enumerate() {
        if !used2[j] {
            reconciled_indels.push((i2, IndelOwner::Mate2Only));
        }
    }

    // 2. Reconcile surviving unilateral deletions against partner mate's aligned bases in `del_span`
    let b1_span = b1.first().zip(b1.last()).map(|(f, l)| (f.r_pos, l.r_pos));
    let b2_span = b2.first().zip(b2.last()).map(|(f, l)| (f.r_pos, l.r_pos));

    let mut final_indels: Vec<IndelObs> = Vec::with_capacity(reconciled_indels.len());
    for (ind, owner) in reconciled_indels {
        if let (IndelKind::Deletion(dlen), IndelOwner::Mate1Only | IndelOwner::Mate2Only) =
            (&ind.kind, owner)
        {
            let dlen = *dlen;
            let s = ind.anchor_pos + 1;
            let e = (ind.anchor_pos + dlen).min(clen);
            if s <= e {
                let (partner_bases, p_span) = match owner {
                    IndelOwner::Mate1Only => (&mut b2, b2_span),
                    IndelOwner::Mate2Only => (&mut b1, b1_span),
                    IndelOwner::BothMates => unreachable!(),
                };
                let (n_ov, q_sum) = partner_bases
                    .iter()
                    .filter(|b| b.r_pos >= s && b.r_pos <= e)
                    .fold((0u32, 0u32), |(n, q), b| (n + 1, q + (b.qual as u32)));

                if n_ov > 0 {
                    let spans_full_junction =
                        p_span.is_some_and(|(pl, pr)| pl <= ind.anchor_pos && (e >= clen || pr > e));
                    if !spans_full_junction {
                        // Partial overhang: keep Deletion and drop only partner's overhang bases inside del_span
                        partner_bases.retain(|b| b.r_pos < s || b.r_pos > e);
                        final_indels.push(ind);
                    } else {
                        let mean_base_q = (q_sum as f64) / (n_ov as f64);
                        let del_q = ind.mean_qual as f64;
                        if del_q >= mean_base_q + 10.0 {
                            partner_bases.retain(|b| b.r_pos < s || b.r_pos > e);
                            final_indels.push(ind);
                        } else if mean_base_q >= del_q + 10.0 {
                            // Partner full-span bases win by >= 10 Phred; drop Deletion
                        } else {
                            // Discordant (< 10 Phred margin): drop both Deletion and partner bases in del_span
                            partner_bases.retain(|b| b.r_pos < s || b.r_pos > e);
                        }
                    }
                    continue;
                }
            }
        }
        final_indels.push(ind);
    }

    final_indels.sort_by(|a, b| {
        a.anchor_pos
            .cmp(&b.anchor_pos)
            .then_with(|| a.kind.cmp(&b.kind))
    });

    // 3. Reconcile remaining overlapping bases by `r_pos`
    let mut merged_bases = Vec::with_capacity(b1.len() + b2.len());
    let mut i1 = 0usize;
    let mut i2 = 0usize;
    while i1 < b1.len() || i2 < b2.len() {
        match (b1.get(i1), b2.get(i2)) {
            (Some(&x1), Some(&x2)) => {
                if x1.r_pos < x2.r_pos {
                    i1 += 1;
                    merged_bases.push(x1);
                } else if x2.r_pos < x1.r_pos {
                    i2 += 1;
                    merged_bases.push(x2);
                } else {
                    i1 += 1;
                    i2 += 1;
                    if x1.base == x2.base {
                        merged_bases.push(AlignedBaseObs {
                            r_pos: x1.r_pos,
                            base: x1.base,
                            qual: x1.qual.max(x2.qual),
                            has_fwd: x1.has_fwd || x2.has_fwd,
                            has_rev: x1.has_rev || x2.has_rev,
                        });
                    } else if x1.qual >= x2.qual.saturating_add(10) {
                        merged_bases.push(AlignedBaseObs {
                            r_pos: x1.r_pos,
                            base: x1.base,
                            qual: x1.qual - x2.qual,
                            has_fwd: x1.has_fwd,
                            has_rev: x1.has_rev,
                        });
                    } else if x2.qual >= x1.qual.saturating_add(10) {
                        merged_bases.push(AlignedBaseObs {
                            r_pos: x2.r_pos,
                            base: x2.base,
                            qual: x2.qual - x1.qual,
                            has_fwd: x2.has_fwd,
                            has_rev: x2.has_rev,
                        });
                    }
                }
            }
            (Some(&x1), None) => {
                i1 += 1;
                merged_bases.push(x1);
            }
            (None, Some(&x2)) => {
                i2 += 1;
                merged_bases.push(x2);
            }
            (None, None) => break,
        }
    }

    (merged_bases, final_indels)
}

pub(crate) fn merge_read_pair_observations(
    m1: &BamRead,
    m2: Option<&BamRead>,
    mask: &CompiledSoftMask,
    min_qual: u8,
) -> MergedFragment {
    let cidx = m1.contig_idx;
    let mask_clen = mask.contig_len(cidx);
    let max_read_pos = m1.right_pos.max(m2.map_or(0, |r| r.right_pos));
    let eff_clen = if mask_clen > 0 { mask_clen } else { max_read_pos };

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

    let (l1, r1) = if valid_pair_span {
        (frag_left, frag_right)
    } else {
        (m1.left_pos, m1.right_pos)
    };

    let m1_raw_b: Vec<AlignedBaseObs> = m1
        .bases
        .iter()
        .copied()
        .filter(|b| b.qual >= min_qual)
        .collect();
    let m1_raw_i: Vec<IndelObs> = m1
        .indels
        .iter()
        .filter(|i| i.mean_qual >= min_qual)
        .cloned()
        .collect();

    let m1_unm_b: Vec<AlignedBaseObs> = m1_raw_b
        .iter()
        .copied()
        .filter(|b| !mask.is_masked(cidx, b.r_pos, l1, r1))
        .collect();
    let m1_unm_i: Vec<IndelObs> = m1_raw_i
        .iter()
        .filter(|i| !is_indel_masked(mask, cidx, mask_clen, i, l1, r1))
        .cloned()
        .collect();

    let (raw_mate2, unm_mate2) = if let Some(r2) = m2 {
        let (l2, r2p) = if valid_pair_span {
            (frag_left, frag_right)
        } else {
            (r2.left_pos, r2.right_pos)
        };
        let m2_raw_b: Vec<AlignedBaseObs> = r2
            .bases
            .iter()
            .copied()
            .filter(|b| b.qual >= min_qual)
            .collect();
        let m2_raw_i: Vec<IndelObs> = r2
            .indels
            .iter()
            .filter(|i| i.mean_qual >= min_qual)
            .cloned()
            .collect();
        let m2_unm_b: Vec<AlignedBaseObs> = m2_raw_b
            .iter()
            .copied()
            .filter(|b| !mask.is_masked(cidx, b.r_pos, l2, r2p))
            .collect();
        let m2_unm_i: Vec<IndelObs> = m2_raw_i
            .iter()
            .filter(|i| !is_indel_masked(mask, cidx, mask_clen, i, l2, r2p))
            .cloned()
            .collect();
        (Some((m2_raw_b, m2_raw_i)), Some((m2_unm_b, m2_unm_i)))
    } else {
        (None, None)
    };

    let (raw_q_bases, raw_indels) =
        reconcile_mate_stream(m1_raw_b, m1_raw_i, raw_mate2, eff_clen);
    let (unmasked_q_bases, unmasked_indels) =
        reconcile_mate_stream(m1_unm_b, m1_unm_i, unm_mate2, eff_clen);

    MergedFragment {
        contig_idx: cidx,
        unmasked_q_bases,
        raw_q_bases,
        unmasked_indels,
        raw_indels,
    }
}

fn shares_any_codon(pack: &LoadedPack, contig_name: &str, p1: u32, p2: u32) -> bool {
    let (Some(h1), Some(h2)) = (
        pack.pos_to_codons.get(&(contig_name.to_string(), p1)),
        pack.pos_to_codons.get(&(contig_name.to_string(), p2)),
    ) else {
        return false;
    };
    h1.iter()
        .any(|x| h2.iter().any(|y| x.product_idx == y.product_idx && x.codon_1based == y.codon_1based))
}

fn shares_non_split_codon(pack: &LoadedPack, contig_name: &str, p1: u32, p2: u32) -> bool {
    let (Some(h1), Some(h2)) = (
        pack.pos_to_codons.get(&(contig_name.to_string(), p1)),
        pack.pos_to_codons.get(&(contig_name.to_string(), p2)),
    ) else {
        return false;
    };
    h1.iter().any(|x| {
        h2.iter().any(|y| {
            if x.product_idx == y.product_idx && x.codon_1based == y.codon_1based {
                let trip = pack.products[x.product_idx].codons[(x.codon_1based - 1) as usize];
                trip[2].saturating_sub(trip[0]) <= 2
            } else {
                false
            }
        })
    })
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
        let is_split_codon = trip[2].saturating_sub(trip[0]) > 2;
        let ref_trip = [
            ref_seq[(trip[0] - 1) as usize],
            ref_seq[(trip[1] - 1) as usize],
            ref_seq[(trip[2] - 1) as usize],
        ];
        // Build mutant codon strictly from this fragment haplotype's mutated positions;
        // restrict `major_consensus_override` (`af >= 0.90`) strictly to partner exons of split codons
        // (e.g. `M2` `[25, 26, 715]`) so non-split `trans` intra-codon mixtures never synthesize chimeras.
        let mut alt_trip = ref_trip;
        for (k, &gp) in trip.iter().enumerate() {
            if let Some(&ab) = pos_to_alt_base.get(&gp) {
                alt_trip[k] = ab;
            } else if is_split_codon && pos_to_alt_base.keys().all(|&p| gp.abs_diff(p) > 2) {
                alt_trip[k] = major_consensus_override
                    .get(&gp)
                    .copied()
                    .unwrap_or(alt_trip[k]);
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

#[derive(Debug, Clone, Default)]
struct IndelUnmaskedAcc {
    count: u32,
    qsum: u64,
    err_sum: f64,
    strand: [u32; 3],
}

type IndelUnmaskedMap = HashMap<(usize, u32, IndelKind), IndelUnmaskedAcc>;
type IndelRawMap = HashMap<(usize, u32, IndelKind), u32>;
type PairEdgeTable = BTreeMap<(u32, u32), [u32; 4]>;

#[derive(Debug, Clone)]
struct Pass2FragObs {
    contig_idx: usize,
    u_obs: Vec<AlignedBaseObs>,
    u_dels: Vec<(u32, u32, bool, bool)>, // (del_start, del_end, has_fwd, has_rev)
    r_obs: Vec<(u32, u8)>,               // (r_pos, base 0..4)
    r_dels: Vec<(u32, u32)>,             // (del_start, del_end)
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct HaplotypeEventKey {
    positions: Vec<u32>,
    alt_bases: Vec<u8>, // ASCII 'A'/'C'/'G'/'T', same length as `positions`
    is_split_codon: bool,
}

#[derive(Debug, Clone, Default)]
struct HaplotypeEventAcc {
    count: u32,
    mut_qsum: u64,
    mut_obs_count: u64,
    mut_err_sum: f64,
    alt_strand: [u32; 3],
}

type BgStrandMap = BTreeMap<HaplotypeEventKey, ([u32; 3], [u32; 3])>;

#[derive(Debug, Clone)]
struct EvaluatedWindow {
    u_dp: u32,
    r_dp: u32,
    is_split_codon: bool,
    window_positions: Vec<u32>,
    u_events: BTreeMap<HaplotypeEventKey, HaplotypeEventAcc>,
    r_events: BTreeMap<HaplotypeEventKey, u32>,
    bg_strands: BgStrandMap,
}

#[inline]
fn find_u_base(u_obs: &[AlignedBaseObs], pos: u32) -> Option<AlignedBaseObs> {
    u_obs.iter().copied().find(|b| b.r_pos == pos)
}

#[inline]
fn find_r_base(r_obs: &[(u32, u8)], pos: u32) -> Option<u8> {
    r_obs.iter().find(|&&(rp, _)| rp == pos).map(|&(_, b)| b)
}

#[inline]
fn u_covers_pos(f: &Pass2FragObs, pos: u32) -> bool {
    find_u_base(&f.u_obs, pos).is_some()
        || f.u_dels.iter().any(|&(ds, de, _, _)| ds <= pos && pos <= de)
}

#[inline]
fn r_covers_pos(f: &Pass2FragObs, pos: u32) -> bool {
    find_r_base(&f.r_obs, pos).is_some()
        || f.r_dels.iter().any(|&(ds, de)| ds <= pos && pos <= de)
}

fn frag_strand_in_span(f: &Pass2FragObs, p_min: u32, p_max: u32) -> (bool, bool) {
    let mut hf = false;
    let mut hr = false;
    for b in &f.u_obs {
        if b.r_pos >= p_min && b.r_pos <= p_max {
            hf |= b.has_fwd;
            hr |= b.has_rev;
        }
    }
    for &(ds, de, df, dr) in &f.u_dels {
        if ds <= p_max && de >= p_min {
            hf |= df;
            hr |= dr;
        }
    }
    (hf, hr)
}

fn partition_mutated_components(
    pack: &LoadedPack,
    contig_name: &str,
    mut_cands: &[u32],
) -> Vec<Vec<u32>> {
    let m = mut_cands.len();
    if m == 0 {
        return Vec::new();
    }
    if m == 1 {
        return vec![vec![mut_cands[0]]];
    }
    let mut visited = vec![false; m];
    let mut comps = Vec::new();
    for start in 0..m {
        if visited[start] {
            continue;
        }
        let mut comp = Vec::new();
        let mut stack = vec![start];
        visited[start] = true;
        while let Some(i) = stack.pop() {
            comp.push(mut_cands[i]);
            for j in 0..m {
                if !visited[j] {
                    let u = mut_cands[i].min(mut_cands[j]);
                    let v = mut_cands[i].max(mut_cands[j]);
                    if v == u + 1 || shares_non_split_codon(pack, contig_name, u, v) {
                        visited[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps.sort_by_key(|c| c[0]);
    comps
}

fn compute_window_bg_strands(
    u_events: &BTreeMap<HaplotypeEventKey, HaplotypeEventAcc>,
    spanning_frags: &[&Pass2FragObs],
    rseq: &[u8],
    u_dp: u32,
    params: &CallParams,
) -> BgStrandMap {
    let mut bg_map: BgStrandMap = BTreeMap::new();
    if u_dp < params.min_depth {
        return bg_map;
    }
    for (key, acc) in u_events {
        let af = (acc.count as f64) / (u_dp as f64);
        if acc.count < 2 || af < params.min_freq {
            continue;
        }
        let p_min = key.positions[0];
        let p_max = *key.positions.last().unwrap();
        let mut ref_strand = [0u32; 3];
        let mut non_alt_strand = [0u32; 3];

        for &f in spanning_frags {
            let mut matches_alt = true;
            let mut matches_ref = true;
            for (&p, &ab) in key.positions.iter().zip(key.alt_bases.iter()) {
                if let Some(obs) = find_u_base(&f.u_obs, p) {
                    let ch = b"ACGT"[obs.base as usize];
                    if ch != ab {
                        matches_alt = false;
                    }
                    if ch != rseq[(p - 1) as usize] {
                        matches_ref = false;
                    }
                } else {
                    matches_alt = false;
                    matches_ref = false;
                }
            }
            let (hf, hr) = frag_strand_in_span(f, p_min, p_max);
            if matches_ref {
                add_strand_obs(&mut ref_strand, hf, hr);
            }
            if !matches_alt {
                add_strand_obs(&mut non_alt_strand, hf, hr);
            }
        }
        bg_map.insert(key.clone(), (ref_strand, non_alt_strand));
    }
    bg_map
}

fn evaluate_split_codon_window(
    cl_pos: Vec<u32>,
    frags: &[Pass2FragObs],
    cidx: usize,
    rseq: &[u8],
    params: &CallParams,
) -> EvaluatedWindow {
    let mut u_dp = 0u32;
    let mut r_dp = 0u32;
    let mut u_events: BTreeMap<HaplotypeEventKey, HaplotypeEventAcc> = BTreeMap::new();
    let mut r_events: BTreeMap<HaplotypeEventKey, u32> = BTreeMap::new();
    let mut spanning_u_frags: Vec<&Pass2FragObs> = Vec::new();

    for f in frags {
        if f.contig_idx != cidx {
            continue;
        }
        if cl_pos.iter().all(|&cp| u_covers_pos(f, cp)) {
            u_dp += 1;
            spanning_u_frags.push(f);
            let mut mut_obs = Vec::new();
            for &cp in &cl_pos {
                if let Some(obs) = find_u_base(&f.u_obs, cp)
                    .filter(|o| b"ACGT"[o.base as usize] != rseq[(cp - 1) as usize])
                {
                    mut_obs.push(obs);
                }
            }
            if !mut_obs.is_empty() {
                let positions: Vec<u32> = mut_obs.iter().map(|o| o.r_pos).collect();
                let alt_bases: Vec<u8> =
                    mut_obs.iter().map(|o| b"ACGT"[o.base as usize]).collect();
                let is_split =
                    positions.len() >= 2 && !positions.windows(2).all(|w| w[1] == w[0] + 1);
                let q_sum: u64 = mut_obs.iter().map(|o| o.qual as u64).sum();
                let err_sum: f64 = mut_obs.iter().map(|o| phred_err_prob(o.qual)).sum();
                let hf = mut_obs.iter().any(|o| o.has_fwd);
                let hr = mut_obs.iter().any(|o| o.has_rev);
                let key = HaplotypeEventKey {
                    positions,
                    alt_bases,
                    is_split_codon: is_split,
                };
                let ent = u_events.entry(key).or_default();
                ent.count += 1;
                ent.mut_qsum += q_sum;
                ent.mut_obs_count += mut_obs.len() as u64;
                ent.mut_err_sum += err_sum;
                add_strand_obs(&mut ent.alt_strand, hf, hr);
            }
        }
        if cl_pos.iter().all(|&cp| r_covers_pos(f, cp)) {
            r_dp += 1;
            let mut mut_r = Vec::new();
            for &cp in &cl_pos {
                if let Some(ch) = find_r_base(&f.r_obs, cp)
                    .map(|b| b"ACGT"[b as usize])
                    .filter(|&ch| ch != rseq[(cp - 1) as usize])
                {
                    mut_r.push((cp, ch));
                }
            }
            if !mut_r.is_empty() {
                let positions: Vec<u32> = mut_r.iter().map(|&(p, _)| p).collect();
                let alt_bases: Vec<u8> = mut_r.iter().map(|&(_, c)| c).collect();
                let is_split =
                    positions.len() >= 2 && !positions.windows(2).all(|w| w[1] == w[0] + 1);
                let key = HaplotypeEventKey {
                    positions,
                    alt_bases,
                    is_split_codon: is_split,
                };
                *r_events.entry(key).or_insert(0) += 1;
            }
        }
    }

    let bg_strands = compute_window_bg_strands(&u_events, &spanning_u_frags, rseq, u_dp, params);
    EvaluatedWindow {
        u_dp,
        r_dp,
        is_split_codon: true,
        window_positions: cl_pos,
        u_events,
        r_events,
        bg_strands,
    }
}

fn evaluate_nonsplit_window(
    pack: &LoadedPack,
    cname: &str,
    cands_in_win: Vec<u32>,
    frags: &[Pass2FragObs],
    cidx: usize,
    rseq: &[u8],
    params: &CallParams,
) -> EvaluatedWindow {
    let p_first = cands_in_win[0];
    let p_last = *cands_in_win.last().unwrap();
    let mut u_dp = 0u32;
    let mut r_dp = 0u32;
    let mut u_events: BTreeMap<HaplotypeEventKey, HaplotypeEventAcc> = BTreeMap::new();
    let mut r_events: BTreeMap<HaplotypeEventKey, u32> = BTreeMap::new();
    let mut spanning_u_frags: Vec<&Pass2FragObs> = Vec::new();

    for f in frags {
        if f.contig_idx != cidx {
            continue;
        }
        // Gate window coverage strictly on candidate endpoints `C[0]..=*C.last()` (counting spanning deletions)
        if u_covers_pos(f, p_first) && u_covers_pos(f, p_last) {
            u_dp += 1;
            spanning_u_frags.push(f);
            let mut mut_cands = Vec::new();
            for &cp in &cands_in_win {
                if find_u_base(&f.u_obs, cp)
                    .is_some_and(|o| b"ACGT"[o.base as usize] != rseq[(cp - 1) as usize])
                {
                    mut_cands.push(cp);
                }
            }
            for comp in partition_mutated_components(pack, cname, &mut_cands) {
                if comp.len() == 1 {
                    let p = comp[0];
                    let obs = find_u_base(&f.u_obs, p).unwrap();
                    let key = HaplotypeEventKey {
                        positions: vec![p],
                        alt_bases: vec![b"ACGT"[obs.base as usize]],
                        is_split_codon: false,
                    };
                    let ent = u_events.entry(key).or_default();
                    ent.count += 1;
                    ent.mut_qsum += obs.qual as u64;
                    ent.mut_obs_count += 1;
                    ent.mut_err_sum += phred_err_prob(obs.qual);
                    add_strand_obs(&mut ent.alt_strand, obs.has_fwd, obs.has_rev);
                } else {
                    let k_min = comp[0];
                    let k_max = *comp.last().unwrap();
                    // Require verified observed internal bases across `k_min..=k_max` (zero `rseq` gap-fill fabrication!)
                    let obs_span: Option<Vec<AlignedBaseObs>> =
                        (k_min..=k_max).map(|p| find_u_base(&f.u_obs, p)).collect();
                    if let Some(obs_vec) = obs_span {
                        let positions: Vec<u32> = (k_min..=k_max).collect();
                        let alt_bases: Vec<u8> =
                            obs_vec.iter().map(|o| b"ACGT"[o.base as usize]).collect();
                        let mut q_sum = 0u64;
                        let mut n_mut = 0u64;
                        let mut err_sum = 0.0f64;
                        for o in &obs_vec {
                            if b"ACGT"[o.base as usize] != rseq[(o.r_pos - 1) as usize] {
                                q_sum += o.qual as u64;
                                n_mut += 1;
                                err_sum += phred_err_prob(o.qual);
                            }
                        }
                        let hf = obs_vec.iter().any(|o| o.has_fwd);
                        let hr = obs_vec.iter().any(|o| o.has_rev);
                        let key = HaplotypeEventKey {
                            positions,
                            alt_bases,
                            is_split_codon: false,
                        };
                        let ent = u_events.entry(key).or_default();
                        ent.count += 1;
                        ent.mut_qsum += q_sum;
                        ent.mut_obs_count += n_mut;
                        ent.mut_err_sum += err_sum;
                        add_strand_obs(&mut ent.alt_strand, hf, hr);
                    }
                }
            }
        }

        if r_covers_pos(f, p_first) && r_covers_pos(f, p_last) {
            r_dp += 1;
            let mut mut_cands_r = Vec::new();
            for &cp in &cands_in_win {
                if find_r_base(&f.r_obs, cp)
                    .is_some_and(|b| b"ACGT"[b as usize] != rseq[(cp - 1) as usize])
                {
                    mut_cands_r.push(cp);
                }
            }
            for comp in partition_mutated_components(pack, cname, &mut_cands_r) {
                if comp.len() == 1 {
                    let p = comp[0];
                    let b = find_r_base(&f.r_obs, p).unwrap();
                    let key = HaplotypeEventKey {
                        positions: vec![p],
                        alt_bases: vec![b"ACGT"[b as usize]],
                        is_split_codon: false,
                    };
                    *r_events.entry(key).or_insert(0) += 1;
                } else {
                    let k_min = comp[0];
                    let k_max = *comp.last().unwrap();
                    let raw_span: Option<Vec<u8>> = (k_min..=k_max)
                        .map(|p| find_r_base(&f.r_obs, p).map(|b| b"ACGT"[b as usize]))
                        .collect();
                    if let Some(alt_bases) = raw_span {
                        let key = HaplotypeEventKey {
                            positions: (k_min..=k_max).collect(),
                            alt_bases,
                            is_split_codon: false,
                        };
                        *r_events.entry(key).or_insert(0) += 1;
                    }
                }
            }
        }
    }

    let bg_strands = compute_window_bg_strands(&u_events, &spanning_u_frags, rseq, u_dp, params);
    EvaluatedWindow {
        u_dp,
        r_dp,
        is_split_codon: false,
        window_positions: cands_in_win,
        u_events,
        r_events,
        bg_strands,
    }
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

    // Pass 1: Paired-molecule unmasked + raw base counts, strand counts, error-prob sums, and indel counts.
    let mut counts_unmasked: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut qsum_unmasked: Vec<Vec<[u64; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u64; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut errsum_unmasked: Vec<Vec<[f64; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0.0f64; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut strand_unmasked: Vec<Vec<[[u32; 3]; 4]>> = contig_names
        .iter()
        .map(|k| vec![[[0u32; 3]; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut counts_raw: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_unmasked: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();
    let mut del_strand_unmasked: Vec<Vec<[u32; 3]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 3]; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_raw: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();

    let mut indels_unmasked: IndelUnmaskedMap = HashMap::new();
    let mut indels_raw: IndelRawMap = HashMap::new();
    let mut mate_cache: HashMap<(usize, String), BamRead> = HashMap::new();

    let mut process_frag = |frag: MergedFragment| {
        let cidx = frag.contig_idx;
        let clen = counts_unmasked[cidx].len() as u32;
        for b in &frag.raw_q_bases {
            counts_raw[cidx][(b.r_pos - 1) as usize][b.base as usize] += 1;
        }
        for b in &frag.unmasked_q_bases {
            let idx = (b.r_pos - 1) as usize;
            let bi = b.base as usize;
            counts_unmasked[cidx][idx][bi] += 1;
            qsum_unmasked[cidx][idx][bi] += b.qual as u64;
            errsum_unmasked[cidx][idx][bi] += phred_err_prob(b.qual);
            add_strand_obs(&mut strand_unmasked[cidx][idx][bi], b.has_fwd, b.has_rev);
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
                    let idx = (p - 1) as usize;
                    del_cov_unmasked[cidx][idx] += 1;
                    add_strand_obs(&mut del_strand_unmasked[cidx][idx], ind.has_fwd, ind.has_rev);
                }
            }
            let ent = indels_unmasked
                .entry((cidx, ind.anchor_pos, ind.kind))
                .or_default();
            ent.count += 1;
            ent.qsum += ind.mean_qual as u64;
            ent.err_sum += phred_err_prob(ind.mean_qual);
            add_strand_obs(&mut ent.strand, ind.has_fwd, ind.has_rev);
        }
    };

    let stream_stats = stream_bam_primary_reads(
        bam_path,
        &contig_names,
        &pack.ref_seqs,
        params.min_mapq,
        |r: BamRead| {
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
        },
    )?;
    for (_k, orphan) in mate_cache {
        process_frag(merge_read_pair_observations(
            &orphan,
            None,
            &mask,
            params.min_qual,
        ));
    }

    if stream_stats.primary_mapped_passing_mapq == 0 {
        if stream_stats.primary_mapped_total > 0 {
            bail!(
                "Zero primary mapped reads passed min_mapq={} (filtered all {} primary mapped reads) in {}",
                params.min_mapq,
                stream_stats.primary_mapped_total,
                bam_path.display()
            );
        }
        bail!(
            "Zero primary mapped reads in BAM {}; refusing to exit 0 on empty input",
            bam_path.display()
        );
    }

    // Identify candidate substitution sites, covered intervals, median depths, and clean invariant sites
    let mut cand_sites_per_contig: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); n_c];
    let mut major_consensus_per_contig: Vec<HashMap<u32, u8>> = vec![HashMap::new(); n_c];
    let mut contig_median_depths = BTreeMap::new();
    let mut contig_covered_median_depths = BTreeMap::new();
    let mut covered_intervals: BTreeMap<String, Vec<(u32, u32)>> = BTreeMap::new();
    let mut invariant_counts: Vec<(u32, u32)> = Vec::new();

    for cidx in 0..n_c {
        let cname = &contig_names[cidx];
        let rseq = &pack.ref_seqs[cname];
        let mut depths_all = Vec::with_capacity(rseq.len());
        let mut depths_cov = Vec::new();
        let mut intervals: Vec<(u32, u32)> = Vec::new();
        let mut cur_run: Option<(u32, u32)> = None;

        for (i, &rb) in rseq.iter().enumerate() {
            let pos1 = (i + 1) as u32;
            let c = counts_unmasked[cidx][i];
            let acgt_dp: u32 = c.iter().sum();
            let del_u: u32 = del_cov_unmasked[cidx][i];
            let dp: u32 = acgt_dp + del_u;
            depths_all.push(dp);

            if dp >= params.min_depth {
                depths_cov.push(dp);
                match cur_run {
                    Some((s, e)) if pos1 == e + 1 => cur_run = Some((s, pos1)),
                    Some(prev) => {
                        intervals.push(prev);
                        cur_run = Some((pos1, pos1));
                    }
                    None => cur_run = Some((pos1, pos1)),
                }
            } else if let Some(prev) = cur_run.take() {
                intervals.push(prev);
            }

            let ref_idx = match rb {
                b'A' => 0usize,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            };
            if dp >= params.min_depth && ref_idx < 4 {
                let mut has_cand = false;
                for (b_idx, &cnt_b) in c.iter().enumerate() {
                    if b_idx == ref_idx {
                        continue;
                    }
                    let af = (cnt_b as f64) / (dp as f64);
                    if af >= params.min_freq && cnt_b >= 2 {
                        cand_sites_per_contig[cidx].insert(pos1);
                        has_cand = true;
                    }
                    // Restrict split-codon partner exon override strictly to fixed alleles (`af >= 0.90`)
                    if af >= 0.90 {
                        major_consensus_per_contig[cidx].insert(pos1, b"ACGT"[b_idx]);
                    }
                }
                // Exclude deleted reads (`del_cov`) from substitution invariant_counts (`acgt_dp >= 20`, `del_frac < 0.05`, `non_ref / acgt_dp < 0.05`)
                if !has_cand && acgt_dp >= 20 {
                    let del_frac = (del_u as f64) / (dp as f64);
                    let non_ref = acgt_dp.saturating_sub(c[ref_idx]);
                    if del_frac < 0.05 && ((non_ref as f64) / (acgt_dp as f64)) < 0.05 {
                        invariant_counts.push((non_ref, acgt_dp));
                    }
                }
            }
        }
        if let Some(prev) = cur_run {
            intervals.push(prev);
        }

        depths_all.sort_unstable();
        let med_all = if depths_all.is_empty() {
            0
        } else {
            depths_all[depths_all.len() / 2]
        };
        depths_cov.sort_unstable();
        let med_cov = if depths_cov.is_empty() {
            0
        } else {
            depths_cov[depths_cov.len() / 2]
        };
        contig_median_depths.insert(cname.clone(), med_all);
        contig_covered_median_depths.insert(cname.clone(), med_cov);
        covered_intervals.insert(cname.clone(), intervals);
    }

    let (invariant_error_estimate, invariant_rho_estimate) =
        estimate_error_and_overdispersion_from_invariant(&invariant_counts);

    // Build candidate pair edges & unified Pass-2 `edge_sites[cidx]` = `pair_edges` endpoints U `trip[0..3]` of >=2-candidate codons (`H3` + `P2.3`)
    let mut pair_edges: Vec<PairEdgeTable> = vec![BTreeMap::new(); n_c];
    let mut edge_sites: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); n_c];

    for cidx in 0..n_c {
        let cname = &contig_names[cidx];
        let cset = &cand_sites_per_contig[cidx];
        let cands: Vec<u32> = cset.iter().copied().collect();
        for a in 0..cands.len() {
            for b in (a + 1)..cands.len() {
                let p1 = cands[a];
                let p2 = cands[b];
                if p2 == p1 + 1 || shares_any_codon(pack, cname, p1, p2) {
                    pair_edges[cidx].insert((p1, p2), [0u32; 4]);
                    edge_sites[cidx].insert(p1);
                    edge_sites[cidx].insert(p2);
                }
            }
        }
        for prod in &pack.products {
            if prod.contig != *cname {
                continue;
            }
            for trip in &prod.codons {
                let mut distinct_cands = [0u32; 3];
                let mut n_hit = 0usize;
                for &gp in trip {
                    if cset.contains(&gp) && !distinct_cands[..n_hit].contains(&gp) {
                        distinct_cands[n_hit] = gp;
                        n_hit += 1;
                    }
                }
                if n_hit >= 2 {
                    for &gp in trip {
                        edge_sites[cidx].insert(gp);
                    }
                }
            }
        }
    }

    let any_mnm_edges = edge_sites.iter().any(|s| !s.is_empty());
    let mut windows_per_contig: Vec<Vec<EvaluatedWindow>> = vec![Vec::new(); n_c];

    if any_mnm_edges {
        let mut mate_cache2: HashMap<(usize, String), BamRead> = HashMap::new();
        let mut frag_cand_obs: Vec<Pass2FragObs> = Vec::new();

        let mut collect_cand = |frag: MergedFragment| {
            let cidx = frag.contig_idx;
            let eset = &edge_sites[cidx];
            if eset.is_empty() {
                return;
            }
            let e_min = *eset.first().unwrap();
            let e_max = *eset.last().unwrap();
            let rseq = &pack.ref_seqs[&contig_names[cidx]];
            let clen = rseq.len() as u32;

            let u_obs: Vec<AlignedBaseObs> = frag
                .unmasked_q_bases
                .iter()
                .copied()
                .filter(|b| eset.contains(&b.r_pos))
                .collect();
            let u_dels: Vec<(u32, u32, bool, bool)> = frag
                .unmasked_indels
                .iter()
                .filter_map(|ind| match ind.kind {
                    IndelKind::Deletion(dlen) => {
                        let ds = ind.anchor_pos + 1;
                        let de = (ind.anchor_pos + dlen).min(clen);
                        if ds <= de
                            && ds <= e_max
                            && de >= e_min
                            && eset.range(ds..=de).next().is_some()
                        {
                            Some((ds, de, ind.has_fwd, ind.has_rev))
                        } else {
                            None
                        }
                    }
                    IndelKind::Insertion(_) => None,
                })
                .collect();

            let r_obs: Vec<(u32, u8)> = frag
                .raw_q_bases
                .iter()
                .filter(|b| eset.contains(&b.r_pos))
                .map(|b| (b.r_pos, b.base))
                .collect();
            let r_dels: Vec<(u32, u32)> = frag
                .raw_indels
                .iter()
                .filter_map(|ind| match ind.kind {
                    IndelKind::Deletion(dlen) => {
                        let ds = ind.anchor_pos + 1;
                        let de = (ind.anchor_pos + dlen).min(clen);
                        if ds <= de
                            && ds <= e_max
                            && de >= e_min
                            && eset.range(ds..=de).next().is_some()
                        {
                            Some((ds, de))
                        } else {
                            None
                        }
                    }
                    IndelKind::Insertion(_) => None,
                })
                .collect();

            if u_obs.len() >= 2 && !pair_edges[cidx].is_empty() {
                for i in 0..u_obs.len() {
                    for j in (i + 1)..u_obs.len() {
                        let b1 = u_obs[i];
                        let b2 = u_obs[j];
                        if let Some(tab) = pair_edges[cidx].get_mut(&(b1.r_pos, b2.r_pos)) {
                            let a1 = b"ACGT"[b1.base as usize] != rseq[(b1.r_pos - 1) as usize];
                            let a2 = b"ACGT"[b2.base as usize] != rseq[(b2.r_pos - 1) as usize];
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

            if !u_obs.is_empty() || !u_dels.is_empty() || !r_obs.is_empty() || !r_dels.is_empty() {
                frag_cand_obs.push(Pass2FragObs {
                    contig_idx: cidx,
                    u_obs,
                    u_dels,
                    r_obs,
                    r_dels,
                });
            }
        };

        stream_bam_primary_reads(
            bam_path,
            &contig_names,
            &pack.ref_seqs,
            params.min_mapq,
            |r: BamRead| {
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
            },
        )?;
        for (_k, orphan) in mate_cache2 {
            collect_cand(merge_read_pair_observations(
                &orphan,
                None,
                &mask,
                params.min_qual,
            ));
        }

        for cidx in 0..n_c {
            if edge_sites[cidx].is_empty() {
                continue;
            }
            let cname = &contig_names[cidx];
            let rseq = &pack.ref_seqs[cname];
            let cset = &cand_sites_per_contig[cidx];
            let mut contig_windows: Vec<EvaluatedWindow> = Vec::new();
            let mut split_claimed_sites: BTreeSet<u32> = BTreeSet::new();

            // A. Evaluate spliced split-codon cis clusters (`trip[2] - trip[0] > 2`, e.g. `M2` `[25, 26, 715]`)
            let mut split_trips: BTreeSet<[u32; 3]> = BTreeSet::new();
            for prod in &pack.products {
                if prod.contig != *cname {
                    continue;
                }
                for &trip in &prod.codons {
                    if trip[2].saturating_sub(trip[0]) > 2
                        && trip.iter().filter(|&&gp| cset.contains(&gp)).count() >= 2
                    {
                        split_trips.insert(trip);
                    }
                }
            }

            for trip in split_trips {
                let mut tcands: Vec<u32> =
                    trip.iter().copied().filter(|gp| cset.contains(gp)).collect();
                tcands.sort_unstable();
                tcands.dedup();
                if tcands.len() < 2 {
                    continue;
                }
                let mut sadj: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
                for a in 0..tcands.len() {
                    for b in (a + 1)..tcands.len() {
                        let p1 = tcands[a];
                        let p2 = tcands[b];
                        if let Some(&tab) = pair_edges[cidx].get(&(p1, p2)) {
                            let tot = tab[0] + tab[1] + tab[2] + tab[3];
                            let min_alt = (tab[1] + tab[3]).min(tab[2] + tab[3]);
                            if tot >= params.min_depth
                                && tab[3] >= 2
                                && min_alt > 0
                                && ((tab[3] as f64) / (min_alt as f64)) >= params.mnm_cis_frac
                            {
                                sadj.entry(p1).or_default().push(p2);
                                sadj.entry(p2).or_default().push(p1);
                            }
                        }
                    }
                }
                let mut vis: BTreeSet<u32> = BTreeSet::new();
                for &sp in sadj.keys() {
                    if !vis.insert(sp) {
                        continue;
                    }
                    let mut comp = Vec::new();
                    let mut st = vec![sp];
                    while let Some(u) = st.pop() {
                        comp.push(u);
                        if let Some(neis) = sadj.get(&u) {
                            for &v in neis {
                                if vis.insert(v) {
                                    st.push(v);
                                }
                            }
                        }
                    }
                    comp.sort_unstable();
                    let is_contiguous = comp.windows(2).all(|w| w[1] == w[0] + 1);
                    if comp.len() >= 2 && !is_contiguous {
                        let min_single_site_dp = comp
                            .iter()
                            .map(|&p| {
                                let idx = (p - 1) as usize;
                                counts_unmasked[cidx][idx].iter().sum::<u32>()
                                    + del_cov_unmasked[cidx][idx]
                            })
                            .min()
                            .unwrap_or(0);
                        let eval_w = evaluate_split_codon_window(
                            comp.clone(),
                            &frag_cand_obs,
                            cidx,
                            rseq,
                            params,
                        );
                        // Task P0.4: skip `!is_contiguous` `SPLIT_CODON_MNM` before claiming positions when `u_dp < 0.5 * min_single_site_dp`
                        if eval_w.u_dp < params.min_depth
                            || (eval_w.u_dp as f64) < 0.5 * (min_single_site_dp as f64)
                        {
                            continue;
                        }
                        let has_passing_split = eval_w.u_events.iter().any(|(k, acc)| {
                            k.is_split_codon
                                && acc.count >= 2
                                && ((acc.count as f64) / (eval_w.u_dp as f64)) >= params.min_freq
                        });
                        if has_passing_split {
                            for &p in &comp {
                                split_claimed_sites.insert(p);
                            }
                            contig_windows.push(eval_w);
                        }
                    }
                }
            }

            // B. Build disjoint multi-frame non-split candidate windows `C` (`|C| >= 2`) under
            //    `shares_non_split_codon(p1, p2) || (p2 == p1 + 1 && cis_cooccurring_ge2(p1, p2))` (`Task P0.1` + `H2`)
            let rem_cands: Vec<u32> = cset
                .iter()
                .copied()
                .filter(|p| !split_claimed_sites.contains(p))
                .collect();
            let mut win_adj: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            for a in 0..rem_cands.len() {
                for b in (a + 1)..rem_cands.len() {
                    let p1 = rem_cands[a];
                    let p2 = rem_cands[b];
                    let cis_adj = p2 == p1 + 1
                        && pair_edges[cidx]
                            .get(&(p1, p2))
                            .is_some_and(|tab| tab[3] >= 2);
                    if cis_adj || shares_non_split_codon(pack, cname, p1, p2) {
                        win_adj.entry(p1).or_default().push(p2);
                        win_adj.entry(p2).or_default().push(p1);
                    }
                }
            }

            let mut visited_w: BTreeSet<u32> = BTreeSet::new();
            for &start_p in win_adj.keys() {
                if !visited_w.insert(start_p) {
                    continue;
                }
                let mut win_cands = Vec::new();
                let mut stack = vec![start_p];
                while let Some(u) = stack.pop() {
                    win_cands.push(u);
                    if let Some(neis) = win_adj.get(&u) {
                        for &v in neis {
                            if visited_w.insert(v) {
                                stack.push(v);
                            }
                        }
                    }
                }
                win_cands.sort_unstable();
                if win_cands.len() >= 2 {
                    contig_windows.push(evaluate_nonsplit_window(
                        pack,
                        cname,
                        win_cands,
                        &frag_cand_obs,
                        cidx,
                        rseq,
                        params,
                    ));
                }
            }

            windows_per_contig[cidx] = contig_windows;
        }
    }

    // Assemble final sorted list of CalledVariant records
    let mut variants = Vec::new();

    for cidx in 0..n_c {
        let cname = &contig_names[cidx];
        let rseq = &pack.ref_seqs[cname];
        let maj_ov = &major_consensus_per_contig[cidx];

        // Track `(pos, alt_base)` emitted in Loop 1 so unemitted split haplotypes automatically fall back to marginal SNVs in Loop 2
        let mut emitted_site_alleles: BTreeSet<(u32, u8)> = BTreeSet::new();

        // 1. Emit multi-frame window haplotypes (`SNV`, `MNM`, and `SPLIT_CODON_MNM`)
        for win in &windows_per_contig[cidx] {
            if win.u_dp < params.min_depth {
                continue;
            }
            if win.is_split_codon {
                let min_single_site_dp = win
                    .window_positions
                    .iter()
                    .map(|&p| {
                        let idx = (p - 1) as usize;
                        counts_unmasked[cidx][idx].iter().sum::<u32>() + del_cov_unmasked[cidx][idx]
                    })
                    .min()
                    .unwrap_or(0);
                if (win.u_dp as f64) < 0.5 * (min_single_site_dp as f64) {
                    continue;
                }
            }

            for (key, acc) in &win.u_events {
                if acc.count < 2 {
                    continue;
                }
                let af = (acc.count as f64) / (win.u_dp as f64);
                if af < params.min_freq {
                    continue;
                }

                let ref_bytes: Vec<u8> = key
                    .positions
                    .iter()
                    .map(|&p| rseq[(p - 1) as usize])
                    .collect();
                if key.alt_bases == ref_bytes {
                    continue;
                }

                let mut pos_to_alt = BTreeMap::new();
                for (&p, &ab) in key.positions.iter().zip(key.alt_bases.iter()) {
                    if ab != rseq[(p - 1) as usize] {
                        pos_to_alt.insert(p, ab);
                        emitted_site_alleles.insert((p, ab));
                    }
                }

                let vtype = if key.is_split_codon {
                    "SPLIT_CODON_MNM"
                } else if key.positions.len() == 1 {
                    "SNV"
                } else {
                    "MNM"
                };

                let raw_cnt = win.r_events.get(key).copied().unwrap_or(0);
                let raw_d = win.r_dp.max(win.u_dp);
                let raw_af = (raw_cnt as f64) / (raw_d.max(1) as f64);

                let mq = if acc.mut_obs_count > 0 {
                    (acc.mut_qsum as f64) / (acc.mut_obs_count as f64)
                } else {
                    0.0
                };
                let eff_q = effective_qual_from_err_sum(acc.mut_err_sum, acc.mut_obs_count);

                let (alt_fwd, alt_rev) = split_disjoint_strand_counts(acc.alt_strand);
                let (ref_fwd, ref_rev) =
                    if let Some(&(r_str, na_str)) = win.bg_strands.get(key) {
                        if r_str.iter().sum::<u32>() > 0 {
                            split_disjoint_strand_counts(r_str)
                        } else {
                            split_disjoint_strand_counts(na_str)
                        }
                    } else {
                        (0, 0)
                    };
                let (strand_bias_p, _) = fisher_exact_2x2(alt_fwd, alt_rev, ref_fwd, ref_rev);
                let bb_p_value = beta_binomial_tail_pvalue(
                    acc.count,
                    win.u_dp,
                    invariant_error_estimate,
                    invariant_rho_estimate,
                );

                let (prim, cons) =
                    annotate_substitution_consequences(pack, cname, rseq, &pos_to_alt, maj_ov);

                variants.push(CalledVariant {
                    contig: cname.clone(),
                    pos: key.positions[0],
                    end_pos: *key.positions.last().unwrap(),
                    positions: key.positions.clone(),
                    variant_type: vtype.to_string(),
                    ref_allele: String::from_utf8_lossy(&ref_bytes).into_owned(),
                    alt_allele: String::from_utf8_lossy(&key.alt_bases).into_owned(),
                    alt_depth: acc.count,
                    depth: win.u_dp,
                    raw_alt_depth: raw_cnt,
                    raw_depth: raw_d,
                    alt_freq: (af * 1e6).round() / 1e6,
                    raw_alt_freq: (raw_af * 1e6).round() / 1e6,
                    mean_qual: (mq * 10.0).round() / 10.0,
                    effective_qual: eff_q,
                    primer_masked_reads_excluded: raw_d.saturating_sub(win.u_dp),
                    alt_fwd,
                    alt_rev,
                    ref_fwd,
                    ref_rev,
                    strand_bias_p,
                    bb_p_value,
                    primary_consequence: prim,
                    consequences: cons,
                });
            }
        }

        // 2. Emit remaining single-nucleotide substitutions (including marginal SNV fallback) using canonical `DP = ACGT + DEL`!
        for &pos1 in &cand_sites_per_contig[cidx] {
            let i = (pos1 - 1) as usize;
            let c_u = counts_unmasked[cidx][i];
            let c_r = counts_raw[cidx][i];
            let dp_u: u32 = c_u.iter().sum::<u32>() + del_cov_unmasked[cidx][i];
            let dp_r: u32 = (c_r.iter().sum::<u32>() + del_cov_raw[cidx][i]).max(dp_u);
            if dp_u < params.min_depth {
                continue;
            }
            let rb = rseq[i];
            let ref_idx = match rb {
                b'A' => 0usize,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            };
            for (b_idx, &cnt_u) in c_u.iter().enumerate() {
                let ab = b"ACGT"[b_idx];
                if ab == rb || emitted_site_alleles.contains(&(pos1, ab)) {
                    continue;
                }
                let af_u = (cnt_u as f64) / (dp_u as f64);
                if af_u < params.min_freq || cnt_u < 2 {
                    continue;
                }
                let cnt_r = c_r[b_idx];
                let af_r = (cnt_r as f64) / (dp_r.max(1) as f64);
                let mq = (qsum_unmasked[cidx][i][b_idx] as f64) / (cnt_u as f64);
                let eff_q = effective_qual_from_err_sum(
                    errsum_unmasked[cidx][i][b_idx],
                    cnt_u as u64,
                );

                let (alt_fwd, alt_rev) =
                    split_disjoint_strand_counts(strand_unmasked[cidx][i][b_idx]);
                let bg_strand = if ref_idx < 4 && c_u[ref_idx] > 0 {
                    strand_unmasked[cidx][i][ref_idx]
                } else {
                    let mut non_alt = del_strand_unmasked[cidx][i];
                    for (other_b, &st) in strand_unmasked[cidx][i].iter().enumerate() {
                        if other_b != b_idx {
                            non_alt[0] += st[0];
                            non_alt[1] += st[1];
                            non_alt[2] += st[2];
                        }
                    }
                    non_alt
                };
                let (ref_fwd, ref_rev) = split_disjoint_strand_counts(bg_strand);
                let (strand_bias_p, _) = fisher_exact_2x2(alt_fwd, alt_rev, ref_fwd, ref_rev);
                let bb_p_value = beta_binomial_tail_pvalue(
                    cnt_u,
                    dp_u,
                    invariant_error_estimate,
                    invariant_rho_estimate,
                );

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
                    effective_qual: eff_q,
                    primer_masked_reads_excluded: dp_r.saturating_sub(dp_u),
                    alt_fwd,
                    alt_rev,
                    ref_fwd,
                    ref_rev,
                    strand_bias_p,
                    bb_p_value,
                    primary_consequence: prim,
                    consequences: cons,
                });
            }
        }

        // 3. Emit Indels (`INS` and `DEL`) with min-span deletion depth and clamped Insertion `dp_u.max(cnt_u)`!
        for (&(ic, anchor, ref kind), acc) in &indels_unmasked {
            let cnt_u = acc.count;
            if ic != cidx || anchor == 0 || (anchor as usize) > rseq.len() || cnt_u < 2 {
                continue;
            }
            let cnt_r = indels_raw
                .get(&(ic, anchor, kind.clone()))
                .copied()
                .unwrap_or(0);

            let (dp_u, dp_r, bg_strand) = match kind {
                IndelKind::Deletion(del_len) => {
                    let del_start = anchor + 1;
                    let del_end = (anchor + *del_len).min(rseq.len() as u32);
                    if del_start > del_end {
                        continue;
                    }
                    let mut min_u = u32::MAX;
                    let mut bottleneck_idx = (del_start - 1) as usize;
                    for p in del_start..=del_end {
                        let idx = (p - 1) as usize;
                        let site_dp =
                            counts_unmasked[cidx][idx].iter().sum::<u32>() + del_cov_unmasked[cidx][idx];
                        if site_dp < min_u {
                            min_u = site_dp;
                            bottleneck_idx = idx;
                        }
                    }
                    let du = min_u.max(cnt_u);
                    let min_r = (del_start..=del_end)
                        .map(|p| {
                            let idx = (p - 1) as usize;
                            counts_raw[cidx][idx].iter().sum::<u32>() + del_cov_raw[cidx][idx]
                        })
                        .min()
                        .unwrap_or(0);
                    let dr = min_r.max(cnt_r).max(du);

                    let mut acgt_st = [0u32; 3];
                    for st in &strand_unmasked[cidx][bottleneck_idx] {
                        acgt_st[0] += st[0];
                        acgt_st[1] += st[1];
                        acgt_st[2] += st[2];
                    }
                    let bg = if acgt_st.iter().sum::<u32>() > 0 {
                        acgt_st
                    } else {
                        let dst = del_strand_unmasked[cidx][bottleneck_idx];
                        [
                            dst[0].saturating_sub(acc.strand[0]),
                            dst[1].saturating_sub(acc.strand[1]),
                            dst[2].saturating_sub(acc.strand[2]),
                        ]
                    };
                    (du, dr, bg)
                }
                IndelKind::Insertion(_) => {
                    let idx = (anchor - 1) as usize;
                    let du = (counts_unmasked[cidx][idx].iter().sum::<u32>()
                        + del_cov_unmasked[cidx][idx])
                        .max(cnt_u);
                    let dr = (counts_raw[cidx][idx].iter().sum::<u32>() + del_cov_raw[cidx][idx])
                        .max(cnt_r)
                        .max(du);
                    let mut tot_st = del_strand_unmasked[cidx][idx];
                    for st in &strand_unmasked[cidx][idx] {
                        tot_st[0] += st[0];
                        tot_st[1] += st[1];
                        tot_st[2] += st[2];
                    }
                    let bg = [
                        tot_st[0].saturating_sub(acc.strand[0]),
                        tot_st[1].saturating_sub(acc.strand[1]),
                        tot_st[2].saturating_sub(acc.strand[2]),
                    ];
                    (du, dr, bg)
                }
            };

            if dp_u < params.min_depth {
                continue;
            }
            let af_u = (cnt_u as f64) / (dp_u as f64);
            if af_u < params.min_freq {
                continue;
            }
            let af_r = (cnt_r as f64) / (dp_r.max(1) as f64);
            let mq = (acc.qsum as f64) / (cnt_u as f64);
            let eff_q = effective_qual_from_err_sum(acc.err_sum, cnt_u as u64);
            let (alt_fwd, alt_rev) = split_disjoint_strand_counts(acc.strand);
            let (ref_fwd, ref_rev) = split_disjoint_strand_counts(bg_strand);
            let (strand_bias_p, _) = fisher_exact_2x2(alt_fwd, alt_rev, ref_fwd, ref_rev);
            let bb_p_value = beta_binomial_tail_pvalue(
                cnt_u,
                dp_u,
                invariant_error_estimate,
                invariant_rho_estimate,
            );

            let (vtype, end_pos, ref_str, alt_str, prim) = match kind {
                IndelKind::Insertion(seq) => {
                    let s = String::from_utf8_lossy(seq).into_owned();
                    let anchor_b = rseq[(anchor - 1) as usize] as char;
                    let in_frame = seq.len().is_multiple_of(3);
                    let note = if let Some(hits) =
                        pack.pos_to_codons.get(&(cname.clone(), anchor))
                    {
                        let h = hits
                            .iter()
                            .find(|h| pack.products[h.product_idx].is_primary_orf)
                            .unwrap_or(&hits[0]);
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
                    let in_frame = (*del_len).is_multiple_of(3);
                    let note = if let Some(hits) =
                        pack.pos_to_codons.get(&(cname.clone(), del_start))
                    {
                        let h = hits
                            .iter()
                            .find(|h| pack.products[h.product_idx].is_primary_orf)
                            .unwrap_or(&hits[0]);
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
                effective_qual: eff_q,
                primer_masked_reads_excluded: dp_r.saturating_sub(dp_u),
                alt_fwd,
                alt_rev,
                ref_fwd,
                ref_rev,
                strand_bias_p,
                bb_p_value,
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
        schema_version: "bircon-call/2".to_string(),
        profile_pack: pack.pack_name.clone(),
        pack_version: pack.manifest.pack_version.clone(),
        snapshot_date: pack.manifest.snapshot_date.clone(),
        primer_scheme_inferred: primer_report
            .map(|r| r.primer_scheme_inferred.clone())
            .unwrap_or_else(|| "none".to_string()),
        library_structure_inferred: primer_report
            .map(|r| r.library_structure_inferred.clone())
            .unwrap_or_else(|| "none".to_string()),
        mask_policy: primer_report
            .map(|r| r.mask_policy.clone())
            .unwrap_or_else(|| "none".to_string()),
        min_qual: params.min_qual,
        min_mapq: params.min_mapq,
        min_freq: params.min_freq,
        min_depth: params.min_depth,
        contig_median_depths,
        contig_covered_median_depths,
        covered_intervals,
        invariant_error_estimate,
        invariant_rho_estimate,
        variants,
    })
}

/// Render tabular TSV compatible with per-segment/per-sample Galaxy collection collapsing (`REGION` first col).
pub fn format_call_tsv(report: &CallReport) -> String {
    let mut out = String::from(
        "REGION\tPOS\tEND_POS\tPOSITIONS\tVARIANT_TYPE\tREF\tALT\tALT_DP\tDP\tRAW_DP\tALT_FREQ\tRAW_ALT_FREQ\tMEAN_QUAL\tEFF_QUAL\tMASKED_EXCLUDED\tALT_FWD\tALT_REV\tREF_FWD\tREF_REV\tSTRAND_P\tBB_PVAL\tPRIMARY_AA\tALL_CONSEQUENCES\n",
    );
    for v in &report.variants {
        let positions_str = v
            .positions
            .iter()
            .map(|p| p.to_string())
            .collect::<Vec<_>>()
            .join(",");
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
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{:.6e}\t{}\t{}\n",
            v.contig,
            v.pos,
            v.end_pos,
            positions_str,
            v.variant_type,
            v.ref_allele,
            v.alt_allele,
            v.alt_depth,
            v.depth,
            v.raw_depth,
            v.alt_freq,
            v.raw_alt_freq,
            v.mean_qual,
            v.effective_qual,
            v.primer_masked_reads_excluded,
            v.alt_fwd,
            v.alt_rev,
            v.ref_fwd,
            v.ref_rev,
            v.strand_bias_p,
            v.bb_p_value,
            v.primary_consequence,
            all_cons
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{ CodonHit, CodingProduct, EggmanManifest };
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;
    use std::path::PathBuf;

    struct SynthBamRec<'a> {
        qname: &'a str,
        ref_id: i32,
        pos0: i32,
        mapq: u8,
        flag: u16,
        next_ref_id: i32,
        cigar: &'a [(u32, u32)], // (len, op: 0=M, 1=I, 2=D)
        seq: &'a [u8],
        quals: &'a [u8],
    }

    fn encode_test_bam(refs: &[(&str, u32)], reads: &[SynthBamRec<'_>]) -> Vec<u8> {
        let mut raw = Vec::new();
        raw.extend_from_slice(b"BAM\x01");
        let hdr = b"@HD\tVN:1.6\tSO:coordinate\n";
        raw.extend_from_slice(&(hdr.len() as i32).to_le_bytes());
        raw.extend_from_slice(hdr);
        raw.extend_from_slice(&(refs.len() as i32).to_le_bytes());
        for &(rname, rlen) in refs {
            let l_name = (rname.len() + 1) as i32;
            raw.extend_from_slice(&l_name.to_le_bytes());
            raw.extend_from_slice(rname.as_bytes());
            raw.push(0);
            raw.extend_from_slice(&(rlen as i32).to_le_bytes());
        }
        for rd in reads {
            assert_eq!(rd.seq.len(), rd.quals.len());
            let l_read_name = (rd.qname.len() + 1) as u8;
            let l_seq = rd.seq.len();
            let packed_len = l_seq.div_ceil(2);
            let mut rec = Vec::new();
            rec.extend_from_slice(&rd.ref_id.to_le_bytes());
            rec.extend_from_slice(&rd.pos0.to_le_bytes());
            rec.push(l_read_name);
            rec.push(rd.mapq);
            rec.extend_from_slice(&4680u16.to_le_bytes());
            rec.extend_from_slice(&(rd.cigar.len() as u16).to_le_bytes());
            rec.extend_from_slice(&rd.flag.to_le_bytes());
            rec.extend_from_slice(&(l_seq as i32).to_le_bytes());
            rec.extend_from_slice(&rd.next_ref_id.to_le_bytes());
            rec.extend_from_slice(&0i32.to_le_bytes());
            rec.extend_from_slice(&0i32.to_le_bytes());
            rec.extend_from_slice(rd.qname.as_bytes());
            rec.push(0);
            for &(clen, cop) in rd.cigar {
                let word = (clen << 4) | (cop & 0x0f);
                rec.extend_from_slice(&word.to_le_bytes());
            }
            let mut packed = vec![0u8; packed_len];
            for (idx, &b) in rd.seq.iter().enumerate() {
                let nib = match b.to_ascii_uppercase() {
                    b'A' => 1u8,
                    b'C' => 2,
                    b'G' => 4,
                    b'T' => 8,
                    _ => 15,
                };
                if idx.is_multiple_of(2) {
                    packed[idx / 2] |= nib << 4;
                } else {
                    packed[idx / 2] |= nib;
                }
            }
            rec.extend_from_slice(&packed);
            rec.extend_from_slice(rd.quals);

            raw.extend_from_slice(&(rec.len() as i32).to_le_bytes());
            raw.extend_from_slice(&rec);
        }
        let mut gz = GzEncoder::new(Vec::new(), Compression::default());
        gz.write_all(&raw).unwrap();
        gz.finish().unwrap()
    }

    fn write_temp_bam(tag: &str, bytes: &[u8]) -> PathBuf {
        let p = std::env::temp_dir().join(format!(
            "bircon_call_test_{}_{}.bam",
            std::process::id(),
            tag
        ));
        std::fs::write(&p, bytes).unwrap();
        p
    }

    type SynthProductDef<'a> = (&'a str, bool, &'a [(u32, u32)]);

    fn exons_to_codons_test(exons: &[(u32, u32)]) -> Vec<[u32; 3]> {
        let mut coords = Vec::new();
        for &(s, e) in exons {
            for p in s..=e {
                coords.push(p);
            }
        }
        coords.as_chunks::<3>().0.to_vec()
    }

    fn build_custom_pack(
        contig_name: &str,
        ref_seq: &[u8],
        product_defs: &[SynthProductDef<'_>],
    ) -> LoadedPack {
        let rlen = ref_seq.len() as u32;
        let mut ref_seqs = BTreeMap::new();
        ref_seqs.insert(contig_name.to_string(), ref_seq.to_vec());

        let mut products = Vec::new();
        let mut pos_to_codons: HashMap<(String, u32), Vec<CodonHit>> = HashMap::new();
        for (p_idx, &(pname, is_prim, exons)) in product_defs.iter().enumerate() {
            let codons = exons_to_codons_test(exons);
            for (c_idx, trip) in codons.iter().enumerate() {
                for (off, &gp) in trip.iter().enumerate() {
                    pos_to_codons
                        .entry((contig_name.to_string(), gp))
                        .or_default()
                        .push(CodonHit {
                            product_idx: p_idx,
                            codon_1based: (c_idx + 1) as u32,
                            offset_in_codon: off as u8,
                        });
                }
            }
            products.push(CodingProduct {
                name: pname.to_string(),
                contig: contig_name.to_string(),
                is_primary_orf: is_prim,
                codons,
            });
        }

        let manifest: EggmanManifest = serde_json::from_value(serde_json::json!({
            "pathogen_name": "synthetic_call_test",
            "reference_name": contig_name,
            "pack_version": "0.2.0",
            "snapshot_date": "2026-12-01",
            "ref_full_len": rlen,
            "coding_start": 1,
            "coding_end": rlen,
            "is_segmented": false,
            "forbid_intra_segment_recomb": false,
            "landmarks": [
                { "short_name": contig_name, "start": 1, "end": rlen }
            ]
        }))
        .unwrap();

        LoadedPack {
            pack_name: "synth_call_pack".to_string(),
            manifest,
            ref_seqs,
            products,
            pos_to_codons,
        }
    }

    fn make_base_obs(r_pos: u32, base_ch: u8, qual: u8, is_rev: bool) -> AlignedBaseObs {
        let b = match base_ch {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 0,
        };
        AlignedBaseObs {
            r_pos,
            base: b,
            qual,
            has_fwd: !is_rev,
            has_rev: is_rev,
        }
    }

    #[test]
    fn test_mate_base_vs_deletion_never_double_counted() {
        let contig_names = vec!["SEG1".to_string()];
        let mut ref_seqs = BTreeMap::new();
        ref_seqs.insert("SEG1".to_string(), vec![b'A'; 40]);
        let mask = CompiledSoftMask::from_report(None, &contig_names, &ref_seqs);

        // 1. Partial overhang: m1 spans 1..=35 with 6-bp Deletion at 11..=16 (anchor 10, Q35);
        //    m2 only overhangs 1..=13 (stops inside deletion at 13, Q35 bases at 11..=13).
        let mut m1_bases = Vec::new();
        for p in 1..=10 {
            m1_bases.push(make_base_obs(p, b'A', 35, false));
        }
        for p in 17..=35 {
            m1_bases.push(make_base_obs(p, b'A', 35, false));
        }
        let m1 = BamRead {
            qname: "pair_partial".to_string(),
            contig_idx: 0,
            flag: 0x0001 | 0x0040,
            mapq: 60,
            left_pos: 1,
            right_pos: 35,
            is_rev: false,
            can_pair_same_contig: true,
            bases: m1_bases.clone(),
            indels: vec![IndelObs {
                anchor_pos: 10,
                kind: IndelKind::Deletion(6),
                mean_qual: 35,
                has_fwd: true,
                has_rev: false,
            }],
        };

        let m2_partial = BamRead {
            qname: "pair_partial".to_string(),
            contig_idx: 0,
            flag: 0x0001 | 0x0080 | 0x0010,
            mapq: 60,
            left_pos: 1,
            right_pos: 13,
            is_rev: true,
            can_pair_same_contig: true,
            bases: (1..=13).map(|p| make_base_obs(p, b'C', 35, true)).collect(),
            indels: Vec::new(),
        };

        let merged_partial = merge_read_pair_observations(&m1, Some(&m2_partial), &mask, 20);
        // Deletion MUST be kept and overhang bases 11..=13 MUST be dropped -> DP(p) == 1 everywhere!
        assert_eq!(merged_partial.unmasked_indels.len(), 1);
        for p in 11..=16 {
            let base_cnt = merged_partial
                .unmasked_q_bases
                .iter()
                .filter(|b| b.r_pos == p)
                .count();
            assert_eq!(
                base_cnt, 0,
                "Overhang base at {} was double-counted alongside mate deletion",
                p
            );
        }

        // 2. Full junction span with >= 10 Phred base advantage: bases win, deletion dropped
        let mut m1_low_del = m1.clone();
        m1_low_del.indels[0].mean_qual = 22;
        let m2_full_hi = BamRead {
            qname: "pair_full".to_string(),
            contig_idx: 0,
            flag: 0x0001 | 0x0080 | 0x0010,
            mapq: 60,
            left_pos: 5,
            right_pos: 25,
            is_rev: true,
            can_pair_same_contig: true,
            bases: (5..=25).map(|p| make_base_obs(p, b'A', 35, true)).collect(),
            indels: Vec::new(),
        };
        let merged_bases_win =
            merge_read_pair_observations(&m1_low_del, Some(&m2_full_hi), &mask, 20);
        assert!(merged_bases_win.unmasked_indels.is_empty());
        for p in 11..=16 {
            assert_eq!(
                merged_bases_win
                    .unmasked_q_bases
                    .iter()
                    .filter(|b| b.r_pos == p)
                    .count(),
                1
            );
        }

        // 3. Full junction span within < 10 Phred margin (Q32 bases vs Q30 deletion): BOTH dropped in del_span!
        let mut m1_mid_del = m1.clone();
        m1_mid_del.indels[0].mean_qual = 30;
        let m2_full_mid = BamRead {
            qname: "pair_tie".to_string(),
            contig_idx: 0,
            flag: 0x0001 | 0x0080 | 0x0010,
            mapq: 60,
            left_pos: 5,
            right_pos: 25,
            is_rev: true,
            can_pair_same_contig: true,
            bases: (5..=25).map(|p| make_base_obs(p, b'A', 32, true)).collect(),
            indels: Vec::new(),
        };
        let merged_tie = merge_read_pair_observations(&m1_mid_del, Some(&m2_full_mid), &mask, 20);
        assert!(merged_tie.unmasked_indels.is_empty());
        for p in 11..=16 {
            assert_eq!(
                merged_tie
                    .unmasked_q_bases
                    .iter()
                    .filter(|b| b.r_pos == p)
                    .count(),
                0
            );
        }

        // 4. Discordant overlapping deletions (Deletion(6) Q30 vs Deletion(3) Q32): never emit 2 overlapping deletions
        let m2_disc_del = BamRead {
            qname: "pair_del_del".to_string(),
            contig_idx: 0,
            flag: 0x0001 | 0x0080 | 0x0010,
            mapq: 60,
            left_pos: 1,
            right_pos: 35,
            is_rev: true,
            can_pair_same_contig: true,
            bases: ((1..=11).chain(15..=35))
                .map(|p| make_base_obs(p, b'A', 32, true))
                .collect(),
            indels: vec![IndelObs {
                anchor_pos: 11,
                kind: IndelKind::Deletion(3),
                mean_qual: 32,
                has_fwd: false,
                has_rev: true,
            }],
        };
        let merged_del_del =
            merge_read_pair_observations(&m1_mid_del, Some(&m2_disc_del), &mask, 20);
        assert!(merged_del_del.unmasked_indels.is_empty());
    }

    #[test]
    fn test_deletion_spanning_primer_is_masked() {
        let contig_names = vec!["SEG1".to_string()];
        let mut ref_seqs = BTreeMap::new();
        ref_seqs.insert("SEG1".to_string(), vec![b'A'; 120]);

        // Active reverse primer soft-mask interval at `80..=100`
        let prep: PrimerReport = serde_json::from_value(serde_json::json!({
            "schema_version": "bircon-primers/1",
            "library_structure_inferred": "tiled_amplicon",
            "primer_scheme_inferred": "synthetic",
            "primer_state": "intact_untrimmed",
            "mask_policy": "bed_adopted_intact",
            "z_threshold": 15.0,
            "min_start_fraction": 0.10,
            "footprint_len_k": 21,
            "min_mapq": 20,
            "pretrimmed_suspected": false,
            "scheme_scores": [],
            "mate_overlap": {
                "pairs_evaluated": 0,
                "overlapping_q20_bases": 0,
                "both_interior_mismatch_rate": 0.0,
                "primer_ref_interior_alt": 0,
                "primer_alt_interior_ref": 0,
                "asymmetry_ratio": 0.0
            },
            "n_overlapped_internal_cliffs": 1,
            "n_unoverlapped_dropout_cliffs": 0,
            "n_segment_terminus_cliffs": 0,
            "n_tn5_pairs_suppressed": 0,
            "soft_mask_intervals": [
                {
                    "contig": "SEG1",
                    "start": 80,
                    "end": 100,
                    "strand": "-",
                    "has_overlapping_through_coverage": true,
                    "source": "bed"
                }
            ],
            "reference_mask_bitvectors_hex": {},
            "cliffs": []
        }))
        .unwrap();
        let mask = CompiledSoftMask::from_report(Some(&prep), &contig_names, &ref_seqs);

        // Read terminating inside reverse primer (`right_pos = 100 <= 100 + 3`):
        // - `Deletion(15)` anchored at `70` (anchor 70 is UNMASKED, while deleted span `71..=85` enters `80..=100`!)
        // - `Insertion("GGG")` anchored at `79` (anchor 79 is UNMASKED, while `anchor + 1 = 80` is MASKED!)
        let rd = BamRead {
            qname: "primer_del_rd".to_string(),
            contig_idx: 0,
            flag: 0x0010,
            mapq: 60,
            left_pos: 40,
            right_pos: 100,
            is_rev: true,
            can_pair_same_contig: false,
            bases: ((40..=70).chain(86..=100))
                .map(|p| make_base_obs(p, b'A', 35, true))
                .collect(),
            indels: vec![
                IndelObs {
                    anchor_pos: 70,
                    kind: IndelKind::Deletion(15),
                    mean_qual: 35,
                    has_fwd: false,
                    has_rev: true,
                },
                IndelObs {
                    anchor_pos: 79,
                    kind: IndelKind::Insertion(b"GGG".to_vec()),
                    mean_qual: 35,
                    has_fwd: false,
                    has_rev: true,
                },
            ],
        };

        let merged = merge_read_pair_observations(&rd, None, &mask, 20);
        assert_eq!(merged.raw_indels.len(), 2);
        assert!(
            merged.unmasked_indels.is_empty(),
            "Primer-overlapping Deletion(71..=85) and boundary Insertion(79|80) must be soft-masked!"
        );
    }

    #[test]
    fn test_asymmetric_trans_codon_no_chimera() {
        // 10-codon reference (30 nt); codon 4 at [10, 11, 12] is `CTG` (Leu)
        let ref_seq = b"ATGAAACCCCTGAAAGGGCCCTTTAAACCC";
        let pack = build_custom_pack("PB2", ref_seq, &[("PB2", true, &[(1, 30)])]);

        // 60% Virion 1: `10: C -> T` (`TTG` = Leu, synonymous `PB2:L4=`)
        // 40% Virion 2: `12: G -> T` (`CTT` = Leu, synonymous `PB2:L4=`)
        // Zero fragments carry both `10T` and `12T` (`TTT` = Phe, `PB2:L4F`)!
        let mut seq_v1 = ref_seq.to_vec();
        seq_v1[9] = b'T'; // pos 10
        let mut seq_v2 = ref_seq.to_vec();
        seq_v2[11] = b'T'; // pos 12
        let quals = [35u8; 30];

        let qnames: Vec<String> = (0..100).map(|i| format!("trans_r{}", i)).collect();
        let mut reads = Vec::new();
        for (i, qn) in qnames.iter().enumerate() {
            let is_rev = !i.is_multiple_of(2);
            let flag = if is_rev { 0x0010 } else { 0 };
            let seq = if i < 60 { &seq_v1[..] } else { &seq_v2[..] };
            reads.push(SynthBamRec {
                qname: qn,
                ref_id: 0,
                pos0: 0,
                mapq: 60,
                flag,
                next_ref_id: -1,
                cigar: &[(30, 0)],
                seq,
                quals: &quals,
            });
        }

        let bam_bytes = encode_test_bam(&[("PB2", 30)], &reads);
        let bam_path = write_temp_bam("asym_trans", &bam_bytes);
        let rep =
            call_variants_from_bam(&bam_path, &pack, None, &CallParams::default()).unwrap();
        let _ = std::fs::remove_file(&bam_path);

        assert_eq!(rep.schema_version, "bircon-call/2");
        assert_eq!(rep.variants.len(), 2);
        for v in &rep.variants {
            assert_eq!(v.variant_type, "SNV");
            assert_eq!(
                v.primary_consequence, "PB2:L4=",
                "Trans codon mixture synthesized chimeric non-synonymous consequence {}!",
                v.primary_consequence
            );
        }
        assert_eq!(rep.variants[0].pos, 10);
        assert!((rep.variants[0].alt_freq - 0.60).abs() < 1e-6);
        assert_eq!(rep.variants[1].pos, 12);
        assert!((rep.variants[1].alt_freq - 0.40).abs() < 1e-6);
    }

    #[test]
    fn test_fixed_clade_plus_minor_intra_codon_snv() {
        // Codon 4 at [10, 11, 12] is `CTG` (Leu).
        // 85% of fragments carry fixed clade SNP `10: C -> T` ONLY (`TTG` = Leu, `|M(H)| == 1` -> must emit `"SNV"` at pos 10!).
        // 15% of fragments carry `10: C -> T` + `12: G -> T` in cis (`TTT` = Phe, `|M(H)| == 2` -> must emit `"MNM"` spanning 10..=12!).
        let ref_seq = b"ATGAAACCCCTGAAAGGGCCCTTTAAACCC";
        let pack = build_custom_pack("HA", ref_seq, &[("HA", true, &[(1, 30)])]);

        let mut seq_major = ref_seq.to_vec();
        seq_major[9] = b'T'; // pos 10 only: TTG
        let mut seq_minor_cis = ref_seq.to_vec();
        seq_minor_cis[9] = b'T'; // pos 10: T
        seq_minor_cis[11] = b'T'; // pos 12: T -> TTT (Phe)
        let quals = [35u8; 30];

        let qnames: Vec<String> = (0..100).map(|i| format!("clade_r{}", i)).collect();
        let mut reads = Vec::new();
        for (i, qn) in qnames.iter().enumerate() {
            let seq = if i < 85 {
                &seq_major[..]
            } else {
                &seq_minor_cis[..]
            };
            reads.push(SynthBamRec {
                qname: qn,
                ref_id: 0,
                pos0: 0,
                mapq: 60,
                flag: if !i.is_multiple_of(2) { 0x0010 } else { 0 },
                next_ref_id: -1,
                cigar: &[(30, 0)],
                seq,
                quals: &quals,
            });
        }

        let bam_bytes = encode_test_bam(&[("HA", 30)], &reads);
        let bam_path = write_temp_bam("fixed_plus_minor", &bam_bytes);
        let rep =
            call_variants_from_bam(&bam_path, &pack, None, &CallParams::default()).unwrap();
        let _ = std::fs::remove_file(&bam_path);

        assert_eq!(rep.variants.len(), 2);
        let snv = rep
            .variants
            .iter()
            .find(|v| v.variant_type == "SNV")
            .expect("85% single-base haplotype must be emitted as SNV, not 3-bp MNM");
        assert_eq!(snv.pos, 10);
        assert_eq!(snv.end_pos, 10);
        assert_eq!(snv.ref_allele, "C");
        assert_eq!(snv.alt_allele, "T");
        assert_eq!(snv.alt_depth, 85);
        assert_eq!(snv.primary_consequence, "HA:L4=");

        let mnm = rep
            .variants
            .iter()
            .find(|v| v.variant_type == "MNM")
            .expect("15% cis 2-site haplotype must be emitted as MNM");
        assert_eq!(mnm.pos, 10);
        assert_eq!(mnm.end_pos, 12);
        assert_eq!(mnm.positions, vec![10, 11, 12]);
        assert_eq!(mnm.ref_allele, "CTG");
        assert_eq!(mnm.alt_allele, "TTT");
        assert_eq!(mnm.alt_depth, 15);
        assert_eq!(mnm.primary_consequence, "HA:L4F");
    }

    #[test]
    fn test_overlapping_orf_no_duplicate_emission() {
        // Overlapping +1 frameshifted ORFs on one 36-nt segment:
        // - `PB1`: 1..=36 (codon 3 = [7, 8, 9], codon 4 = [10, 11, 12])
        // - `PB1-F2`: 8..=34 (+1 frame: codon 1 = [8, 9, 10], codon 2 = [11, 12, 13])
        // A cis mutation at `[8, 10]` shares `PB1-F2` codon 1 `[8, 9, 10]` while spanning `PB1` codons 3 & 4!
        let ref_seq = b"ATGAAACATGAAAGGGCCCTTTAAACCCGGGAAATA";
        let pack = build_custom_pack(
            "PB1",
            ref_seq,
            &[
                ("PB1", true, &[(1, 36)]),
                ("PB1-F2", false, &[(8, 34)]),
            ],
        );

        let mut mut_seq = ref_seq.to_vec();
        mut_seq[7] = b'C'; // pos 8: A -> C
        mut_seq[9] = b'C'; // pos 10: G -> C
        let quals = [35u8; 36];

        let qnames: Vec<String> = (0..50).map(|i| format!("ov_r{}", i)).collect();
        let mut reads = Vec::new();
        for (i, qn) in qnames.iter().enumerate() {
            let seq = if i < 25 { &mut_seq[..] } else { &ref_seq[..] };
            reads.push(SynthBamRec {
                qname: qn,
                ref_id: 0,
                pos0: 0,
                mapq: 60,
                flag: if !i.is_multiple_of(2) { 0x0010 } else { 0 },
                next_ref_id: -1,
                cigar: &[(36, 0)],
                seq,
                quals: &quals,
            });
        }

        let bam_bytes = encode_test_bam(&[("PB1", 36)], &reads);
        let bam_path = write_temp_bam("ov_orf", &bam_bytes);
        let rep =
            call_variants_from_bam(&bam_path, &pack, None, &CallParams::default()).unwrap();
        let _ = std::fs::remove_file(&bam_path);

        // Must emit EXACTLY ONE MNM variant across `[8, 9, 10]` (`alt_depth = 25`), annotating BOTH PB1 and PB1-F2!
        assert_eq!(rep.variants.len(), 1);
        let v = &rep.variants[0];
        assert_eq!(v.variant_type, "MNM");
        assert_eq!(v.positions, vec![8, 9, 10]);
        assert_eq!(v.alt_depth, 25);
        assert_eq!(v.depth, 50);
        let prods: BTreeSet<&str> = v.consequences.iter().map(|c| c.product.as_str()).collect();
        assert!(prods.contains("PB1"));
        assert!(prods.contains("PB1-F2"));
    }

    #[test]
    fn test_strand_bias_bb_pval_and_effective_qual() {
        // 1. Disjoint strand 50/50 split with minority-strand odd rounding (`ALT_FWD + ALT_REV == ALT_DP`)
        assert_eq!(split_disjoint_strand_counts([0, 9, 1]), (1, 9));
        assert_eq!(split_disjoint_strand_counts([9, 0, 1]), (9, 1));
        assert_eq!(split_disjoint_strand_counts([4, 6, 4]), (6, 8));

        // 2. End-to-end BAM test verifying:
        //    - Severe forward-only strand bias (`strand_bias_p < 1e-4`) vs balanced strands (`strand_bias_p > 0.5`)
        //    - Probability-space `effective_qual` on mixed Q20 + Q40 reads (~23.0 < arithmetic mean 30.0)
        //    - MNM `[p0, p2]` `effective_qual` evaluated strictly over mutated bases (ignoring Q40 unchanged middle base!)
        //    - `covered_intervals`, `contig_covered_median_depths`, `bb_p_value`, and 23-column `format_call_tsv` header
        let ref_seq = b"ATGAAACCCCTGAAAGGGCCCTTTAAACCCGGGAAA";
        let pack = build_custom_pack("SEG1", ref_seq, &[("SEG1", true, &[(1, 36)])]);

        // Variant 1 at pos 4 (`A -> G`): 20 forward-only reads (half Q20, half Q40), while 80 ref reads are 40 fwd + 40 rev
        // Variant 2 MNM at [10, 12] (`CTG -> TTA`): 20 balanced reads where pos 10 & 12 have Q20 and unchanged pos 11 has Q40!
        let mut seq_sb = ref_seq.to_vec();
        seq_sb[3] = b'G';

        let mut seq_mnm = ref_seq.to_vec();
        seq_mnm[9] = b'T';
        seq_mnm[11] = b'A';
        let mut quals_mnm = [40u8; 36];
        quals_mnm[9] = 20;  // mutated base 10: Q20
        quals_mnm[10] = 40; // UNCHANGED middle base 11: Q40 (must NOT inflate MNM effective_qual!)
        quals_mnm[11] = 20; // mutated base 12: Q20

        let quals_q20 = [20u8; 36];
        let quals_q40 = [40u8; 36];

        let qnames: Vec<String> = (0..100).map(|i| format!("stat_r{}", i)).collect();
        let mut reads = Vec::new();
        for (i, qn) in qnames.iter().enumerate() {
            if i < 20 {
                // Forward-only alt at pos 4 (`flag = 0`, short read `1..=9`), 10 at Q20 + 10 at Q40
                let q = if i < 10 { &quals_q20[..9] } else { &quals_q40[..9] };
                reads.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    cigar: &[(9, 0)],
                    seq: &seq_sb[..9],
                    quals: q,
                });
            } else if i < 40 {
                // Balanced strand MNM at [10, 12]
                reads.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: if !i.is_multiple_of(2) { 0x0010 } else { 0 },
                    next_ref_id: -1,
                    cigar: &[(36, 0)],
                    seq: &seq_mnm,
                    quals: &quals_mnm,
                });
            } else {
                // 60 pure ref reads, balanced 30 fwd + 30 rev
                reads.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: if !i.is_multiple_of(2) { 0x0010 } else { 0 },
                    next_ref_id: -1,
                    cigar: &[(36, 0)],
                    seq: ref_seq,
                    quals: &quals_q40,
                });
            }
        }

        let bam_bytes = encode_test_bam(&[("SEG1", 36)], &reads);
        let bam_path = write_temp_bam("stats_lut", &bam_bytes);
        let rep =
            call_variants_from_bam(&bam_path, &pack, None, &CallParams::default()).unwrap();
        let _ = std::fs::remove_file(&bam_path);

        assert_eq!(rep.covered_intervals.get("SEG1"), Some(&vec![(1, 36)]));
        assert_eq!(rep.contig_covered_median_depths.get("SEG1"), Some(&80));

        let v_sb = rep.variants.iter().find(|v| v.pos == 4).unwrap();
        assert_eq!(v_sb.alt_fwd, 20);
        assert_eq!(v_sb.alt_rev, 0);
        assert_eq!(v_sb.alt_fwd + v_sb.alt_rev, v_sb.alt_depth);
        assert_eq!(v_sb.ref_fwd, 40);
        assert_eq!(v_sb.ref_rev, 40);
        assert!(v_sb.strand_bias_p < 1e-4);
        assert!(v_sb.bb_p_value < 1e-6);
        assert!((v_sb.mean_qual - 30.0).abs() < 1e-6);
        // Probability-space Phred of 50% Q20 (0.01) + 50% Q40 (0.0001) = -10 * log10(0.00505) = 23.0
        assert!((v_sb.effective_qual - 23.0).abs() < 0.15);

        let v_mnm = rep.variants.iter().find(|v| v.pos == 10).unwrap();
        assert_eq!(v_mnm.variant_type, "MNM");
        assert_eq!(v_mnm.alt_fwd, 10);
        assert_eq!(v_mnm.alt_rev, 10);
        assert!(v_mnm.strand_bias_p > 0.5);
        // Mutated bases 10 & 12 are Q20 while unchanged middle base 11 is Q40 -> strictly over mutated bases = 20.0!
        assert!((v_mnm.effective_qual - 20.0).abs() < 1e-6);
        assert!((v_mnm.mean_qual - 20.0).abs() < 1e-6);

        let tsv = format_call_tsv(&rep);
        let first_line = tsv.lines().next().unwrap();
        assert_eq!(
            first_line,
            "REGION\tPOS\tEND_POS\tPOSITIONS\tVARIANT_TYPE\tREF\tALT\tALT_DP\tDP\tRAW_DP\tALT_FREQ\tRAW_ALT_FREQ\tMEAN_QUAL\tEFF_QUAL\tMASKED_EXCLUDED\tALT_FWD\tALT_REV\tREF_FWD\tREF_REV\tSTRAND_P\tBB_PVAL\tPRIMARY_AA\tALL_CONSEQUENCES"
        );
        for row in tsv.lines().skip(1) {
            assert_eq!(row.split('\t').count(), 23);
        }
    }

    #[test]
    fn test_split_codon_depth_guard_partner_override_and_marginal_fallback() {
        // Spliced product (`M2`-style) on 39-nt segment:
        // - `M1`: 1..=39
        // - `M2`: exon1 1..=5 + exon2 34..=37 (2 codons: [1,2,3], split codon 2 = [4, 5, 34], stop [35,36,37])
        // At [4, 5, 34]: ref is `A`, `G`, `T` (`AGT` = Ser).
        // Fixed partner exon1 mutation `4: A -> G` (`96% >= 90%`) + exon2 `34: T -> C` (`AGT -> GGC` = Gly, `M2:S2G`)!
        let ref_seq = b"ATGAGTAAACCCGGGTTTAAACCCGGGTTTAAATAAACC";
        let pack = build_custom_pack(
            "MP",
            ref_seq,
            &[
                ("M1", true, &[(1, 39)]),
                ("M2", true, &[(1, 5), (34, 37)]),
            ],
        );

        let mut exon1_mut = ref_seq[..18].to_vec();
        exon1_mut[3] = b'G'; // pos 4: A -> G
        let exon1_ref = ref_seq[..18].to_vec();

        let mut exon2_mut = ref_seq[21..39].to_vec();
        exon2_mut[12] = b'C'; // pos 34 (0-idx 33 = 21 + 12): T -> C
        let exon2_ref = ref_seq[21..39].to_vec();

        let mut full_both = ref_seq.to_vec();
        full_both[3] = b'G';
        full_both[33] = b'C';

        let q18 = [35u8; 18];
        let q39 = [35u8; 39];

        // Case A: Short reads (`50` on exon1, `50` on exon2) + only `12` co-spanning reads (`12 < 0.5 * 50`):
        // Task P0.4 must skip `SPLIT_CODON_MNM` and emit separate exon SNVs, while `major_consensus_override`
        // (`af(4) = 60/62 >= 0.90`) translates `pos 34` on partner exon2 as `M2:S2G`!
        let qnames_a: Vec<String> = (0..112).map(|i| format!("sp_a{}", i)).collect();
        let mut reads_a = Vec::new();
        for (i, qn) in qnames_a.iter().enumerate() {
            if i < 48 {
                reads_a.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    cigar: &[(18, 0)],
                    seq: &exon1_mut,
                    quals: &q18,
                });
            } else if i < 50 {
                reads_a.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    cigar: &[(18, 0)],
                    seq: &exon1_ref,
                    quals: &q18,
                });
            } else if i < 70 {
                reads_a.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 21,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    cigar: &[(18, 0)],
                    seq: &exon2_mut,
                    quals: &q18,
                });
            } else if i < 100 {
                reads_a.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 21,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    cigar: &[(18, 0)],
                    seq: &exon2_ref,
                    quals: &q18,
                });
            } else {
                reads_a.push(SynthBamRec {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    next_ref_id: -1,
                    cigar: &[(39, 0)],
                    seq: &full_both,
                    quals: &q39,
                });
            }
        }

        let bam_a = encode_test_bam(&[("MP", 39)], &reads_a);
        let path_a = write_temp_bam("split_guard", &bam_a);
        let rep_a =
            call_variants_from_bam(&path_a, &pack, None, &CallParams::default()).unwrap();
        let _ = std::fs::remove_file(&path_a);

        assert!(rep_a
            .variants
            .iter()
            .all(|v| v.variant_type != "SPLIT_CODON_MNM"));
        let v34 = rep_a.variants.iter().find(|v| v.pos == 34).unwrap();
        assert!(v34.consequences.iter().any(|c| c.hgvs_p == "M2:S2G"));

        // Case B: Marginal SNV fallback when a 4% site (pos 10: 4/100 reads) is split 2% + 2% across haplotypes
        let mut s_p10_only = ref_seq.to_vec();
        s_p10_only[9] = b'T'; // pos 10 only (2 reads = 2% < 3%)
        let mut s_p10_p12 = ref_seq.to_vec();
        s_p10_p12[9] = b'T'; // pos 10 + pos 12 (2 reads = 2% < 3%)
        s_p10_p12[11] = b'G';
        let mut s_p12_only = ref_seq.to_vec();
        s_p12_only[11] = b'G'; // pos 12 only (40 reads = 40%)

        let qnames_b: Vec<String> = (0..100).map(|i| format!("fb_b{}", i)).collect();
        let mut reads_b = Vec::new();
        for (i, qn) in qnames_b.iter().enumerate() {
            let seq = if i < 2 {
                &s_p10_only[..]
            } else if i < 4 {
                &s_p10_p12[..]
            } else if i < 44 {
                &s_p12_only[..]
            } else {
                &ref_seq[..]
            };
            reads_b.push(SynthBamRec {
                qname: qn,
                ref_id: 0,
                pos0: 0,
                mapq: 60,
                flag: 0,
                next_ref_id: -1,
                cigar: &[(39, 0)],
                seq,
                quals: &q39,
            });
        }
        let bam_b = encode_test_bam(&[("MP", 39)], &reads_b);
        let path_b = write_temp_bam("marg_fb", &bam_b);
        let rep_b =
            call_variants_from_bam(&path_b, &pack, None, &CallParams::default()).unwrap();
        let _ = std::fs::remove_file(&path_b);

        let fb_v10 = rep_b
            .variants
            .iter()
            .find(|v| v.pos == 10 && v.variant_type == "SNV")
            .expect("4% marginal SNV split into 2% + 2% haplotypes must fall back to marginal SNV!");
        assert_eq!(fb_v10.alt_depth, 4);
        assert_eq!(fb_v10.depth, 100);
    }
}
