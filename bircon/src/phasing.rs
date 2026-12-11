//! Phase 3 — `cis/trans` Mosaic Disambiguation (Design C).
//!
//! Separates `ISOLATE_MOSAIC` (one recombinant virion carrying Lineage A's alleles on one side of a
//! breakpoint and Lineage B's alleles on the other side of the *same* DNA fragments) from
//! `SAMPLE_MIXTURE` (two separate virions co-occurring in the sample, populating the `(A,A)` and
//! `(B,B)` diagonal of the fragment 2x2 contingency table).
//!
//! Reports `INDETERMINATE` as a first-class verdict whenever candidate mixtures/mosaics have zero
//! physically spanning informative position pairs at the library's fragment length.

use serde::{ Deserialize, Serialize };
use std::cmp::Reverse;
use std::collections::{ BTreeMap, HashMap, HashSet };

use crate::demix::SiteObs;
use crate::pack::ContigBarcodeMatrix;
use crate::stats::{ binomial_tail_pvalue, fisher_exact_2x2 };

pub type PairBaseObsMap = BTreeMap<(u32, u32), HashMap<(char, char), u32>>;
pub type LineagePairPhasingOutcome = (
    usize,
    usize,
    Vec<PairPhasingEvidence>,
    Vec<BreakpointInterval>,
);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum CisTransVerdict {
    Clonal,
    SampleMixture,
    IsolateMosaic,
    Indeterminate,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BreakpointInterval {
    pub contig: String,
    pub position: u32,
    pub ci_low: u32,
    pub ci_high: u32,
    pub donor_5prime: String,
    pub donor_3prime: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_fisher: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_mosaic_binomial: Option<f64>,
    pub n11: u32,
    pub n12: u32,
    pub n21: u32,
    pub n22: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairPhasingEvidence {
    pub contig: String,
    pub lineage_a: String,
    pub lineage_b: String,
    pub pos1: u32,
    pub pos2: u32,
    pub base_a1: char,
    pub base_b1: char,
    pub base_a2: char,
    pub base_b2: char,
    pub n11: u32,
    pub n12: u32,
    pub n21: u32,
    pub n22: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_fisher: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_mosaic_binomial: Option<f64>,
    pub log2_odds_ratio: f64,
    pub classification: String, // "TRANS_MIXTURE", "CIS_MOSAIC_AB", "CIS_MOSAIC_BA", "MONOMORPHIC_A", "MONOMORPHIC_B", "UNINFORMATIVE"
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhasingSummary {
    pub verdict: CisTransVerdict,
    pub n_informative_pairs: usize,
    pub n_spanned_divergent_pairs: usize,
    pub n_total_divergent_pairs: usize,
    pub n_trans_mixture_pairs: usize,
    pub n_cis_mosaic_pairs: usize,
    #[serde(default)]
    pub breakpoints: Vec<BreakpointInterval>,
    pub top_pair_evidence: Vec<PairPhasingEvidence>,
}

/// Trans-specific Benjamini-Hochberg FDR step-up filter at `q < 0.01` over `n_spanned` tested pairs.
/// When `n_spanned >= 10`, requires either `>= 2` BH-significant trans pairs or a single overwhelming
/// pair passing `< 0.001 / n_spanned`.
pub(crate) fn bh_fdr_trans_accepted_count(sorted_pvals: &[f64], n_spanned: usize) -> usize {
    if sorted_pvals.is_empty() || n_spanned == 0 {
        return 0;
    }
    let m = n_spanned as f64;
    let mut r_max = 0usize;
    for (idx, &p) in sorted_pvals.iter().enumerate() {
        let rank = idx + 1;
        if p < ((rank as f64) / m) * 0.01 {
            r_max = rank;
        }
    }
    if n_spanned >= 10 && r_max == 1 && sorted_pvals[0] >= 0.001 / m {
        return 0;
    }
    r_max
}

#[derive(Clone)]
struct CisCluster {
    ci_low: u32,
    ci_high: u32,
    five_is_a: bool,
    members: Vec<usize>,
}

fn cluster_cis_intervals(
    evidence: &[PairPhasingEvidence],
    target_class: &str,
    five_is_a: bool,
) -> Vec<CisCluster> {
    let mut idxs: Vec<usize> = evidence
        .iter()
        .enumerate()
        .filter_map(|(i, ev)| (ev.classification == target_class).then_some(i))
        .collect();
    idxs.sort_by_key(|&i| (evidence[i].pos1, evidence[i].pos2));

    let mut clusters: Vec<CisCluster> = Vec::new();
    for idx in idxs {
        let p1 = evidence[idx].pos1;
        let p2 = evidence[idx].pos2;
        if let Some(cur) = clusters.last_mut() {
            let nl = cur.ci_low.max(p1);
            let nh = cur.ci_high.min(p2);
            if nl < nh {
                cur.ci_low = nl;
                cur.ci_high = nh;
                cur.members.push(idx);
                continue;
            }
        }
        clusters.push(CisCluster {
            ci_low: p1,
            ci_high: p2,
            five_is_a,
            members: vec![idx],
        });
    }
    clusters
}

fn select_upstream_flank(
    site_vec: &[(u32, u32, u32)],
    bp_low: u32,
    prev_bound: Option<u32>,
    min_flank_sites: usize,
) -> &[(u32, u32, u32)] {
    let start_idx = match prev_bound {
        Some(pb) => site_vec.partition_point(|&(p, _, _)| p < pb),
        None => 0,
    };
    let end_idx = site_vec.partition_point(|&(p, _, _)| p <= bp_low);
    if start_idx >= end_idx {
        return &[];
    }
    let avail = &site_vec[start_idx..end_idx];
    let win_low = bp_low.saturating_sub(3000);
    let win_start = avail.partition_point(|&(p, _, _)| p < win_low);
    let within_3kb = &avail[win_start..];
    if within_3kb.len() >= min_flank_sites {
        let take_n = within_3kb.len().min(6);
        &within_3kb[(within_3kb.len() - take_n)..]
    } else if avail.len() >= min_flank_sites {
        &avail[(avail.len() - min_flank_sites)..]
    } else {
        avail
    }
}

fn select_downstream_flank(
    site_vec: &[(u32, u32, u32)],
    bp_high: u32,
    next_bound: Option<u32>,
    min_flank_sites: usize,
) -> &[(u32, u32, u32)] {
    let start_idx = site_vec.partition_point(|&(p, _, _)| p < bp_high);
    let end_idx = match next_bound {
        Some(nb) => site_vec.partition_point(|&(p, _, _)| p <= nb),
        None => site_vec.len(),
    };
    if start_idx >= end_idx {
        return &[];
    }
    let avail = &site_vec[start_idx..end_idx];
    let win_high = bp_high.saturating_add(3000);
    let win_end = avail.partition_point(|&(p, _, _)| p <= win_high);
    let within_3kb = &avail[..win_end];
    if within_3kb.len() >= min_flank_sites {
        let take_n = within_3kb.len().min(6);
        &within_3kb[..take_n]
    } else if avail.len() >= min_flank_sites {
        &avail[..min_flank_sites]
    } else {
        avail
    }
}

fn flank_donor_fraction(flank: &[(u32, u32, u32)], want_a: bool) -> Option<f64> {
    let mut num = 0u64;
    let mut den = 0u64;
    for &(_, ca, cb) in flank {
        let t = (ca + cb) as u64;
        if t == 0 {
            continue;
        }
        den += t;
        num += if want_a { ca as u64 } else { cb as u64 };
    }
    if den == 0 {
        None
    } else {
        Some((num as f64) / (den as f64))
    }
}

/// Build expected base `A/C/G/T` at every diagnostic position for lineage `l_idx` on `matrix`.
pub fn build_lineage_base_map(matrix: &ContigBarcodeMatrix, l_idx: usize) -> BTreeMap<u32, char> {
    let mut map = BTreeMap::new();
    for s in &matrix.sites {
        map.entry(s.pos).or_insert(s.ref_base);
    }
    for s in &matrix.sites {
        if s.lineage_indices.binary_search(&l_idx).is_ok() {
            map.insert(s.pos, s.alt_base);
        }
    }
    map
}

/// Evaluate `2x2` fragment co-occurrence tables between two candidate lineages `(l_a, l_b)`
/// given raw pair base co-occurrences `(pos1, pos2) -> [(b1, b2) -> count]` and optional single-site
/// molecule counts `site_obs`.
pub fn evaluate_lineage_pair_phasing(
    matrix: &ContigBarcodeMatrix,
    l_a: usize,
    l_b: usize,
    pair_base_obs: &PairBaseObsMap,
    site_obs: Option<&[SiteObs]>,
    min_pair_depth: u32,
) -> LineagePairPhasingOutcome {
    let map_a = build_lineage_base_map(matrix, l_a);
    let map_b = build_lineage_base_map(matrix, l_b);
    let name_a = &matrix.lineages[l_a].id;
    let name_b = &matrix.lineages[l_b].id;

    let div_sites: Vec<(u32, char, char)> = map_a
        .iter()
        .filter_map(|(&pos, &ba)| {
            let bb = *map_b.get(&pos)?;
            (ba != bb).then_some((pos, ba, bb))
        })
        .collect();

    let n_div = div_sites.len();
    let n_total_div_pairs = n_div.saturating_mul(n_div.saturating_sub(1)) / 2;
    let mut n_spanned = 0usize;
    let mut evidence = Vec::new();

    // Populate single-site molecule counts `(count_A, count_B)` from `site_obs` when provided
    // so flanking validation observes unspanned divergent markers without pair-degree double counting.
    let mut site_a_counts: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
    if let Some(sobs) = site_obs {
        let mut by_pos: HashMap<u32, Vec<&SiteObs>> = HashMap::new();
        for s in sobs {
            by_pos.entry(s.pos).or_default().push(s);
        }
        for &(pos, ba, bb) in &div_sites {
            if let Some(rows) = by_pos.get(&pos) {
                let dp = rows.iter().map(|r| r.depth).max().unwrap_or(0);
                if dp == 0 {
                    continue;
                }
                let ref_b = rows[0].ref_base;
                let sum_alts = rows
                    .iter()
                    .fold(0u32, |acc, r| acc.saturating_add(r.alt_count));
                let ref_cnt = dp.saturating_sub(sum_alts);
                let ca = if ba == ref_b {
                    ref_cnt
                } else {
                    rows.iter()
                        .find(|r| r.alt_base == ba)
                        .map_or(0, |r| r.alt_count)
                };
                let cb = if bb == ref_b {
                    ref_cnt
                } else {
                    rows.iter()
                        .find(|r| r.alt_base == bb)
                        .map_or(0, |r| r.alt_count)
                };
                if ca + cb > 0 {
                    site_a_counts.insert(pos, (ca, cb));
                }
            }
        }
    }

    let mut pair_site_counts: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
    let mut trans_candidates: Vec<(usize, f64, &'static str)> = Vec::new();

    for (i, &(p1, a1, b1)) in div_sites.iter().enumerate() {
        for &(p2, a2, b2) in &div_sites[(i + 1)..] {
            let Some(obs_map) = pair_base_obs.get(&(p1, p2)) else {
                continue;
            };
            let n11 = obs_map.get(&(a1, a2)).copied().unwrap_or(0);
            let n12 = obs_map.get(&(a1, b2)).copied().unwrap_or(0);
            let n21 = obs_map.get(&(b1, a2)).copied().unwrap_or(0);
            let n22 = obs_map.get(&(b1, b2)).copied().unwrap_or(0);
            let tot = n11 + n12 + n21 + n22;
            if tot < min_pair_depth {
                continue;
            }
            n_spanned += 1;

            let e1 = pair_site_counts.entry(p1).or_insert((0, 0));
            e1.0 += n11 + n12;
            e1.1 += n21 + n22;
            let e2 = pair_site_counts.entry(p2).or_insert((0, 0));
            e2.0 += n11 + n21;
            e2.1 += n12 + n22;

            let (p_fish_raw, lor) = fisher_exact_2x2(n11, n12, n21, n22);
            // Fisher's exact 2x2 hypergeometric test has non-trivial support when all four row/col marginals >= 4
            let sufficient_marginals_2x2 =
                (n11 + n12) >= 4 && (n21 + n22) >= 4 && (n11 + n21) >= 4 && (n12 + n22) >= 4;
            let p_fish_opt = if sufficient_marginals_2x2 {
                Some((p_fish_raw * 1e12).round() / 1e12)
            } else {
                None
            };

            let p_mos_ab = binomial_tail_pvalue(n12, tot, 0.01);
            let p_mos_ba = binomial_tail_pvalue(n21, tot, 0.01);

            let mono_fallback = if ((n11 as f64) / (tot as f64)) >= 0.90 {
                "MONOMORPHIC_A"
            } else if ((n22 as f64) / (tot as f64)) >= 0.90 {
                "MONOMORPHIC_B"
            } else {
                "UNINFORMATIVE"
            };

            let (class, p_mosaic_opt) = if sufficient_marginals_2x2
                && p_fish_raw < 0.01
                && lor > 0.0
                && n11 >= 3
                && n22 >= 3
                && (n11 as f64) >= 0.02 * (tot as f64)
                && (n22 as f64) >= 0.02 * (tot as f64)
            {
                ("TRANS_MIXTURE", None)
            } else if sufficient_marginals_2x2 && p_fish_raw < 0.01 && lor < 0.0 {
                if n12 >= min_pair_depth && n12 >= 4 * n21.max(1) {
                    ("CIS_MOSAIC_AB", Some(p_mos_ab))
                } else if n21 >= min_pair_depth && n21 >= 4 * n12.max(1) {
                    ("CIS_MOSAIC_BA", Some(p_mos_ba))
                } else {
                    ("TRANS_MIXTURE", None)
                }
            } else if !sufficient_marginals_2x2
                && n12 >= min_pair_depth
                && n12 >= 4 * n21.max(1)
                && p_mos_ab < 1e-5
                && (lor < -1.0 || n11 <= 1 || n22 <= 1)
            {
                ("CIS_MOSAIC_AB", Some(p_mos_ab))
            } else if !sufficient_marginals_2x2
                && n21 >= min_pair_depth
                && n21 >= 4 * n12.max(1)
                && p_mos_ba < 1e-5
                && (lor < -1.0 || n11 <= 1 || n22 <= 1)
            {
                ("CIS_MOSAIC_BA", Some(p_mos_ba))
            } else {
                (mono_fallback, None)
            };

            let ev_idx = evidence.len();
            if class == "TRANS_MIXTURE" {
                trans_candidates.push((ev_idx, p_fish_raw, mono_fallback));
            }
            evidence.push(PairPhasingEvidence {
                contig: matrix.contig.clone(),
                lineage_a: name_a.clone(),
                lineage_b: name_b.clone(),
                pos1: p1,
                pos2: p2,
                base_a1: a1,
                base_b1: b1,
                base_a2: a2,
                base_b2: b2,
                n11,
                n12,
                n21,
                n22,
                p_fisher: p_fish_opt,
                p_mosaic_binomial: p_mosaic_opt,
                log2_odds_ratio: (lor * 1000.0).round() / 1000.0,
                classification: class.to_string(),
            });
        }
    }

    for (pos, counts) in pair_site_counts {
        site_a_counts.entry(pos).or_insert(counts);
    }

    // Apply trans-specific BH-FDR `q < 0.01` over `n_spanned` tested pairs.
    if !trans_candidates.is_empty() {
        trans_candidates.sort_by(|a, b| {
            a.1.partial_cmp(&b.1)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.0.cmp(&b.0))
        });
        let pvals: Vec<f64> = trans_candidates.iter().map(|x| x.1).collect();
        let n_acc = bh_fdr_trans_accepted_count(&pvals, n_spanned);
        for &(ev_idx, _, fallback) in &trans_candidates[n_acc..] {
            evidence[ev_idx].classification = fallback.to_string();
        }
    }

    let has_trans = evidence.iter().any(|e| e.classification == "TRANS_MIXTURE");

    // Cluster `CIS_MOSAIC_AB` and `CIS_MOSAIC_BA` independently by interval intersection, then
    // validate local `+-3,000 nt` / 6-site flanks truncated at neighboring transitions.
    let mut active_clusters = cluster_cis_intervals(&evidence, "CIS_MOSAIC_AB", true);
    active_clusters.extend(cluster_cis_intervals(&evidence, "CIS_MOSAIC_BA", false));
    active_clusters.sort_by_key(|c| (c.ci_low, c.ci_high));

    let min_flank_sites = if n_div >= 4 { 2usize } else { 1usize };
    let site_vec: Vec<(u32, u32, u32)> = site_a_counts
        .into_iter()
        .filter_map(|(pos, (ca, cb))| (ca + cb > 0).then_some((pos, ca, cb)))
        .collect();

    // Pass A: prune clusters failing local donor block concordance (< 0.65) before checking neighbor-truncated site counts.
    loop {
        let mut next_clusters = Vec::with_capacity(active_clusters.len());
        for (k, cl) in active_clusters.iter().enumerate() {
            let prev_b = (k > 0).then(|| active_clusters[k - 1].ci_high);
            let next_b = (k + 1 < active_clusters.len()).then(|| active_clusters[k + 1].ci_low);
            let up = select_upstream_flank(&site_vec, cl.ci_low, prev_b, min_flank_sites);
            let dn = select_downstream_flank(&site_vec, cl.ci_high, next_b, min_flank_sites);
            let up_ok = flank_donor_fraction(up, cl.five_is_a).is_none_or(|f| f >= 0.65);
            let dn_ok = flank_donor_fraction(dn, !cl.five_is_a).is_none_or(|f| f >= 0.65);
            if up_ok && dn_ok {
                next_clusters.push(cl.clone());
            }
        }
        if next_clusters.len() == active_clusters.len() {
            break;
        }
        active_clusters = next_clusters;
    }

    // Pass B: enforce full local flank support (`>= min_flank_sites` and `>= 0.65` concordance on both sides).
    loop {
        let mut next_clusters = Vec::with_capacity(active_clusters.len());
        for (k, cl) in active_clusters.iter().enumerate() {
            let prev_b = (k > 0).then(|| active_clusters[k - 1].ci_high);
            let next_b = (k + 1 < active_clusters.len()).then(|| active_clusters[k + 1].ci_low);
            let up = select_upstream_flank(&site_vec, cl.ci_low, prev_b, min_flank_sites);
            let dn = select_downstream_flank(&site_vec, cl.ci_high, next_b, min_flank_sites);
            let up_ok = up.len() >= min_flank_sites
                && flank_donor_fraction(up, cl.five_is_a).is_some_and(|f| f >= 0.65);
            let dn_ok = dn.len() >= min_flank_sites
                && flank_donor_fraction(dn, !cl.five_is_a).is_some_and(|f| f >= 0.65);
            if up_ok && dn_ok {
                next_clusters.push(cl.clone());
            }
        }
        if next_clusters.len() == active_clusters.len() {
            break;
        }
        active_clusters = next_clusters;
    }

    // Downgrade ONLY rejected clusters' evidence entries.
    let accepted_ev_idxs: HashSet<usize> = active_clusters
        .iter()
        .flat_map(|cl| cl.members.iter().copied())
        .collect();
    for (idx, ev) in evidence.iter_mut().enumerate() {
        if ev.classification.starts_with("CIS_MOSAIC") && !accepted_ev_idxs.contains(&idx) {
            ev.classification = "UNINFORMATIVE".to_string();
        }
    }

    let breakpoints = if !has_trans && !active_clusters.is_empty() {
        active_clusters
            .into_iter()
            .map(|cl| {
                let best_idx = *cl
                    .members
                    .iter()
                    .min_by_key(|&&idx| {
                        let e = &evidence[idx];
                        (
                            e.pos2.saturating_sub(e.pos1),
                            Reverse(e.n11 + e.n12 + e.n21 + e.n22),
                        )
                    })
                    .unwrap();
                let best = &evidence[best_idx];
                let (donor_5prime, donor_3prime) = if cl.five_is_a {
                    (name_a.clone(), name_b.clone())
                } else {
                    (name_b.clone(), name_a.clone())
                };
                BreakpointInterval {
                    contig: matrix.contig.clone(),
                    position: cl.ci_low.midpoint(cl.ci_high),
                    ci_low: cl.ci_low,
                    ci_high: cl.ci_high,
                    donor_5prime,
                    donor_3prime,
                    p_fisher: best.p_fisher,
                    p_mosaic_binomial: best.p_mosaic_binomial,
                    n11: best.n11,
                    n12: best.n12,
                    n21: best.n21,
                    n22: best.n22,
                }
            })
            .collect()
    } else {
        Vec::new()
    };

    (n_total_div_pairs, n_spanned, evidence, breakpoints)
}

/// Aggregate multi-lineage phasing evidence into a run/segment `PhasingSummary`.
pub fn summarize_phasing(
    matrix: &ContigBarcodeMatrix,
    candidate_lineages: &[usize],
    has_multiple_components_or_novel: bool,
    pair_base_obs: Option<&PairBaseObsMap>,
    site_obs: Option<&[SiteObs]>,
    min_pair_depth: u32,
    forbid_intra_segment_recomb: bool,
) -> PhasingSummary {
    let Some(obs) = pair_base_obs else {
        let verdict = if !has_multiple_components_or_novel && candidate_lineages.len() <= 1 {
            CisTransVerdict::Clonal
        } else {
            CisTransVerdict::Indeterminate
        };
        return PhasingSummary {
            verdict,
            n_informative_pairs: 0,
            n_spanned_divergent_pairs: 0,
            n_total_divergent_pairs: 0,
            n_trans_mixture_pairs: 0,
            n_cis_mosaic_pairs: 0,
            breakpoints: Vec::new(),
            top_pair_evidence: Vec::new(),
        };
    };

    let mut pairs_to_test: Vec<(usize, usize)> = Vec::new();
    for (i, &la) in candidate_lineages.iter().enumerate() {
        for &lb in &candidate_lineages[(i + 1)..] {
            pairs_to_test.push((la, lb));
        }
    }

    let mut tot_div = 0usize;
    let mut tot_spanned = 0usize;
    let mut all_ev: Vec<PairPhasingEvidence> = Vec::new();
    let mut best_bps: Vec<BreakpointInterval> = Vec::new();
    let mut best_bp_score: Option<(usize, u64, usize, Reverse<u64>)> = None;

    for (la, lb) in pairs_to_test {
        let (nd, ns, ev, bps) =
            evaluate_lineage_pair_phasing(matrix, la, lb, obs, site_obs, min_pair_depth);
        tot_div += nd;
        tot_spanned += ns;
        if !bps.is_empty() {
            let n_cis_pair = ev
                .iter()
                .filter(|e| e.classification.starts_with("CIS_MOSAIC"))
                .count();
            let chimeric_frags: u64 = ev
                .iter()
                .filter(|e| e.classification.starts_with("CIS_MOSAIC"))
                .map(|e| {
                    if e.classification == "CIS_MOSAIC_AB" {
                        e.n12 as u64
                    } else {
                        e.n21 as u64
                    }
                })
                .sum();
            let width_sum: u64 = bps
                .iter()
                .map(|b| b.ci_high.saturating_sub(b.ci_low) as u64)
                .sum();
            let score = (n_cis_pair, chimeric_frags, bps.len(), Reverse(width_sum));
            if best_bp_score.is_none_or(|prev| score > prev) {
                best_bp_score = Some(score);
                best_bps = bps;
            }
        }
        all_ev.extend(ev);
    }

    let n_trans = all_ev
        .iter()
        .filter(|e| e.classification == "TRANS_MIXTURE")
        .count();
    let n_cis = all_ev
        .iter()
        .filter(|e| e.classification.starts_with("CIS_MOSAIC"))
        .count();
    let n_informative = n_trans + n_cis;

    let verdict = if n_trans > 0 {
        CisTransVerdict::SampleMixture
    } else if n_cis > 0 && !forbid_intra_segment_recomb {
        CisTransVerdict::IsolateMosaic
    } else if !has_multiple_components_or_novel {
        CisTransVerdict::Clonal
    } else {
        CisTransVerdict::Indeterminate
    };

    // Keep top 25 most informative spanned pairs sorted by informative status, p-value, then depth
    all_ev.sort_by(|a, b| {
        let a_inf =
            a.classification == "TRANS_MIXTURE" || a.classification.starts_with("CIS_MOSAIC");
        let b_inf =
            b.classification == "TRANS_MIXTURE" || b.classification.starts_with("CIS_MOSAIC");
        let pa = a.p_fisher.or(a.p_mosaic_binomial).unwrap_or(1.0);
        let pb = b.p_fisher.or(b.p_mosaic_binomial).unwrap_or(1.0);
        b_inf
            .cmp(&a_inf)
            .then_with(|| pa.partial_cmp(&pb).unwrap_or(std::cmp::Ordering::Equal))
            .then_with(|| {
                let tb = b.n11 + b.n12 + b.n21 + b.n22;
                let ta = a.n11 + a.n12 + a.n21 + a.n22;
                tb.cmp(&ta)
            })
    });
    all_ev.truncate(25);

    PhasingSummary {
        verdict,
        n_informative_pairs: n_informative,
        n_spanned_divergent_pairs: tot_spanned,
        n_total_divergent_pairs: tot_div,
        n_trans_mixture_pairs: n_trans,
        n_cis_mosaic_pairs: n_cis,
        breakpoints: if verdict == CisTransVerdict::IsolateMosaic {
            best_bps
        } else {
            Vec::new()
        },
        top_pair_evidence: all_ev,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{ DiagnosticAlleleRow, LineageEntry };

    #[test]
    fn test_mosaic_vs_mixture_separation() {
        let matrix = ContigBarcodeMatrix {
            contig: "NC_045512.2".to_string(),
            length: 29903,
            coding_start: 266,
            coding_end: 29674,
            total_lineages_searched: 2,
            invariant_coding_sites: 29000,
            lineages: vec![
                LineageEntry {
                    id: "BA.1".to_string(),
                    category: "Parental_Trunk".to_string(),
                    eggman_crosswalk: Some("BA.1".to_string()),
                    member_profiles: vec!["BA.1".to_string()],
                    n_defining_alleles: 2,
                },
                LineageEntry {
                    id: "BA.2".to_string(),
                    category: "Parental_Trunk".to_string(),
                    eggman_crosswalk: Some("BA.2".to_string()),
                    member_profiles: vec!["BA.2".to_string()],
                    n_defining_alleles: 2,
                },
            ],
            sites: vec![
                DiagnosticAlleleRow {
                    pos: 22600,
                    ref_base: 'A',
                    alt_base: 'G',
                    lineage_indices: vec![0], // BA.1 = G, BA.2 = A
                },
                DiagnosticAlleleRow {
                    pos: 22750,
                    ref_base: 'C',
                    alt_base: 'T',
                    lineage_indices: vec![1], // BA.1 = C, BA.2 = T
                },
            ],
        };

        // Case 1: 50:50 Co-infection -> 30 fragments (G, C) [BA.1] and 30 fragments (A, T) [BA.2]
        let mut mix_obs: PairBaseObsMap = BTreeMap::new();
        mix_obs.insert(
            (22600, 22750),
            HashMap::from([(('G', 'C'), 30), (('A', 'T'), 30)]),
        );
        let res_mix = summarize_phasing(&matrix, &[0, 1], true, Some(&mix_obs), None, 5, false);
        assert_eq!(res_mix.verdict, CisTransVerdict::SampleMixture);
        assert_eq!(res_mix.n_trans_mixture_pairs, 1);
        assert!(res_mix.breakpoints.is_empty());

        // Case 2: Clonal Recombinant BA.1 -> BA.2 across 22600..22750 -> 60 fragments (G, T)!
        let mut rec_obs: PairBaseObsMap = BTreeMap::new();
        rec_obs.insert((22600, 22750), HashMap::from([(('G', 'T'), 60)]));
        let res_rec = summarize_phasing(&matrix, &[0, 1], true, Some(&rec_obs), None, 5, false);
        assert_eq!(res_rec.verdict, CisTransVerdict::IsolateMosaic);
        assert_eq!(res_rec.n_cis_mosaic_pairs, 1);
        assert_eq!(res_rec.breakpoints.len(), 1);
        let bp = &res_rec.breakpoints[0];
        assert_eq!((bp.ci_low, bp.ci_high), (22600, 22750));

        // Case 3a: Clonal recombinant with error/contaminating fragments in all 4 cells (`n21 = 1 > 0`!)
        let mut noisy_rec_obs: PairBaseObsMap = BTreeMap::new();
        noisy_rec_obs.insert(
            (22600, 22750),
            HashMap::from([(('G', 'C'), 2), (('G', 'T'), 44), (('A', 'C'), 1), (('A', 'T'), 3)]),
        );
        let res_noisy =
            summarize_phasing(&matrix, &[0, 1], true, Some(&noisy_rec_obs), None, 5, false);
        assert_eq!(res_noisy.verdict, CisTransVerdict::IsolateMosaic);
        let bp_noisy = &res_noisy.breakpoints[0];
        assert!(bp_noisy.p_fisher.is_none());
        assert!(bp_noisy.p_mosaic_binomial.unwrap() < 1e-5);

        // Case 3b: Polymorphic 2x2 recombinant with minor contaminating BA reads (`[[1, 44], [8, 1]]`, all 4 marginals >= 4)
        let mut poly_rec_obs: PairBaseObsMap = BTreeMap::new();
        poly_rec_obs.insert(
            (22600, 22750),
            HashMap::from([(('G', 'C'), 1), (('G', 'T'), 44), (('A', 'C'), 8), (('A', 'T'), 1)]),
        );
        let res_poly =
            summarize_phasing(&matrix, &[0, 1], true, Some(&poly_rec_obs), None, 5, false);
        assert_eq!(res_poly.verdict, CisTransVerdict::IsolateMosaic);
        let bp_poly = &res_poly.breakpoints[0];
        assert!(bp_poly.p_fisher.unwrap() < 0.01);

        // Case 4: Zero spanning fragments across divergent pair -> INDETERMINATE!
        let empty_obs: PairBaseObsMap = BTreeMap::new();
        let res_ind = summarize_phasing(&matrix, &[0, 1], true, Some(&empty_obs), None, 5, false);
        assert_eq!(res_ind.verdict, CisTransVerdict::Indeterminate);
    }

    #[test]
    fn test_two_breakpoint_spike_swap_mosaic() {
        use crate::demix::{ demix_from_observations, DemixParams };
        use crate::pack::{ BarcodeSidecar, SidecarProvenance };

        // Catalog with 4 lineages:
        // 0: XBB.1.5 (backbone A)
        // 1: XBB.1.16 (close backbone cousin A' sharing almost all ORF1ab + 3' alleles with XBB.1.5)
        // 2: BA.2.86 (internal Spike donor B in an A -> B -> A Spike swap: 21500..25400)
        // 3: B.1.617.2 (unrelated outgroup)
        let a_backbone_sites: &[u32] = &[
            3000, 5200, 5320, 8100, 11500, 14200, 17500, 20400, 21400, 21450, // 5' A block
            25480, 25540, 26500, 27400, 28300, 28380, // 3' A block
        ];
        let a_only_spike_sites: &[u32] = &[22200, 23600]; // A carries alt in Spike, B has ref
        let b_spike_sites: &[u32] = &[21600, 21660, 22800, 24100, 25260, 25320]; // B carries alt in Spike
        let b_non_spike_sites: &[u32] = &[4100, 9600, 15800, 19800, 26900, 28900]; // B carries alt outside Spike (absent in recombinant)

        let mut sites = Vec::new();
        let mut site_obs = Vec::new();

        // Add backbone sites carried by XBB.1.5 (0) and XBB.1.16 (1)
        for &pos in a_backbone_sites {
            let lins = if pos == 8100 || pos == 21450 {
                vec![0]
            } else {
                vec![0, 1]
            };
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                lineage_indices: lins.clone(),
            });
            // Simulate a single-site homoplasy drop at 5320? No, keep 5320 = A, and add one explicit
            // convergent homoplasy site at 5260 below to verify rejected-cluster isolation!
            site_obs.push(SiteObs {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                alt_count: 198,
                depth: 200,
                raw_depth: 200,
                lineage_indices: lins,
            });
        }
        // Single-site homoplasy at 5260 (B carries T, sample happens to have T at 5260 flanked by A at 5200 and 5320)
        sites.push(DiagnosticAlleleRow {
            pos: 5260,
            ref_base: 'C',
            alt_base: 'T',
            lineage_indices: vec![2],
        });
        site_obs.push(SiteObs {
            pos: 5260,
            ref_base: 'C',
            alt_base: 'T',
            alt_count: 196,
            depth: 200,
            raw_depth: 200,
            lineage_indices: vec![2],
        });

        for &pos in a_only_spike_sites {
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'C',
                alt_base: 'T',
                lineage_indices: vec![0, 1],
            });
            // Swapped out for Spike donor B (ref 'C')!
            site_obs.push(SiteObs {
                pos,
                ref_base: 'C',
                alt_base: 'T',
                alt_count: 1,
                depth: 200,
                raw_depth: 200,
                lineage_indices: vec![0, 1],
            });
        }

        for &pos in b_spike_sites {
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                lineage_indices: vec![2],
            });
            // Present at ~100% in the swapped Spike block!
            site_obs.push(SiteObs {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                alt_count: 197,
                depth: 200,
                raw_depth: 200,
                lineage_indices: vec![2],
            });
        }

        for &pos in b_non_spike_sites {
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'G',
                alt_base: 'T',
                lineage_indices: vec![2],
            });
            site_obs.push(SiteObs {
                pos,
                ref_base: 'G',
                alt_base: 'T',
                alt_count: 0,
                depth: 200,
                raw_depth: 200,
                lineage_indices: vec![2],
            });
        }

        // Unrelated outgroup sites
        for pos in [6500u32, 12500, 23000, 27800] {
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'T',
                alt_base: 'C',
                lineage_indices: vec![3],
            });
            site_obs.push(SiteObs {
                pos,
                ref_base: 'T',
                alt_base: 'C',
                alt_count: 0,
                depth: 200,
                raw_depth: 200,
                lineage_indices: vec![3],
            });
        }

        sites.sort_by_key(|s| s.pos);
        site_obs.sort_by_key(|s| s.pos);

        let matrix = ContigBarcodeMatrix {
            contig: "NC_045512.2".to_string(),
            length: 29903,
            coding_start: 266,
            coding_end: 29674,
            total_lineages_searched: 4,
            invariant_coding_sites: 29000,
            lineages: vec![
                LineageEntry {
                    id: "XBB.1.5".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: Some("XBB.1.5".to_string()),
                    member_profiles: vec!["XBB.1.5".to_string()],
                    n_defining_alleles: 18,
                },
                LineageEntry {
                    id: "XBB.1.16".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: Some("XBB.1.16".to_string()),
                    member_profiles: vec!["XBB.1.16".to_string()],
                    n_defining_alleles: 17,
                },
                LineageEntry {
                    id: "BA.2.86".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: Some("BA.2.86".to_string()),
                    member_profiles: vec!["BA.2.86".to_string()],
                    n_defining_alleles: 13,
                },
                LineageEntry {
                    id: "B.1.617.2".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: Some("B.1.617.2".to_string()),
                    member_profiles: vec!["B.1.617.2".to_string()],
                    n_defining_alleles: 4,
                },
            ],
            sites,
        };

        let mut pair_obs: PairBaseObsMap = BTreeMap::new();
        // Spurious single-site homoplasy pairs around 5260: (5200=G[A], 5260=T[B]) and (5260=T[B], 5320=G[A])
        pair_obs.insert((5200, 5260), HashMap::from([(('G', 'T'), 55)]));
        pair_obs.insert((5260, 5320), HashMap::from([(('T', 'G'), 55)]));
        pair_obs.insert((5200, 5320), HashMap::from([(('G', 'G'), 60)]));

        // Monomorphic A pairs + 1 borderline noisy pair (p_fish ~ 0.004, which must be suppressed by BH-FDR across n_spanned >= 10!)
        pair_obs.insert((21400, 21450), HashMap::from([(('G', 'G'), 70)]));
        pair_obs.insert((21600, 21660), HashMap::from([(('G', 'G'), 68)]));
        pair_obs.insert((25260, 25320), HashMap::from([(('G', 'G'), 66)]));
        pair_obs.insert((25480, 25540), HashMap::from([(('G', 'G'), 72)]));
        // Noisy pair at (28300, 28380): [[94, 2], [2, 3]] -> raw Fisher p ~ 0.00055, fails single-pair 0.001 / n_spanned when n_spanned >= 10!
        pair_obs.insert(
            (28300, 28380),
            HashMap::from([(('G', 'G'), 94), (('G', 'A'), 2), (('A', 'G'), 2), (('A', 'A'), 3)]),
        );

        // Breakpoint 1 (`XBB.1.5 -> BA.2.86` across 21450..21600): two overlapping spanning intervals
        pair_obs.insert((21400, 21600), HashMap::from([(('G', 'G'), 42)]));
        pair_obs.insert((21450, 21660), HashMap::from([(('G', 'G'), 38)]));
        pair_obs.insert((21450, 21600), HashMap::from([(('G', 'G'), 64)]));

        // Breakpoint 2 (`BA.2.86 -> XBB.1.5` across 25320..25480): two overlapping spanning intervals
        pair_obs.insert((25260, 25480), HashMap::from([(('G', 'G'), 40)]));
        pair_obs.insert((25320, 25480), HashMap::from([(('G', 'G'), 62)]));

        let sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "eggman_coarse".to_string(),
            pathogen_name: "sars_cov2_wuhan".to_string(),
            is_segmented: false,
            forbid_intra_segment_recomb: false,
            provenance: SidecarProvenance {
                profile_pack: "sars_cov2_wuhan".to_string(),
                pack_version: "2026.11".to_string(),
                snapshot_date: "2026-11-16".to_string(),
                designation_release: None,
                usher_tree_date: None,
                input_sha256: BTreeMap::new(),
                matrix_sha256: "abcdef01".to_string(),
            },
            contigs: vec![matrix.clone()],
            constellations: Vec::new(),
        };

        let obs_map = BTreeMap::from([("NC_045512.2".to_string(), site_obs.clone())]);
        let p_map = BTreeMap::from([("NC_045512.2".to_string(), pair_obs)]);

        let res = demix_from_observations(
            "spike_swap_aba",
            &sidecar,
            &obs_map,
            Some(&p_map),
            0.005,
            "artic_v4.1",
            "tiled_amplicon",
            "bed_adopted_intact",
            false,
            &DemixParams::default(),
        )
        .unwrap();

        assert_eq!(res.schema_version, "bircon-sample-mixture/2");
        assert_eq!(res.verdict, CisTransVerdict::IsolateMosaic);
        assert_eq!(res.breakpoints.len(), 2, "Expected 2 Spike-swap breakpoints, got {:?}", res.breakpoints);

        let bp1 = &res.breakpoints[0];
        assert_eq!((bp1.ci_low, bp1.ci_high), (21450, 21600));
        assert_eq!(bp1.donor_5prime, "XBB.1.5");
        assert_eq!(bp1.donor_3prime, "BA.2.86");

        let bp2 = &res.breakpoints[1];
        assert_eq!((bp2.ci_low, bp2.ci_high), (25320, 25480));
        assert_eq!(bp2.donor_5prime, "BA.2.86");
        assert_eq!(bp2.donor_3prime, "XBB.1.5");

        // Verify the rejected single-site homoplasy pairs at 5260 were downgraded to UNINFORMATIVE
        let (_, _, direct_ev, direct_bps) =
            evaluate_lineage_pair_phasing(&matrix, 0, 2, &p_map["NC_045512.2"], Some(&site_obs), 5);
        assert_eq!(direct_bps.len(), 2);
        for ev in &direct_ev {
            if ev.pos1 == 5200 && ev.pos2 == 5260 {
                assert_eq!(ev.classification, "UNINFORMATIVE");
            }
            if ev.pos1 == 5260 && ev.pos2 == 5320 {
                assert_eq!(ev.classification, "UNINFORMATIVE");
            }
            if ev.pos1 == 28300 && ev.pos2 == 28380 {
                assert_ne!(ev.classification, "TRANS_MIXTURE");
            }
        }
    }
}
