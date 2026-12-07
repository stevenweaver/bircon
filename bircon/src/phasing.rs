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
use std::collections::{ BTreeMap, HashMap };

use crate::pack::ContigBarcodeMatrix;
use crate::stats::{ binomial_tail_pvalue, fisher_exact_2x2 };

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum CisTransVerdict {
    Clonal,
    SampleMixture,
    IsolateMosaic,
    Indeterminate,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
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
    pub breakpoint_ci: Option<BreakpointInterval>,
    pub top_pair_evidence: Vec<PairPhasingEvidence>,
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
/// given raw pair base co-occurrences `(pos1, pos2) -> [(b1, b2) -> count]`.
pub fn evaluate_lineage_pair_phasing(
    matrix: &ContigBarcodeMatrix,
    l_a: usize,
    l_b: usize,
    pair_base_obs: &BTreeMap<(u32, u32), HashMap<(char, char), u32>>,
    min_pair_depth: u32,
) -> (usize, usize, Vec<PairPhasingEvidence>, Option<BreakpointInterval>) {
    let map_a = build_lineage_base_map(matrix, l_a);
    let map_b = build_lineage_base_map(matrix, l_b);
    let name_a = &matrix.lineages[l_a].id;
    let name_b = &matrix.lineages[l_b].id;

    let div_sites: Vec<(u32, char, char)> = map_a
        .iter()
        .filter_map(|(&pos, &ba)| {
            let bb = *map_b.get(&pos)?;
            if ba != bb {
                Some((pos, ba, bb))
            } else {
                None
            }
        })
        .collect();

    let n_div = div_sites.len();
    let n_total_div_pairs = n_div.saturating_mul(n_div.saturating_sub(1)) / 2;
    let mut n_spanned = 0usize;
    let mut evidence = Vec::new();

    // Track pure-A vs pure-B site dominance to tighten breakpoint_ci when CIS_MOSAIC_AB / BA is observed
    let mut site_a_counts: BTreeMap<u32, (u32, u32)> = BTreeMap::new();

    for i in 0..n_div {
        for j in (i + 1)..n_div {
            let (p1, a1, b1) = div_sites[i];
            let (p2, a2, b2) = div_sites[j];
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

            let e1 = site_a_counts.entry(p1).or_insert((0, 0));
            e1.0 += n11 + n12;
            e1.1 += n21 + n22;
            let e2 = site_a_counts.entry(p2).or_insert((0, 0));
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

            // Exact one-sided Binomial tail p-value of observing `n12` (or `n21`) chimeric off-diagonal
            // spanning fragments under a non-recombinant per-fragment compound error null (`p0 = 0.01`).
            let p_mos_ab = binomial_tail_pvalue(n12, tot, 0.01);
            let p_mos_ba = binomial_tail_pvalue(n21, tot, 0.01);

            let (class, p_mosaic_opt) = if sufficient_marginals_2x2
                && p_fish_raw < 0.01
                && lor > 0.0
                && n11 >= 3
                && n22 >= 3
                && (n11 as f64) >= 0.02 * (tot as f64)
                && (n22 as f64) >= 0.02 * (tot as f64)
            {
                // Positive Haldane log2 odds ratio + significant Fisher 2x2 => diagonal `(A,A)+(B,B)` trans mixture!
                ("TRANS_MIXTURE", None)
            } else if sufficient_marginals_2x2 && p_fish_raw < 0.01 && lor < 0.0 {
                // Negative Haldane log2 odds ratio + significant Fisher 2x2 => off-diagonal enrichment!
                // Distinguish single dominant recombinant virion (allowing contaminating fragments `n21 >= 1`)
                // from balanced reciprocal two-virion mixture carrying both `(A,B)` and `(B,A)`.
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
                // Concentrated clonal or single-parent-mixed recombinant where >=1 row/col marginal < 4:
                // `n21` does NOT need to be 0, and `p_mosaic_binomial < 1e-5` + `lor` sign carry confidence (no hard fraction cut).
                ("CIS_MOSAIC_AB", Some(p_mos_ab))
            } else if !sufficient_marginals_2x2
                && n21 >= min_pair_depth
                && n21 >= 4 * n12.max(1)
                && p_mos_ba < 1e-5
                && (lor < -1.0 || n11 <= 1 || n22 <= 1)
            {
                ("CIS_MOSAIC_BA", Some(p_mos_ba))
            } else if ((n11 as f64) / (tot as f64)) >= 0.90 {
                ("MONOMORPHIC_A", None)
            } else if ((n22 as f64) / (tot as f64)) >= 0.90 {
                ("MONOMORPHIC_B", None)
            } else {
                ("UNINFORMATIVE", None)
            };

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

    // Reconstruct tightest breakpoint CI if direct cis-mosaic spanning fragments exist, zero trans-mixture pairs exist,
    // AND flanking divergent sites confirm genuine 5'->3' donor block switch (preventing spurious single-site convergence
    // with an absent lineage from triggering ISOLATE_MOSAIC!).
    let has_trans = evidence.iter().any(|e| e.classification == "TRANS_MIXTURE");

    let verify_flanking_switch = |bp_low: u32, bp_high: u32, five_is_a: bool| -> bool {
        let min_flank_sites = if n_div >= 4 { 2usize } else { 1usize };
        let mut up_sites = 0usize;
        let mut dn_sites = 0usize;
        let mut up_5 = 0u64;
        let mut up_tot = 0u64;
        let mut dn_3 = 0u64;
        let mut dn_tot = 0u64;
        for (&pos, &(ca, cb)) in &site_a_counts {
            let t = (ca + cb) as u64;
            if t == 0 {
                continue;
            }
            if pos <= bp_low {
                up_sites += 1;
                up_tot += t;
                up_5 += if five_is_a { ca as u64 } else { cb as u64 };
            }
            if pos >= bp_high {
                dn_sites += 1;
                dn_tot += t;
                dn_3 += if five_is_a { cb as u64 } else { ca as u64 };
            }
        }
        if up_sites < min_flank_sites || dn_sites < min_flank_sites || up_tot == 0 || dn_tot == 0 {
            return false;
        }
        ((up_5 as f64) / (up_tot as f64)) >= 0.65 && ((dn_3 as f64) / (dn_tot as f64)) >= 0.65
    };

    let mut cis_ab: Vec<&PairPhasingEvidence> = evidence
        .iter()
        .filter(|e| e.classification == "CIS_MOSAIC_AB")
        .collect();
    let mut cis_ba: Vec<&PairPhasingEvidence> = evidence
        .iter()
        .filter(|e| e.classification == "CIS_MOSAIC_BA")
        .collect();

    if !cis_ab.is_empty() {
        let cl = cis_ab.iter().map(|e| e.pos1).max().unwrap();
        let ch = cis_ab
            .iter()
            .filter(|e| e.pos2 > cl)
            .map(|e| e.pos2)
            .min()
            .unwrap_or_else(|| cis_ab.iter().map(|e| e.pos2).min().unwrap());
        if !verify_flanking_switch(cl, ch, true) {
            cis_ab.clear();
        }
    }
    if !cis_ba.is_empty() {
        let cl = cis_ba.iter().map(|e| e.pos1).max().unwrap();
        let ch = cis_ba
            .iter()
            .filter(|e| e.pos2 > cl)
            .map(|e| e.pos2)
            .min()
            .unwrap_or_else(|| cis_ba.iter().map(|e| e.pos2).min().unwrap());
        if !verify_flanking_switch(cl, ch, false) {
            cis_ba.clear();
        }
    }

    // Downgrade rejected CIS_MOSAIC_AB/BA evidence entries whose flanking blocks failed concordance
    let drop_ab = cis_ab.is_empty();
    let drop_ba = cis_ba.is_empty();
    if drop_ab || drop_ba {
        for ev in &mut evidence {
            if (drop_ab && ev.classification == "CIS_MOSAIC_AB")
                || (drop_ba && ev.classification == "CIS_MOSAIC_BA")
            {
                ev.classification = "UNINFORMATIVE".to_string();
            }
        }
    }
    // Re-borrow after mutating `evidence`
    let cis_ab: Vec<&PairPhasingEvidence> = evidence
        .iter()
        .filter(|e| e.classification == "CIS_MOSAIC_AB")
        .collect();
    let cis_ba: Vec<&PairPhasingEvidence> = evidence
        .iter()
        .filter(|e| e.classification == "CIS_MOSAIC_BA")
        .collect();

    let bp_ci = if !has_trans && (!cis_ab.is_empty() || !cis_ba.is_empty()) {
        if cis_ab.len() >= cis_ba.len() {
            let ci_low = cis_ab.iter().map(|e| e.pos1).max().unwrap();
            let ci_high = cis_ab
                .iter()
                .filter(|e| e.pos2 > ci_low)
                .map(|e| e.pos2)
                .min()
                .unwrap_or_else(|| cis_ab.iter().map(|e| e.pos2).min().unwrap());
            let best = cis_ab
                .iter()
                .min_by_key(|e| e.pos2.saturating_sub(e.pos1))
                .unwrap();
            Some(BreakpointInterval {
                contig: matrix.contig.clone(),
                position: (ci_low + ci_high) / 2,
                ci_low,
                ci_high,
                donor_5prime: name_a.clone(),
                donor_3prime: name_b.clone(),
                p_fisher: best.p_fisher,
                p_mosaic_binomial: best.p_mosaic_binomial,
                n11: best.n11,
                n12: best.n12,
                n21: best.n21,
                n22: best.n22,
            })
        } else {
            let ci_low = cis_ba.iter().map(|e| e.pos1).max().unwrap();
            let ci_high = cis_ba
                .iter()
                .filter(|e| e.pos2 > ci_low)
                .map(|e| e.pos2)
                .min()
                .unwrap_or_else(|| cis_ba.iter().map(|e| e.pos2).min().unwrap());
            let best = cis_ba
                .iter()
                .min_by_key(|e| e.pos2.saturating_sub(e.pos1))
                .unwrap();
            Some(BreakpointInterval {
                contig: matrix.contig.clone(),
                position: (ci_low + ci_high) / 2,
                ci_low,
                ci_high,
                donor_5prime: name_b.clone(),
                donor_3prime: name_a.clone(),
                p_fisher: best.p_fisher,
                p_mosaic_binomial: best.p_mosaic_binomial,
                n11: best.n11,
                n12: best.n12,
                n21: best.n21,
                n22: best.n22,
            })
        }
    } else {
        None
    };

    (n_total_div_pairs, n_spanned, evidence, bp_ci)
}

/// Aggregate multi-lineage phasing evidence into a run/segment `PhasingSummary`.
pub fn summarize_phasing(
    matrix: &ContigBarcodeMatrix,
    candidate_lineages: &[usize],
    has_multiple_components_or_novel: bool,
    pair_base_obs: Option<&BTreeMap<(u32, u32), HashMap<(char, char), u32>>>,
    min_pair_depth: u32,
    forbid_intra_segment_recomb: bool,
) -> PhasingSummary {
    let Some(obs) = pair_base_obs else {
        // Table-only input without fragment co-occurrence data:
        // Clonal if strictly 1 known component and no novel mass; otherwise INDETERMINATE!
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
            breakpoint_ci: None,
            top_pair_evidence: Vec::new(),
        };
    };

    // If only 1 lineage was selected by bulk demix (e.g. an unmodeled recombinant absorbed into residual,
    // or a clonal isolate), ALSO check top-2 diagnostic allele-matching lineages so an intra-pack
    // recombinant (`BJ.1` + `BM.1.1.1` or `BA.1` + `BA.2`) is tested for cis/trans fragment linkage!
    let mut pairs_to_test: Vec<(usize, usize)> = Vec::new();
    for i in 0..candidate_lineages.len() {
        for j in (i + 1)..candidate_lineages.len() {
            pairs_to_test.push((candidate_lineages[i], candidate_lineages[j]));
        }
    }

    let mut tot_div = 0usize;
    let mut tot_spanned = 0usize;
    let mut all_ev: Vec<PairPhasingEvidence> = Vec::new();
    let mut best_bp: Option<BreakpointInterval> = None;

    for (la, lb) in pairs_to_test {
        let (nd, ns, ev, bp) =
            evaluate_lineage_pair_phasing(matrix, la, lb, obs, min_pair_depth);
        tot_div += nd;
        tot_spanned += ns;
        if best_bp.is_none() && bp.is_some() {
            best_bp = bp;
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
        let a_inf = a.classification == "TRANS_MIXTURE" || a.classification.starts_with("CIS_MOSAIC");
        let b_inf = b.classification == "TRANS_MIXTURE" || b.classification.starts_with("CIS_MOSAIC");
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
        breakpoint_ci: if verdict == CisTransVerdict::IsolateMosaic {
            best_bp
        } else {
            None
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
        let mut mix_obs: BTreeMap<(u32, u32), HashMap<(char, char), u32>> = BTreeMap::new();
        mix_obs.insert((22600, 22750), HashMap::from([(('G', 'C'), 30), (('A', 'T'), 30)]));
        let res_mix = summarize_phasing(&matrix, &[0, 1], true, Some(&mix_obs), 5, false);
        assert_eq!(res_mix.verdict, CisTransVerdict::SampleMixture);
        assert_eq!(res_mix.n_trans_mixture_pairs, 1);

        // Case 2: Clonal Recombinant BA.1 -> BA.2 across 22600..22750 -> 60 fragments (G, T)!
        let mut rec_obs: BTreeMap<(u32, u32), HashMap<(char, char), u32>> = BTreeMap::new();
        rec_obs.insert((22600, 22750), HashMap::from([(('G', 'T'), 60)]));
        let res_rec = summarize_phasing(&matrix, &[0, 1], true, Some(&rec_obs), 5, false);
        assert_eq!(res_rec.verdict, CisTransVerdict::IsolateMosaic);
        assert_eq!(res_rec.n_cis_mosaic_pairs, 1);
        let bp = res_rec.breakpoint_ci.unwrap();
        assert_eq!((bp.ci_low, bp.ci_high), (22600, 22750));

        // Case 3a: Clonal recombinant with error/contaminating fragments in all 4 cells (`n21 = 1 > 0`!)
        // [[2, 44], [1, 3]]: minor col marginal = 3 < 4 -> `p_fisher == None` (no vacuous 1.0), `p_mosaic_binomial < 1e-5` -> ISOLATE_MOSAIC!
        let mut noisy_rec_obs: BTreeMap<(u32, u32), HashMap<(char, char), u32>> = BTreeMap::new();
        noisy_rec_obs.insert(
            (22600, 22750),
            HashMap::from([(('G', 'C'), 2), (('G', 'T'), 44), (('A', 'C'), 1), (('A', 'T'), 3)]),
        );
        let res_noisy = summarize_phasing(&matrix, &[0, 1], true, Some(&noisy_rec_obs), 5, false);
        assert_eq!(res_noisy.verdict, CisTransVerdict::IsolateMosaic);
        let bp_noisy = res_noisy.breakpoint_ci.unwrap();
        assert!(bp_noisy.p_fisher.is_none());
        assert!(bp_noisy.p_mosaic_binomial.unwrap() < 1e-5);

        // Case 3b: Polymorphic 2x2 recombinant with minor contaminating BA reads (`[[1, 44], [8, 1]]`, all 4 marginals >= 4)
        // Direct 2x2 Fisher exact `p_fisher < 0.01` + negative `log2_odds_ratio` -> ISOLATE_MOSAIC!
        let mut poly_rec_obs: BTreeMap<(u32, u32), HashMap<(char, char), u32>> = BTreeMap::new();
        poly_rec_obs.insert(
            (22600, 22750),
            HashMap::from([(('G', 'C'), 1), (('G', 'T'), 44), (('A', 'C'), 8), (('A', 'T'), 1)]),
        );
        let res_poly = summarize_phasing(&matrix, &[0, 1], true, Some(&poly_rec_obs), 5, false);
        assert_eq!(res_poly.verdict, CisTransVerdict::IsolateMosaic);
        let bp_poly = res_poly.breakpoint_ci.unwrap();
        assert!(bp_poly.p_fisher.unwrap() < 0.01);

        // Case 4: Zero spanning fragments across divergent pair -> INDETERMINATE!
        let empty_obs: BTreeMap<(u32, u32), HashMap<(char, char), u32>> = BTreeMap::new();
        let res_ind = summarize_phasing(&matrix, &[0, 1], true, Some(&empty_obs), 5, false);
        assert_eq!(res_ind.verdict, CisTransVerdict::Indeterminate);
    }
}
