//! Phase 4 — `demix`: Beta-Binomial Minimum Description Length (MDL) Sparse Deconvolution (Design B).
//!
//! Minimizes two-part code length (in bits):
//!   `L(S, theta, theta_res, U) = log2 C(|L|, |S|) + k_params * 0.5 * log2(N)`
//!                                `+ C_residual(U) - sum_j log2 Pr_BetaBin(n_j | d_j, p_j, rho_hat)`
//!
//! Critical Design B invariants enforced:
//! 1. `|L|` is ALWAYS `contig_matrix.total_lineages_searched` (never post-pruning size!).
//! 2. Likelihood is Beta-Binomial with per-run overdispersion `rho_hat` estimated from invariant
//!    coding positions so wastewater PCR overdispersion never swamps the MDL support penalty.
//! 3. Includes an explicit synthetic residual / novel haplotype column (`residual_mass`), allowing
//!    unmodeled OOD viruses (such as withheld `XDV` on the 11-profile `sars_cov2_wuhan` pack) to
//!    report honest novel mass rather than silently forcing composition onto incompatible parents.
//! 4. Segmented pathogens (`influenza_a_8seg`, `is_segmented: true`, `forbid_intra_segment_recomb: true`)
//!    run independent per-segment MDL deconvolution + whole-constellation reassortment concordance.

use anyhow::{ bail, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, BTreeSet, HashMap };

use crate::pack::{
    canonical_contig_alias_names, BarcodeSidecar, ConstellationMapEntry, ContigBarcodeMatrix,
};
use crate::phasing::{
    bh_fdr_trans_accepted_count, summarize_phasing, BreakpointInterval, CisTransVerdict,
    PairBaseObsMap, PhasingSummary,
};
#[cfg(not(target_arch = "wasm32"))]
use crate::stats::estimate_error_and_overdispersion_from_invariant;
use crate::stats::{ beta_binomial_log2_and_grad, beta_binomial_log2_pmf, log2_binom };

pub type ContigPairBaseObsMap = BTreeMap<String, PairBaseObsMap>;

#[derive(Debug, Clone)]
pub struct DemixParams {
    pub min_mapq: u8,                   // default 20 (BAM mode)
    pub min_qual: u8,                   // default 20 (BAM mode)
    pub min_site_depth: u32,            // default 10
    pub min_abundance: f64,             // default 0.01 (1% reporting floor)
    pub max_support: usize,             // default 8
    pub min_pair_depth: u32,            // default 5 for cis/trans phasing
    pub background_error: f64,          // default 0.0015 (estimated from invariant coding sites in BAM mode)
    pub override_rho: Option<f64>,
    pub novel_header_bits: f64,         // default 48.0
    pub max_clonal_private_snps: usize, // default 12
    /// When set (e.g. via `--consensus-json` where `is_sample_mixture == true`), gates off `ISOLATE_MOSAIC` calling.
    pub consensus_mixture_gate_blocked: bool,
}

impl Default for DemixParams {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            min_qual: 20,
            min_site_depth: 10,
            min_abundance: 0.01,
            max_support: 8,
            min_pair_depth: 5,
            background_error: 0.0015,
            override_rho: None,
            novel_header_bits: 48.0,
            max_clonal_private_snps: 12,
            consensus_mixture_gate_blocked: false,
        }
    }
}

/// Site-level observation fed to the MDL solver (works identically from BAM or table!).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SiteObs {
    pub pos: u32,
    pub ref_base: char,
    pub alt_base: char,
    pub alt_count: u32,
    pub depth: u32,
    /// Pre-soft-mask quality-filtered depth (`>= depth`), used to distinguish amplicon dropout
    /// from Phase 1 primer soft-masking in `collapsed_because` and `ContigIdentifiability`.
    #[serde(default)]
    pub raw_depth: u32,
    /// Indices into `ContigBarcodeMatrix.lineages` carrying `(pos, alt_base)`; empty for non-barcode novel coding SNVs!
    pub lineage_indices: Vec<usize>,
}

/// Parsed variant-table observations and provenance metadata (`bircon-call/2`, `bircon-call/1`, or TSV).
#[derive(Debug, Clone)]
pub struct VariantTableObservations {
    pub obs_by_contig: BTreeMap<String, Vec<SiteObs>>,
    pub rho_estimate: f64,
    pub primer_scheme_inferred: String,
    pub library_structure_inferred: String,
    pub mask_policy: String,
    pub coverage_assumed_from_median: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CollapsedMarkerReason {
    pub pos: u32,
    pub reason: String, // "amplicon_dropout" | "primer_footprint_masked"
    pub raw_depth: u32,
    pub unmasked_depth: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NearTieCompetitor {
    pub equivalence_class_id: String,
    pub member_lineages: Vec<String>,
    pub covered_hamming_distance: usize,
    pub distinguishing_positions: Vec<u32>,
    pub effective_distinguishing_depth: f64,
    pub delta_mdl_bits: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContigIdentifiability {
    pub status: String,
    pub covered_barcode_sites: usize,
    pub total_barcode_sites: usize,
    pub primer_masked_barcode_sites: usize,
    pub dropout_barcode_sites: usize,
    pub catalog_lineages_total: usize,
    pub distinct_covered_classes: usize,
    pub dropout_unidentifiable_lineages: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub support_gram_condition_number: Option<f64>,
    pub solver_kkt_gap: f64,
    pub solver_converged: bool,
    #[serde(default)]
    pub coverage_assumed_from_median: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AbundanceEstimate {
    pub lineage: String,
    pub equivalence_class_id: String,
    pub member_lineages: Vec<String>,
    pub is_degenerate_class: bool,
    pub eggman_crosswalk: Option<String>,
    pub theta: f64,
    pub ci: [f64; 2],
    pub usable_defining_sites: usize,
    pub total_defining_sites: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub collapsed_because: Vec<CollapsedMarkerReason>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub near_tie_competitors: Vec<NearTieCompetitor>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentMixtureResult {
    pub segment: String,
    pub total_lineages_searched: usize,
    pub n_evaluated_sites: usize,
    pub rho_overdispersion: f64,
    pub mdl_total_bits: f64,
    pub mdl_model_bits: f64,
    pub mdl_data_bits: f64,
    pub abundances: Vec<AbundanceEstimate>,
    pub residual_mass: f64,
    pub n_residual_transmitted_sites: usize,
    pub verdict: CisTransVerdict,
    pub n_informative_pairs: usize,
    #[serde(default)]
    pub breakpoints: Vec<BreakpointInterval>,
    pub identifiability: ContigIdentifiability,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentConcordance {
    pub n_segments_expected: usize,
    pub segments_evaluated: usize,
    pub segments_missing: Vec<String>,
    pub all_segments_single_dominant: bool,
    pub dominant_donors_by_segment: BTreeMap<String, String>,
    pub dominant_thetas_by_segment: BTreeMap<String, f64>,
    pub matched_compendium_genotype: Option<String>,
    pub is_unlisted_reassortant: bool,
    pub concordance_summary: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MixtureProvenance {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub workflow_trs_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub workflow_version: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub invocation_id: Option<String>,
    pub tool_name: String,
    pub tool_version: String,
    pub profile_pack: String,
    pub pack_version: String,
    pub snapshot_date: String,
    pub designation_release: Option<String>,
    pub usher_tree_date: Option<String>,
    pub barcode_matrix_sha256: String,
    pub primer_scheme_inferred: String,
    pub mask_policy: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_mapq: Option<u8>,
}

/// Top-level `SampleMixtureResult` — sibling of `PrecomputedResult` in `brc-analytics`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SampleMixtureResult {
    pub schema_version: String,
    pub run_id: String,
    pub is_segmented: bool,
    pub rho_overdispersion: f64,
    pub mdl_total_bits: f64,
    pub abundances: Vec<AbundanceEstimate>,
    pub residual_mass: f64,
    pub n_residual_transmitted_sites: usize,
    pub verdict: CisTransVerdict,
    pub consensus_mixture_gate_blocked: bool,
    pub n_informative_pairs: usize,
    #[serde(default)]
    pub breakpoints: Vec<BreakpointInterval>,
    pub identifiability: ContigIdentifiability,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub per_segment: Option<Vec<SegmentMixtureResult>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub segment_concordance: Option<SegmentConcordance>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phasing_details: Option<PhasingSummary>,
    pub provenance: MixtureProvenance,
}

/// Exact Euclidean projection onto the box-capped probability simplex
/// `{ x in R^m : 0 <= x_i <= cap_i, sum_i x_i == 1 }` via dual bisection `x_i = clamp(y_i - tau, 0.0, cap_i)`.
fn project_capped_simplex(v: &mut [f64], max_w: &[f64]) {
    if v.is_empty() {
        return;
    }
    let caps: Vec<f64> = (0..v.len())
        .map(|i| max_w.get(i).copied().unwrap_or(1.0).clamp(0.0, 1.0))
        .collect();
    for y in v.iter_mut() {
        if !y.is_finite() {
            *y = 0.0;
        }
    }
    let cap_sum: f64 = caps.iter().sum();
    if cap_sum <= 1.0 + 1e-15 {
        for (vi, &ci) in v.iter_mut().zip(caps.iter()) {
            *vi = ci;
        }
        return;
    }

    let mut lo = v
        .iter()
        .zip(caps.iter())
        .map(|(&yi, &ci)| yi - ci)
        .fold(f64::INFINITY, f64::min)
        - 1.0;
    let mut hi = v.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 1.0;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let s: f64 = v
            .iter()
            .zip(caps.iter())
            .map(|(&yi, &ci)| (yi - mid).clamp(0.0, ci))
            .sum();
        if s > 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let tau = 0.5 * (lo + hi);
    for (vi, &ci) in v.iter_mut().zip(caps.iter()) {
        *vi = (*vi - tau).clamp(0.0, ci);
    }
}

/// Fit continuous simplex weights `w` of length `m` (`K` known lineages + optional 1 residual column)
/// maximizing `sum_j log2 Pr_BetaBin(k_j | d_j, p_bg + (1 - 2*p_bg) * sum_c w_c * A[c][j], rho)` via projected gradient + Armijo.
fn fit_simplex_beta_binomial(
    obs: &[SiteObs],
    design_cols: &[Vec<f64>], // length `m`, each of length `obs.len()`
    max_w: &[f64],
    rho: f64,
    p_bg: f64,
) -> (Vec<f64>, f64) {
    let m = design_cols.len();
    let bg = p_bg.clamp(5e-4, 0.02);
    let scale = (1.0 - 2.0 * bg).max(0.90);
    if m == 0 {
        return (Vec::new(), f64::NEG_INFINITY);
    }
    if m == 1 {
        let mut ll = 0.0;
        for (s, &col_val) in obs.iter().zip(design_cols[0].iter()) {
            let p_obs = bg + scale * col_val.clamp(0.0, 1.0);
            ll += beta_binomial_log2_pmf(s.alt_count, s.depth, p_obs, rho);
        }
        return (vec![1.0], ll);
    }

    let mut w = vec![1.0 / (m as f64); m];
    project_capped_simplex(&mut w, max_w);
    let eval_ll_and_grad = |weights: &[f64], grad_out: &mut [f64]| -> f64 {
        grad_out.fill(0.0);
        let mut total_ll = 0.0;
        for (j, s) in obs.iter().enumerate() {
            let mut pj = 0.0;
            for (wt, col) in weights.iter().zip(design_cols.iter()) {
                pj += *wt * col[j];
            }
            let p_obs = bg + scale * pj.clamp(0.0, 1.0);
            let (ll_j, d_dp) = beta_binomial_log2_and_grad(s.alt_count, s.depth, p_obs, rho);
            total_ll += ll_j;
            for (g_c, col) in grad_out.iter_mut().zip(design_cols.iter()) {
                *g_c += d_dp * scale * col[j];
            }
        }
        total_ll
    };

    let mut grad = vec![0.0; m];
    let mut cur_ll = eval_ll_and_grad(&w, &mut grad);
    let mut step = 0.1;

    for _iter in 0..240 {
        let g_max = grad
            .iter()
            .fold(0.0f64, |acc, &x| acc.max(x.abs()))
            .max(1.0);
        let mut improved = false;
        let mut alpha = step / g_max;
        for _bt in 0..14 {
            let mut cand: Vec<f64> = w
                .iter()
                .zip(grad.iter())
                .map(|(&wc, &gc)| wc + alpha * gc)
                .collect();
            project_capped_simplex(&mut cand, max_w);
            let mut diff_norm = 0.0;
            let mut dir_deriv = 0.0;
            for ((&cc, &wc), &gc) in cand.iter().zip(w.iter()).zip(grad.iter()) {
                let d = cc - wc;
                diff_norm += d.abs();
                dir_deriv += gc * d;
            }
            if diff_norm < 1e-12 || dir_deriv <= 1e-12 {
                break;
            }
            let mut next_grad = vec![0.0; m];
            let cand_ll = eval_ll_and_grad(&cand, &mut next_grad);
            if cand_ll >= cur_ll + 1e-4 * dir_deriv {
                w = cand;
                cur_ll = cand_ll;
                grad = next_grad;
                step = (step * 1.25).min(4.0);
                improved = true;
                break;
            }
            alpha *= 0.4;
        }
        if !improved {
            step *= 0.5;
            if step < 1e-10 {
                break;
            }
        }
    }

    (w, cur_ll)
}

/// Compute 95% profile-likelihood confidence intervals (`Wilks chi^2_{1, 0.95} = 3.8414588`) on the
/// post-pruned, renormalized winning model:
/// - `m >= 2`: 1D profile-likelihood CIs re-optimizing nuisance weights over the remaining capped simplex.
/// - `m == 1`: catalog-invariant single-competitor `max_{B_c in A_l}` profile-likelihood CI.
#[allow(clippy::too_many_arguments)]
fn compute_abundance_cis(
    obs: &[SiteObs],
    design_cols: &[Vec<f64>],
    max_w: &[f64],
    w: &[f64],
    n_known: usize,
    alt_competitor_cols: &[&[f64]],
    rho: f64,
    p_bg: f64,
) -> Vec<[f64; 2]> {
    let m = w.len();
    let k_out = n_known.min(m);
    if k_out == 0 {
        return Vec::new();
    }
    if obs.is_empty() {
        return vec![[0.0, 1.0]; k_out];
    }

    let bg = p_bg.clamp(5e-4, 0.02);
    let scale = (1.0 - 2.0 * bg).max(0.90);
    let chi2_half_bits = 3.841458820694124 / (2.0 * std::f64::consts::LN_2);

    if m == 1 {
        let col0 = &design_cols[0];
        let mut comp_slices: Vec<&[f64]> = Vec::new();
        for &bc in alt_competitor_cols {
            let differs = col0
                .iter()
                .zip(bc.iter())
                .any(|(&a, &b)| (a - b).abs() > 1e-9);
            if differs
                && !comp_slices.iter().any(|existing| {
                    existing
                        .iter()
                        .zip(bc.iter())
                        .all(|(&x, &y)| (x - y).abs() <= 1e-9)
                })
            {
                comp_slices.push(bc);
            }
        }
        let fallback_col: Vec<f64>;
        if comp_slices.is_empty() {
            fallback_col = col0
                .iter()
                .map(|&v| if v > 0.5 { 0.0 } else { 1.0 })
                .collect();
            comp_slices.push(fallback_col.as_slice());
        }

        let mut min_lo = 1.0f64;
        for bc in comp_slices {
            let mut dist_sites: Vec<(u32, u32, f64, f64, f64)> = Vec::new();
            for (j, s) in obs.iter().enumerate() {
                if s.depth == 0 {
                    continue;
                }
                let bl = col0[j].clamp(0.0, 1.0);
                let bcomp = bc[j].clamp(0.0, 1.0);
                if (bl - bcomp).abs() > 1e-9 {
                    let ll1 =
                        beta_binomial_log2_pmf(s.alt_count, s.depth, bg + scale * bl, rho);
                    dist_sites.push((s.alt_count, s.depth, bl, bcomp, ll1));
                }
            }
            if dist_sites.is_empty() {
                continue;
            }
            let delta_bits = |theta: f64| -> f64 {
                let mut loss = 0.0;
                for &(kj, dj, bl, bcomp, ll1) in &dist_sites {
                    let pj = (theta * bl + (1.0 - theta) * bcomp).clamp(0.0, 1.0);
                    loss += ll1 - beta_binomial_log2_pmf(kj, dj, bg + scale * pj, rho);
                }
                loss
            };

            if delta_bits(0.0) <= chi2_half_bits {
                min_lo = 0.0;
                break;
            }
            let mut bracket_lo = 0.0;
            let mut bracket_hi = 1.0;
            for g in 1..=32 {
                let tg = (g as f64) / 32.0;
                if delta_bits(tg) <= chi2_half_bits {
                    bracket_lo = ((g - 1) as f64) / 32.0;
                    bracket_hi = tg;
                    break;
                }
            }
            let mut a = bracket_lo;
            let mut b = bracket_hi;
            for _ in 0..28 {
                let mid = 0.5 * (a + b);
                if delta_bits(mid) <= chi2_half_bits {
                    b = mid;
                } else {
                    a = mid;
                }
            }
            min_lo = min_lo.min(0.5 * (a + b));
        }

        let lo = ((min_lo.clamp(0.0, 1.0)) * 1e4).round() / 1e4;
        return vec![[lo, 1.0]];
    }

    let eval_full_ll = |weights: &[f64]| -> f64 {
        let mut total_ll = 0.0;
        for (j, s) in obs.iter().enumerate() {
            let mut pj = 0.0;
            for (wt, col) in weights.iter().zip(design_cols.iter()) {
                pj += *wt * col[j];
            }
            let p_obs = bg + scale * pj.clamp(0.0, 1.0);
            total_ll += beta_binomial_log2_pmf(s.alt_count, s.depth, p_obs, rho);
        }
        total_ll
    };

    let ll_hat = eval_full_ll(w);
    let ll_cut = ll_hat - chi2_half_bits;
    let mut cis = Vec::with_capacity(k_out);

    for (c, &wc_raw) in w[..k_out].iter().enumerate() {
        let wc = wc_raw.clamp(0.0, 1.0);
        let others: Vec<usize> = (0..m).filter(|&i| i != c).collect();
        let other_cap_sum: f64 = others
            .iter()
            .map(|&i| max_w.get(i).copied().unwrap_or(1.0).clamp(0.0, 1.0))
            .sum();
        let theta_min = (1.0 - other_cap_sum).max(0.0).min(wc);
        let theta_max = max_w
            .get(c)
            .copied()
            .unwrap_or(1.0)
            .clamp(0.0, 1.0)
            .max(wc);

        let init_rem = (1.0 - wc).max(0.0);
        let base_u: Vec<f64> = if init_rem > 1e-8 {
            others.iter().map(|&i| w[i] / init_rem).collect()
        } else {
            vec![1.0 / (others.len() as f64); others.len()]
        };

        let profile_ll = |theta: f64, warm_u: &mut Vec<f64>| -> f64 {
            if m == 2 {
                let other_idx = others[0];
                let mut pair_w = [0.0f64; 2];
                pair_w[c] = theta;
                pair_w[other_idx] = (1.0 - theta).clamp(
                    0.0,
                    max_w.get(other_idx).copied().unwrap_or(1.0).clamp(0.0, 1.0),
                );
                return eval_full_ll(&pair_w);
            }
            let rem = (1.0 - theta).max(0.0);
            if rem <= 1e-12 {
                let mut only_c = vec![0.0; m];
                only_c[c] = 1.0;
                return eval_full_ll(&only_c);
            }
            let sub_caps: Vec<f64> = others
                .iter()
                .map(|&i| {
                    (max_w.get(i).copied().unwrap_or(1.0).clamp(0.0, 1.0) / rem).clamp(0.0, 1.0)
                })
                .collect();
            project_capped_simplex(warm_u, &sub_caps);

            let eval_sub = |u_vec: &[f64], grad_u: &mut [f64]| -> f64 {
                grad_u.fill(0.0);
                let mut tot = 0.0;
                for (j, s) in obs.iter().enumerate() {
                    let mut pj = theta * design_cols[c][j];
                    for (&u_r, &oi) in u_vec.iter().zip(others.iter()) {
                        pj += rem * u_r * design_cols[oi][j];
                    }
                    let p_obs = bg + scale * pj.clamp(0.0, 1.0);
                    let (ll_j, d_dp) =
                        beta_binomial_log2_and_grad(s.alt_count, s.depth, p_obs, rho);
                    tot += ll_j;
                    for (g_r, &oi) in grad_u.iter_mut().zip(others.iter()) {
                        *g_r += d_dp * scale * rem * design_cols[oi][j];
                    }
                }
                tot
            };

            let mut grad_u = vec![0.0; others.len()];
            let mut cur_ll = eval_sub(warm_u, &mut grad_u);
            let mut step = 0.1;
            for _ in 0..60 {
                let g_max = grad_u
                    .iter()
                    .fold(0.0f64, |acc, &x| acc.max(x.abs()))
                    .max(1.0);
                let mut alpha = step / g_max;
                let mut improved = false;
                for _ in 0..10 {
                    let mut cand: Vec<f64> = warm_u
                        .iter()
                        .zip(grad_u.iter())
                        .map(|(&ur, &gr)| ur + alpha * gr)
                        .collect();
                    project_capped_simplex(&mut cand, &sub_caps);
                    let mut diff = 0.0;
                    let mut dir_d = 0.0;
                    for ((&cr, &ur), &gr) in cand.iter().zip(warm_u.iter()).zip(grad_u.iter()) {
                        let d = cr - ur;
                        diff += d.abs();
                        dir_d += gr * d;
                    }
                    if diff < 1e-10 || dir_d <= 1e-10 {
                        break;
                    }
                    let mut next_g = vec![0.0; others.len()];
                    let cand_ll = eval_sub(&cand, &mut next_g);
                    if cand_ll >= cur_ll + 1e-4 * dir_d {
                        *warm_u = cand;
                        cur_ll = cand_ll;
                        grad_u = next_g;
                        step = (step * 1.25).min(2.0);
                        improved = true;
                        break;
                    }
                    alpha *= 0.4;
                }
                if !improved {
                    step *= 0.5;
                    if step < 1e-8 {
                        break;
                    }
                }
            }
            cur_ll
        };

        // Lower bound search in `[theta_min, wc]`
        let lo_val = if wc <= theta_min + 1e-9 {
            theta_min
        } else {
            let mut u_lo = base_u.clone();
            let mut delta = 0.005f64;
            let mut prev_inside = wc;
            let mut bracket_out: Option<f64> = None;
            loop {
                let cand = (wc - delta).max(theta_min);
                if profile_ll(cand, &mut u_lo) >= ll_cut {
                    prev_inside = cand;
                    if cand <= theta_min + 1e-12 {
                        break;
                    }
                    delta *= 2.0;
                } else {
                    bracket_out = Some(cand);
                    break;
                }
            }
            if let Some(mut a) = bracket_out {
                let mut b = prev_inside;
                for _ in 0..20 {
                    let mid = 0.5 * (a + b);
                    if profile_ll(mid, &mut u_lo) >= ll_cut {
                        b = mid;
                    } else {
                        a = mid;
                    }
                }
                0.5 * (a + b)
            } else {
                theta_min
            }
        };

        // Upper bound search in `[wc, theta_max]`
        let hi_val = if wc + 1e-9 >= theta_max {
            theta_max
        } else {
            let mut u_hi = base_u;
            let mut delta = 0.005f64;
            let mut prev_inside = wc;
            let mut bracket_out: Option<f64> = None;
            loop {
                let cand = (wc + delta).min(theta_max);
                if profile_ll(cand, &mut u_hi) >= ll_cut {
                    prev_inside = cand;
                    if cand + 1e-12 >= theta_max {
                        break;
                    }
                    delta *= 2.0;
                } else {
                    bracket_out = Some(cand);
                    break;
                }
            }
            if let Some(mut b) = bracket_out {
                let mut a = prev_inside;
                for _ in 0..20 {
                    let mid = 0.5 * (a + b);
                    if profile_ll(mid, &mut u_hi) >= ll_cut {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                0.5 * (a + b)
            } else {
                theta_max
            }
        };

        let wc_disp = (wc * 1e4).round() / 1e4;
        let lo = (((lo_val.clamp(0.0, 1.0)) * 1e4).round() / 1e4).min(wc_disp);
        let hi = (((hi_val.clamp(0.0, 1.0)) * 1e4).round() / 1e4).max(wc_disp);
        cis.push([lo, hi]);
    }
    cis
}

fn monotone_residual_code_bits_with_header(
    coding_space: usize,
    n_sites: usize,
    n_u: usize,
    freq_param_bits_sum: f64,
    rissanen_param_bits: f64,
    novel_header_bits: f64,
) -> f64 {
    if n_u == 0 {
        return novel_header_bits + rissanen_param_bits;
    }
    let g_eff = coding_space.max(2 * n_sites + 4).max(2 * n_u + 4);
    novel_header_bits + log2_binom(g_eff, n_u) + freq_param_bits_sum + rissanen_param_bits
}

/// Strictly monotone Rissanen code length (in bits) for transmitting a novel haplotype column with
/// `n_u` active continuous per-position allele frequencies (`f_j in (0, 1]`) across coding space `coding_space`.
pub fn monotone_residual_code_bits(
    coding_space: usize,
    n_sites: usize,
    n_u: usize,
    freq_param_bits_sum: f64,
    rissanen_param_bits: f64,
) -> f64 {
    monotone_residual_code_bits_with_header(
        coding_space,
        n_sites,
        n_u,
        freq_param_bits_sum,
        rissanen_param_bits,
        48.0,
    )
}

fn equivalence_class_id_for_members(members: &[String]) -> String {
    let mut sorted = members.to_vec();
    sorted.sort();
    sorted.dedup();
    let joined = sorted.join("\0");
    let hex = crate::sha256::sha256_bytes(joined.as_bytes());
    format!("cls_{}", &hex[..8])
}

#[allow(clippy::needless_range_loop)]
fn symmetric_eigenvalues_jacobi(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![a[0][0]];
    }
    for _sweep in 0..40 {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                max_off = max_off.max(a[p][q].abs());
            }
        }
        if max_off < 1e-13 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq.abs() < 1e-14 {
                    continue;
                }
                let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let app = a[p][p];
                let aqq = a[q][q];
                a[p][p] = app - t * apq;
                a[q][q] = aqq + t * apq;
                a[p][q] = 0.0;
                a[q][p] = 0.0;
                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r][p];
                        let arq = a[r][q];
                        a[r][p] = c * arp - s * arq;
                        a[p][r] = a[r][p];
                        a[r][q] = s * arp + c * arq;
                        a[q][r] = a[r][q];
                    }
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).collect()
}

/// Exact Frank-Wolfe linear-maximization-oracle (LMO) duality / KKT stationarity gap per site on the
/// capped probability simplex `{ s : 0 <= s_c <= cap_c, sum_c s_c == 1 }`.
fn compute_simplex_kkt_gap(
    obs: &[SiteObs],
    design_cols: &[Vec<f64>],
    max_w: &[f64],
    w: &[f64],
    rho: f64,
    p_bg: f64,
) -> f64 {
    let m = w.len();
    if m <= 1 || obs.is_empty() {
        return 0.0;
    }
    let bg = p_bg.clamp(5e-4, 0.02);
    let scale = (1.0 - 2.0 * bg).max(0.90);
    let mut grad = vec![0.0f64; m];
    for (j, s) in obs.iter().enumerate() {
        let mut pj = 0.0;
        for (wt, col) in w.iter().zip(design_cols.iter()) {
            pj += *wt * col[j];
        }
        let p_obs = bg + scale * pj.clamp(0.0, 1.0);
        let (_, d_dp) = beta_binomial_log2_and_grad(s.alt_count, s.depth, p_obs, rho);
        for (gc, col) in grad.iter_mut().zip(design_cols.iter()) {
            *gc += d_dp * scale * col[j];
        }
    }

    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| {
        grad[b]
            .partial_cmp(&grad[a])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut rem = 1.0f64;
    let mut lmo_dot = 0.0f64;
    for idx in order {
        let cap = max_w.get(idx).copied().unwrap_or(1.0).clamp(0.0, 1.0);
        let take = rem.min(cap);
        lmo_dot += take * grad[idx];
        rem = (rem - take).max(0.0);
        if rem <= 1e-15 {
            break;
        }
    }

    let w_dot: f64 = w.iter().zip(grad.iter()).map(|(&wi, &gi)| wi * gi).sum();
    let fw_gap = (lmo_dot - w_dot).max(0.0);
    let per_site = fw_gap / (obs.len() as f64);
    (per_site * 1e9).round() / 1e9
}

struct ClonalSublineageEval {
    col: Vec<f64>,
    n_priv: usize,
    model_bits: f64,
    data_bits: f64,
    total_bits: f64,
}

/// Shared clonal-sublineage MDL scorer (`>= 90%` ancestral defining allele retention + `1..=max_clonal_private_snps`
/// fixed `af >= 0.85` binary `col[j] = 1.0` private branch SNPs with `priv_freq_bits = 0.0`).
#[allow(clippy::too_many_arguments)]
fn evaluate_clonal_sublineage_candidate(
    obs: &[SiteObs],
    base_col: &[f64],
    total_l: usize,
    g_eff: usize,
    rissanen_param_bits: f64,
    rho: f64,
    p_bg: f64,
    max_clonal_private_snps: usize,
) -> Option<ClonalSublineageEval> {
    if max_clonal_private_snps == 0 {
        return None;
    }
    let mut n_def_cov = 0usize;
    let mut n_def_ret = 0usize;
    for (s, &bval) in obs.iter().zip(base_col.iter()) {
        if bval > 0.5 && s.depth >= 20 {
            n_def_cov += 1;
            if (s.alt_count as f64) / (s.depth as f64) >= 0.50 {
                n_def_ret += 1;
            }
        }
    }
    if n_def_cov < 8 || n_def_ret * 10 < n_def_cov * 9 {
        return None;
    }

    let scale_bg = (1.0 - 2.0 * p_bg).max(0.90);
    let marginal_idx_bits = log2_binom(g_eff, 1).max(10.0);
    let mut col = base_col.to_vec();
    let mut n_priv = 0usize;
    for (j, s) in obs.iter().enumerate() {
        if col[j] > 0.5 || s.depth < 20 {
            continue;
        }
        let af = (s.alt_count as f64) / (s.depth as f64);
        if af < 0.85 {
            continue;
        }
        let cost0 = -beta_binomial_log2_pmf(s.alt_count, s.depth, p_bg, rho);
        let p1 = p_bg + scale_bg;
        let cost1 = marginal_idx_bits - beta_binomial_log2_pmf(s.alt_count, s.depth, p1, rho);
        if cost1 + 2.0 < cost0 {
            col[j] = 1.0;
            n_priv += 1;
        }
    }
    if n_priv == 0 || n_priv > max_clonal_private_snps {
        return None;
    }

    let priv_freq_bits = 0.0f64;
    let cols = vec![col.clone()];
    let (_, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &[1.0], rho, p_bg);
    let model_bits =
        log2_binom(total_l, 1) + rissanen_param_bits + log2_binom(g_eff, n_priv) + priv_freq_bits;
    let data_bits = -ll_bits;
    Some(ClonalSublineageEval {
        col,
        n_priv,
        model_bits,
        data_bits,
        total_bits: model_bits + data_bits,
    })
}

#[derive(Debug, Clone)]
pub struct MdlSolution {
    pub support: Vec<usize>,
    pub known_thetas: Vec<f64>,
    pub known_cis: Vec<[f64; 2]>,
    pub residual_mass: f64,
    pub n_residual_sites: usize,
    pub total_bits: f64,
    pub model_bits: f64,
    pub data_bits: f64,
    pub solver_kkt_gap: f64,
}

#[derive(Clone)]
enum WinningModelKind {
    KnownOnly,
    ClonalSublineage { col: Vec<f64>, n_priv: usize },
    WithResidual { f_col: Vec<f64>, n_u: usize },
}

#[derive(Clone)]
struct InternalMdlCandidate {
    support: Vec<usize>,
    known_thetas: Vec<f64>,
    residual_mass: f64,
    total_bits: f64,
    model_bits: f64,
    data_bits: f64,
    kind: WinningModelKind,
}

/// Core MDL solver on a single contig/segment.
pub fn solve_contig_mdl(
    matrix: &ContigBarcodeMatrix,
    obs: &[SiteObs],
    rho: f64,
    params: &DemixParams,
) -> MdlSolution {
    let total_l = matrix
        .total_lineages_searched
        .max(matrix.lineages.len())
        .max(1);
    let n_lin = matrix.lineages.len();
    let n_sites = obs.len();
    let coding_space = ((matrix.coding_end.saturating_sub(matrix.coding_start) + 1) as usize)
        .max(n_sites)
        .max(100);

    if n_sites == 0 || n_lin == 0 {
        return MdlSolution {
            support: Vec::new(),
            known_thetas: Vec::new(),
            known_cis: Vec::new(),
            residual_mass: 0.0,
            n_residual_sites: 0,
            total_bits: 0.0,
            model_bits: 0.0,
            data_bits: 0.0,
            solver_kkt_gap: 0.0,
        };
    }

    let p_bg = params.background_error.clamp(5e-4, 0.02);
    let scale_bg = (1.0 - 2.0 * p_bg).max(0.90);
    let site_d_eff: Vec<f64> = obs
        .iter()
        .map(|s| {
            let d = s.depth as f64;
            (d / (1.0 + (d - 1.0).max(0.0) * rho)).max(4.0)
        })
        .collect();
    let n_eff_obs: f64 = site_d_eff.iter().sum::<f64>().max(16.0);
    let rissanen_param_bits = 0.5 * n_eff_obs.log2();

    // Prebuild binary barcode columns `b_cols[l][j] in {0.0, 1.0}`
    let mut b_cols = vec![vec![0.0f64; n_sites]; n_lin];
    for (j, s) in obs.iter().enumerate() {
        for &l_idx in &s.lineage_indices {
            if l_idx < n_lin {
                b_cols[l_idx][j] = 1.0;
            }
        }
    }

    // Identifiability guard for reference-identical ancestral columns (`n_defining_alleles == 0`, e.g. SC2 `B`)
    let mut excluded_zero_col = vec![false; n_lin];
    let mut max_zero_col_theta = vec![1.0f64; n_lin];
    let non_zero_lins: Vec<usize> = (0..n_lin)
        .filter(|&l| matrix.lineages[l].n_defining_alleles > 0)
        .collect();
    if non_zero_lins.len() >= 3 && non_zero_lins.len() < n_lin {
        let mut trunk_ref_fracs: Vec<f64> = Vec::new();
        for (j, s) in obs.iter().enumerate() {
            if s.depth < 20 {
                continue;
            }
            let carriers = non_zero_lins
                .iter()
                .filter(|&&l| b_cols[l][j] > 0.5)
                .count();
            if carriers == non_zero_lins.len() {
                let ref_frac = 1.0 - ((s.alt_count as f64) / (s.depth as f64));
                trunk_ref_fracs.push(ref_frac.clamp(0.0, 1.0));
            }
        }
        if !trunk_ref_fracs.is_empty() {
            trunk_ref_fracs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let med_ref = trunk_ref_fracs[trunk_ref_fracs.len() / 2];
            for ((lin_entry, ex_flag), max_th) in matrix
                .lineages
                .iter()
                .zip(excluded_zero_col.iter_mut())
                .zip(max_zero_col_theta.iter_mut())
            {
                if lin_entry.n_defining_alleles == 0 {
                    if med_ref < 0.05 {
                        *ex_flag = true;
                        *max_th = 0.0;
                    } else {
                        *max_th = (med_ref + 0.04).min(1.0);
                    }
                }
            }
        }
    }

    // Inner evaluators: NO profile-likelihood CI or KKT gap computation inside search loops (`H5`)!
    let eval_known_support = |supp: &[usize]| -> InternalMdlCandidate {
        let cols: Vec<Vec<f64>> = supp.iter().map(|&l| b_cols[l].clone()).collect();
        let max_w: Vec<f64> = supp.iter().map(|&l| max_zero_col_theta[l]).collect();
        let (w, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg);
        let k = supp.len();
        let model_bits = log2_binom(total_l, k) + (k as f64) * rissanen_param_bits;
        let data_bits = -ll_bits;
        InternalMdlCandidate {
            support: supp.to_vec(),
            known_thetas: w,
            residual_mass: 0.0,
            total_bits: model_bits + data_bits,
            model_bits,
            data_bits,
            kind: WinningModelKind::KnownOnly,
        }
    };

    let g_eff = coding_space.max(2 * n_sites + 4);
    let eval_clonal_sublineage = |l: usize| -> Option<InternalMdlCandidate> {
        let cs = evaluate_clonal_sublineage_candidate(
            obs,
            &b_cols[l],
            total_l,
            g_eff,
            rissanen_param_bits,
            rho,
            p_bg,
            params.max_clonal_private_snps,
        )?;
        Some(InternalMdlCandidate {
            support: vec![l],
            known_thetas: vec![1.0],
            residual_mass: 0.0,
            total_bits: cs.total_bits,
            model_bits: cs.model_bits,
            data_bits: cs.data_bits,
            kind: WinningModelKind::ClonalSublineage {
                col: cs.col,
                n_priv: cs.n_priv,
            },
        })
    };

    let eval_with_residual = |supp: &[usize], init_res: f64| -> InternalMdlCandidate {
        let k = supp.len();
        let mut f_col = vec![0.0f64; n_sites];

        let mut cur_known_w = if k == 0 {
            Vec::new()
        } else {
            vec![(1.0 - init_res) / (k as f64); k]
        };
        let mut cur_res_w = if k == 0 {
            1.0
        } else {
            init_res.clamp(0.05, 0.95)
        };
        let mut cur_nu = 0usize;

        for _outer in 0..5 {
            let marginal_idx_bits =
                (log2_binom(g_eff, cur_nu + 1) - log2_binom(g_eff, cur_nu)).max(6.0);

            let mut next_nu = 0usize;
            for (j, (s, &d_eff_j)) in obs.iter().zip(site_d_eff.iter()).enumerate() {
                let mut qj = 0.0;
                for (&kw, &l) in cur_known_w.iter().zip(supp.iter()) {
                    qj += kw * b_cols[l][j];
                }
                let kj = s.alt_count;
                let dj = s.depth;
                if dj == 0 || cur_res_w <= 1e-4 {
                    f_col[j] = 0.0;
                    continue;
                }
                let p0 = p_bg + scale_bg * qj.clamp(0.0, 1.0);
                let cost0 = -beta_binomial_log2_pmf(kj, dj, p0, rho);

                let obs_af = (kj as f64) / (dj as f64);
                let f_plug = ((obs_af - qj) / cur_res_w.max(0.02)).clamp(0.02, 1.0);
                let freq_param_bits = 0.5 * d_eff_j.log2();
                let mut best_f = 0.0;
                let mut best_cost1 = f64::INFINITY;
                for &f_cand in &[
                    f_plug,
                    (f_plug * 0.85).clamp(0.02, 1.0),
                    (f_plug * 1.15).clamp(0.02, 1.0),
                    0.5,
                    1.0,
                ] {
                    let p1 = p_bg + scale_bg * (qj + cur_res_w * f_cand).clamp(0.0, 1.0);
                    let c1 = marginal_idx_bits + freq_param_bits
                        - beta_binomial_log2_pmf(kj, dj, p1, rho);
                    if c1 < best_cost1 {
                        best_cost1 = c1;
                        best_f = f_cand;
                    }
                }
                if best_cost1 < cost0 {
                    f_col[j] = best_f;
                    next_nu += 1;
                } else {
                    f_col[j] = 0.0;
                }
            }
            cur_nu = next_nu;

            if k == 0 {
                cur_res_w = 1.0;
            } else {
                let mut cols: Vec<Vec<f64>> = supp.iter().map(|&l| b_cols[l].clone()).collect();
                cols.push(f_col.clone());
                let max_w: Vec<f64> = supp
                    .iter()
                    .map(|&l| max_zero_col_theta[l])
                    .chain(std::iter::once(1.0))
                    .collect();
                let (w_all, _) = fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg);
                cur_known_w = w_all[..k].to_vec();
                cur_res_w = w_all[k];
            }
        }

        let mut n_u = 0usize;
        let mut freq_bits_sum = 0.0f64;
        for (&fj, &d_eff_j) in f_col.iter().zip(site_d_eff.iter()) {
            if fj > 1e-4 {
                n_u += 1;
                freq_bits_sum += 0.5 * d_eff_j.log2();
            }
        }
        let res_code_bits = if cur_res_w > 1e-4 && n_u > 0 {
            monotone_residual_code_bits_with_header(
                coding_space,
                n_sites,
                n_u,
                freq_bits_sum,
                rissanen_param_bits,
                params.novel_header_bits,
            )
        } else {
            monotone_residual_code_bits_with_header(
                coding_space,
                n_sites,
                0,
                0.0,
                rissanen_param_bits,
                params.novel_header_bits,
            )
        };

        let mut cols: Vec<Vec<f64>> = supp.iter().map(|&l| b_cols[l].clone()).collect();
        cols.push(f_col.clone());
        let max_w: Vec<f64> = supp
            .iter()
            .map(|&l| max_zero_col_theta[l])
            .chain(std::iter::once(1.0))
            .collect();
        let (w_all, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg);

        let model_bits = log2_binom(total_l, k) + (k as f64) * rissanen_param_bits + res_code_bits;
        let data_bits = -ll_bits;

        InternalMdlCandidate {
            support: supp.to_vec(),
            known_thetas: w_all[..k].to_vec(),
            residual_mass: w_all[k],
            total_bits: model_bits + data_bits,
            model_bits,
            data_bits,
            kind: WinningModelKind::WithResidual { f_col, n_u },
        }
    };

    // Step 1: Forward stepwise selection over known lineages `1..=max_support`.
    let mut best_known: Option<InternalMdlCandidate> = None;
    let mut active_supp: Vec<usize> = Vec::new();
    let mut forward_path: Vec<Vec<usize>> = vec![Vec::new()];

    for _step in 0..params.max_support.min(n_lin) {
        let mut best_cand: Option<InternalMdlCandidate> = None;
        for (l, &is_excl) in excluded_zero_col.iter().enumerate() {
            if active_supp.contains(&l) || is_excl {
                continue;
            }
            let mut trial = active_supp.clone();
            trial.push(l);
            let sol = eval_known_support(&trial);
            if trial.len() > 1 && sol.known_thetas.iter().any(|&w| w < params.min_abundance) {
                continue;
            }
            if best_cand
                .as_ref()
                .is_none_or(|b| sol.total_bits < b.total_bits)
            {
                best_cand = Some(sol);
            }
        }
        let Some(cand) = best_cand else { break };
        if best_known
            .as_ref()
            .is_none_or(|b| cand.total_bits + 1e-6 < b.total_bits)
        {
            active_supp = cand.support.clone();
            forward_path.push(active_supp.clone());
            best_known = Some(cand);
        } else {
            break;
        }
    }

    // Backward pruning pass on known-only support
    if let Some(mut bk) = best_known {
        loop {
            if bk.support.len() <= 1 {
                break;
            }
            let mut improved_drop: Option<InternalMdlCandidate> = None;
            for drop_i in 0..bk.support.len() {
                let mut sub = bk.support.clone();
                sub.remove(drop_i);
                let sol = eval_known_support(&sub);
                if sol.total_bits + 1e-6 < bk.total_bits
                    && improved_drop
                        .as_ref()
                        .is_none_or(|d| sol.total_bits < d.total_bits)
                {
                    improved_drop = Some(sol);
                }
            }
            if let Some(better) = improved_drop {
                forward_path.push(better.support.clone());
                bk = better;
            } else {
                break;
            }
        }
        best_known = Some(bk);
    }

    let fallback_l = excluded_zero_col
        .iter()
        .position(|&ex| !ex)
        .unwrap_or(0);
    let mut global_best = best_known.unwrap_or_else(|| eval_known_support(&[fallback_l]));
    for (l, &is_excl) in excluded_zero_col.iter().enumerate() {
        if is_excl {
            continue;
        }
        if let Some(sub_sol) =
            eval_clonal_sublineage(l).filter(|s| s.total_bits + 1e-6 < global_best.total_bits)
        {
            global_best = sub_sol;
        }
    }

    // Step 2: Evaluate residual/novel haplotype candidates
    let mut tested_supps: BTreeSet<Vec<usize>> = BTreeSet::new();
    for mut s in forward_path {
        s.sort_unstable();
        if tested_supps.insert(s.clone()) {
            for &init_r in &[0.25, 0.75] {
                let res_sol = eval_with_residual(&s, init_r);
                if res_sol.residual_mass >= params.min_abundance
                    && res_sol.total_bits + 1e-6 < global_best.total_bits
                {
                    global_best = res_sol;
                }
            }
        }
    }
    if global_best.residual_mass >= params.min_abundance && !global_best.support.is_empty() {
        loop {
            let mut better_res: Option<InternalMdlCandidate> = None;
            for (i, &kw) in global_best.known_thetas.iter().enumerate() {
                if kw < 0.05 {
                    let mut sub = global_best.support.clone();
                    sub.remove(i);
                    let sol =
                        eval_with_residual(&sub, global_best.residual_mass.clamp(0.1, 0.95));
                    if sol.total_bits + 1e-6 < global_best.total_bits
                        && better_res
                            .as_ref()
                            .is_none_or(|b| sol.total_bits < b.total_bits)
                    {
                        better_res = Some(sol);
                    }
                }
            }
            if let Some(br) = better_res {
                global_best = br;
            } else {
                break;
            }
        }
    }

    // Filter out trace numerical noise `< min_abundance` and renormalize post-pruned weights
    let mut filt_supp = Vec::new();
    let mut filt_w_raw = Vec::new();
    for (&l, &th) in global_best.support.iter().zip(global_best.known_thetas.iter()) {
        if th >= params.min_abundance {
            filt_supp.push(l);
            filt_w_raw.push(th);
        }
    }
    let res_raw = if global_best.residual_mass >= params.min_abundance {
        global_best.residual_mass
    } else {
        0.0
    };
    let any_pruned = filt_supp.len() != global_best.support.len()
        || ((res_raw == 0.0) != (global_best.residual_mass == 0.0));

    let (final_cols, final_max_w, w_exact, n_residual_sites) = match &global_best.kind {
        WinningModelKind::ClonalSublineage { col, n_priv } if filt_supp.len() == 1 => {
            (vec![col.clone()], vec![1.0], vec![1.0], *n_priv)
        }
        WinningModelKind::WithResidual { f_col, n_u } if res_raw > 0.0 => {
            let mut cols: Vec<Vec<f64>> = filt_supp.iter().map(|&l| b_cols[l].clone()).collect();
            cols.push(f_col.clone());
            let max_w: Vec<f64> = filt_supp
                .iter()
                .map(|&l| max_zero_col_theta[l])
                .chain(std::iter::once(1.0))
                .collect();
            let w_ex = if filt_supp.is_empty() {
                vec![1.0]
            } else if any_pruned {
                fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg).0
            } else {
                let tot: f64 = filt_w_raw.iter().sum::<f64>() + res_raw;
                let mut v: Vec<f64> = filt_w_raw.iter().map(|&x| x / tot).collect();
                v.push(res_raw / tot);
                v
            };
            (cols, max_w, w_ex, *n_u)
        }
        _ => {
            let cols: Vec<Vec<f64>> = filt_supp.iter().map(|&l| b_cols[l].clone()).collect();
            let max_w: Vec<f64> = filt_supp.iter().map(|&l| max_zero_col_theta[l]).collect();
            let w_ex = if cols.is_empty() {
                Vec::new()
            } else if any_pruned {
                fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg).0
            } else {
                let tot: f64 = filt_w_raw.iter().sum();
                if tot > 0.0 {
                    filt_w_raw.iter().map(|&x| x / tot).collect()
                } else {
                    filt_w_raw.clone()
                }
            };
            (cols, max_w, w_ex, 0)
        }
    };

    // Hoisted ONCE on the final post-pruned, renormalized winning model (`H5`)!
    let solver_kkt_gap =
        compute_simplex_kkt_gap(obs, &final_cols, &final_max_w, &w_exact, rho, p_bg);
    let alt_competitors: Vec<&[f64]> = if final_cols.len() == 1 && filt_supp.len() == 1 {
        let sel = filt_supp[0];
        (0..n_lin)
            .filter(|&c| c != sel && !excluded_zero_col[c])
            .map(|c| b_cols[c].as_slice())
            .collect()
    } else {
        Vec::new()
    };
    let mut known_cis = compute_abundance_cis(
        obs,
        &final_cols,
        &final_max_w,
        &w_exact,
        filt_supp.len(),
        &alt_competitors,
        rho,
        p_bg,
    );

    let k_known = filt_supp.len();
    let known_thetas: Vec<f64> = w_exact[..k_known]
        .iter()
        .map(|&x| (x * 1e4).round() / 1e4)
        .collect();
    for (ci, &th) in known_cis.iter_mut().zip(known_thetas.iter()) {
        ci[0] = ci[0].min(th);
        ci[1] = ci[1].max(th);
    }
    let residual_mass = if res_raw > 0.0 && w_exact.len() > k_known {
        (w_exact[k_known] * 1e4).round() / 1e4
    } else {
        0.0
    };

    MdlSolution {
        support: filt_supp,
        known_thetas,
        known_cis,
        residual_mass,
        n_residual_sites: if residual_mass == 0.0
            && !matches!(global_best.kind, WinningModelKind::ClonalSublineage { .. })
        {
            0
        } else {
            n_residual_sites
        },
        total_bits: global_best.total_bits,
        model_bits: global_best.model_bits,
        data_bits: global_best.data_bits,
        solver_kkt_gap,
    }
}

struct ContigDemixOutcome {
    filt_obs: Vec<SiteObs>,
    rep_support: Vec<usize>,
    known_thetas: Vec<f64>,
    residual_mass: f64,
    n_residual_sites: usize,
    total_bits: f64,
    model_bits: f64,
    data_bits: f64,
    abundances: Vec<AbundanceEstimate>,
    identifiability: ContigIdentifiability,
    insufficient_coverage: bool,
}

fn eval_fixed_support_bits_for_margin(
    matrix: &ContigBarcodeMatrix,
    obs: &[SiteObs],
    rho: f64,
    params: &DemixParams,
    supp: &[usize],
    residual_hint: f64,
    allow_clonal_sublineage: bool,
) -> f64 {
    let total_l = matrix
        .total_lineages_searched
        .max(matrix.lineages.len())
        .max(1);
    let n_lin = matrix.lineages.len();
    let n_sites = obs.len();
    if n_sites == 0 || n_lin == 0 {
        return 0.0;
    }
    let coding_space = ((matrix.coding_end.saturating_sub(matrix.coding_start) + 1) as usize)
        .max(n_sites)
        .max(100);
    let g_eff = coding_space.max(2 * n_sites + 4);
    let p_bg = params.background_error.clamp(5e-4, 0.02);
    let site_d_eff: Vec<f64> = obs
        .iter()
        .map(|s| {
            let d = s.depth as f64;
            (d / (1.0 + (d - 1.0).max(0.0) * rho)).max(4.0)
        })
        .collect();
    let n_eff_obs: f64 = site_d_eff.iter().sum::<f64>().max(16.0);
    let rissanen_param_bits = 0.5 * n_eff_obs.log2();

    let mut b_cols = vec![vec![0.0f64; n_sites]; n_lin];
    for (j, s) in obs.iter().enumerate() {
        for &l_idx in &s.lineage_indices {
            if l_idx < n_lin {
                b_cols[l_idx][j] = 1.0;
            }
        }
    }
    let cols: Vec<Vec<f64>> = supp.iter().map(|&l| b_cols[l].clone()).collect();
    let max_w = vec![1.0f64; supp.len()];
    let (_, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg);
    let k = supp.len();
    let mut best_bits = log2_binom(total_l, k) + (k as f64) * rissanen_param_bits - ll_bits;

    if allow_clonal_sublineage && k == 1 && residual_hint <= 1e-4 {
        let l = supp[0];
        if let Some(cs) = evaluate_clonal_sublineage_candidate(
            obs,
            &b_cols[l],
            total_l,
            g_eff,
            rissanen_param_bits,
            rho,
            p_bg,
            params.max_clonal_private_snps,
        ) {
            best_bits = best_bits.min(cs.total_bits);
        }
    }
    best_bits
}

fn solve_contig_with_identifiability(
    matrix: &ContigBarcodeMatrix,
    raw_obs: &[SiteObs],
    rho: f64,
    coverage_assumed_from_median: bool,
    params: &DemixParams,
) -> ContigDemixOutcome {
    use crate::pack::LineageEntry;

    let total_barcode_sites = matrix.sites.len().max(raw_obs.len());
    let mut raw_lookup: HashMap<(u32, char), (u32, u32)> = HashMap::new();
    for s in raw_obs {
        raw_lookup.insert((s.pos, s.alt_base), (s.raw_depth.max(s.depth), s.depth));
    }

    let filt_obs: Vec<SiteObs> = raw_obs
        .iter()
        .filter(|s| s.depth >= params.min_site_depth)
        .cloned()
        .collect();
    let covered_barcode_sites = filt_obs.len();

    let mut primer_masked_barcode_sites = 0usize;
    let mut dropout_barcode_sites = 0usize;
    if !matrix.sites.is_empty() {
        for ms in &matrix.sites {
            let (raw_dp, unm_dp) = raw_lookup
                .get(&(ms.pos, ms.alt_base))
                .copied()
                .unwrap_or((0, 0));
            if unm_dp < params.min_site_depth {
                if raw_dp >= params.min_site_depth {
                    primer_masked_barcode_sites += 1;
                } else {
                    dropout_barcode_sites += 1;
                }
            }
        }
    } else {
        for s in raw_obs {
            if s.depth < params.min_site_depth {
                if s.raw_depth.max(s.depth) >= params.min_site_depth {
                    primer_masked_barcode_sites += 1;
                } else {
                    dropout_barcode_sites += 1;
                }
            }
        }
    }

    let catalog_total = matrix.lineages.len();
    let min_req_sites = if total_barcode_sites >= 5 {
        5
    } else {
        total_barcode_sites.max(1)
    };
    if covered_barcode_sites < min_req_sites || catalog_total == 0 {
        let mut drop_lins: Vec<String> = matrix
            .lineages
            .iter()
            .flat_map(|l| {
                if l.member_profiles.is_empty() {
                    vec![l.id.clone()]
                } else {
                    l.member_profiles.clone()
                }
            })
            .collect();
        drop_lins.sort();
        drop_lins.dedup();
        return ContigDemixOutcome {
            filt_obs,
            rep_support: Vec::new(),
            known_thetas: Vec::new(),
            residual_mass: 0.0,
            n_residual_sites: 0,
            total_bits: 0.0,
            model_bits: 0.0,
            data_bits: 0.0,
            abundances: Vec::new(),
            identifiability: ContigIdentifiability {
                status: "INSUFFICIENT_BARCODE_COVERAGE".to_string(),
                covered_barcode_sites,
                total_barcode_sites,
                primer_masked_barcode_sites,
                dropout_barcode_sites,
                coverage_assumed_from_median,
                catalog_lineages_total: catalog_total,
                distinct_covered_classes: 0,
                dropout_unidentifiable_lineages: drop_lins,
                support_gram_condition_number: None,
                solver_kkt_gap: 0.0,
                solver_converged: false,
            },
            insufficient_coverage: true,
        };
    }

    // Step 1 (Pre-Solve Quotient): Partition catalog lineages by exact signature over `filt_obs`,
    // tracking `n_dropped_entries` (`LineageEntry` count) distinctly from expanded `member_profiles`.
    let mut dropout_unidentifiable: Vec<String> = Vec::new();
    let mut n_dropped_entries = 0usize;
    let mut sig_to_cidx: HashMap<(bool, Vec<u8>), usize> = HashMap::new();
    let mut class_lins: Vec<Vec<usize>> = Vec::new();
    let mut class_sigs: Vec<Vec<u8>> = Vec::new();
    let mut l_to_cidx: Vec<Option<usize>> = vec![None; catalog_total];

    for (l, lin_entry) in matrix.lineages.iter().enumerate() {
        let sig: Vec<u8> = filt_obs
            .iter()
            .map(|s| u8::from(s.lineage_indices.contains(&l)))
            .collect();
        let usable_defs = sig.iter().filter(|&&b| b == 1).count();
        let total_defs = lin_entry.n_defining_alleles;
        if total_defs > 0 && usable_defs == 0 {
            n_dropped_entries += 1;
            if lin_entry.member_profiles.is_empty() {
                dropout_unidentifiable.push(lin_entry.id.clone());
            } else {
                dropout_unidentifiable.extend(lin_entry.member_profiles.iter().cloned());
            }
            continue;
        }
        let key = (total_defs == 0, sig.clone());
        let cidx = if let Some(&existing) = sig_to_cidx.get(&key) {
            existing
        } else {
            let next = class_lins.len();
            sig_to_cidx.insert(key, next);
            class_lins.push(Vec::new());
            class_sigs.push(sig);
            next
        };
        class_lins[cidx].push(l);
        l_to_cidx[l] = Some(cidx);
    }
    dropout_unidentifiable.sort();
    dropout_unidentifiable.dedup();

    let n_cls = class_lins.len();
    if n_cls == 0 {
        return ContigDemixOutcome {
            filt_obs,
            rep_support: Vec::new(),
            known_thetas: Vec::new(),
            residual_mass: 0.0,
            n_residual_sites: 0,
            total_bits: 0.0,
            model_bits: 0.0,
            data_bits: 0.0,
            abundances: Vec::new(),
            identifiability: ContigIdentifiability {
                status: "INSUFFICIENT_BARCODE_COVERAGE".to_string(),
                covered_barcode_sites,
                total_barcode_sites,
                primer_masked_barcode_sites,
                dropout_barcode_sites,
                coverage_assumed_from_median,
                catalog_lineages_total: catalog_total,
                distinct_covered_classes: 0,
                dropout_unidentifiable_lineages: dropout_unidentifiable,
                support_gram_condition_number: None,
                solver_kkt_gap: 0.0,
                solver_converged: false,
            },
            insufficient_coverage: true,
        };
    }

    struct ClassMeta {
        rep_l: usize,
        display_id: String,
        eq_id: String,
        member_lineages: Vec<String>,
        is_degenerate: bool,
        eggman_cw: Option<String>,
        usable_defs: usize,
        total_defs: usize,
        collapsed_because: Vec<CollapsedMarkerReason>,
    }

    let mut q_lineages: Vec<LineageEntry> = Vec::with_capacity(n_cls);
    let mut class_meta: Vec<ClassMeta> = Vec::with_capacity(n_cls);

    for (cidx, lins) in class_lins.iter().enumerate() {
        let rep_l = lins[0];
        let mut members: Vec<String> = Vec::new();
        for &l in lins {
            if matrix.lineages[l].member_profiles.is_empty() {
                members.push(matrix.lineages[l].id.clone());
            } else {
                members.extend(matrix.lineages[l].member_profiles.iter().cloned());
            }
        }
        if lins.len() > 1 {
            members.sort();
        }
        members.dedup();

        let eq_id = equivalence_class_id_for_members(&members);
        let display_id = if lins.len() == 1 {
            matrix.lineages[rep_l].id.clone()
        } else if members.len() <= 3 {
            members.join(" | ")
        } else {
            format!("{} (+{} indistinguishable)", members[0], members.len() - 1)
        };
        let is_degenerate = members.len() > 1;
        let first_cw = matrix.lineages[rep_l].eggman_crosswalk.clone();
        let eggman_cw = if lins
            .iter()
            .all(|&l| matrix.lineages[l].eggman_crosswalk == first_cw)
        {
            first_cw
        } else {
            None
        };
        let usable_defs = class_sigs[cidx].iter().filter(|&&b| b == 1).count();
        let total_defs = lins
            .iter()
            .map(|&l| matrix.lineages[l].n_defining_alleles)
            .max()
            .unwrap_or(0);

        let mut collapsed_because = Vec::new();
        if lins.len() >= 2 {
            let mut by_pos: BTreeMap<u32, CollapsedMarkerReason> = BTreeMap::new();
            for ms in &matrix.sites {
                let n_carry = lins
                    .iter()
                    .filter(|&&l| ms.lineage_indices.contains(&l))
                    .count();
                if n_carry > 0 && n_carry < lins.len() {
                    let (raw_dp, unm_dp) = raw_lookup
                        .get(&(ms.pos, ms.alt_base))
                        .copied()
                        .unwrap_or((0, 0));
                    let reason = if raw_dp >= params.min_site_depth {
                        "primer_footprint_masked".to_string()
                    } else {
                        "amplicon_dropout".to_string()
                    };
                    by_pos.entry(ms.pos).or_insert(CollapsedMarkerReason {
                        pos: ms.pos,
                        reason,
                        raw_depth: raw_dp,
                        unmasked_depth: unm_dp,
                    });
                }
            }
            collapsed_because = by_pos.into_values().collect();
        }

        q_lineages.push(LineageEntry {
            id: display_id.clone(),
            category: matrix.lineages[rep_l].category.clone(),
            eggman_crosswalk: eggman_cw.clone(),
            member_profiles: members.clone(),
            n_defining_alleles: total_defs,
        });
        class_meta.push(ClassMeta {
            rep_l,
            display_id,
            eq_id,
            member_lineages: members,
            is_degenerate,
            eggman_cw,
            usable_defs,
            total_defs,
            collapsed_because,
        });
    }

    let q_filt_obs: Vec<SiteObs> = filt_obs
        .iter()
        .map(|s| {
            let mut q_idxs: Vec<usize> = s
                .lineage_indices
                .iter()
                .filter_map(|&l| l_to_cidx.get(l).and_then(|&x| x))
                .collect();
            q_idxs.sort_unstable();
            q_idxs.dedup();
            SiteObs {
                pos: s.pos,
                ref_base: s.ref_base,
                alt_base: s.alt_base,
                alt_count: s.alt_count,
                depth: s.depth,
                raw_depth: s.raw_depth,
                lineage_indices: q_idxs,
            }
        })
        .collect();

    let q_matrix = ContigBarcodeMatrix {
        contig: matrix.contig.clone(),
        length: matrix.length,
        coding_start: matrix.coding_start,
        coding_end: matrix.coding_end,
        total_lineages_searched: matrix.total_lineages_searched.max(catalog_total).max(1),
        invariant_coding_sites: matrix.invariant_coding_sites,
        lineages: q_lineages,
        sites: Vec::new(),
    };

    // Step 2: Run pure Beta-Binomial MDL deconvolution over unique covered-site classes
    let sol = solve_contig_mdl(&q_matrix, &q_filt_obs, rho, params);

    // Step 3 (Post-Solve Diagnostics): Fisher-weighted Gram condition number + near-tie swap margins
    let site_d_eff: Vec<f64> = q_filt_obs
        .iter()
        .map(|s| {
            let d = s.depth as f64;
            (d / (1.0 + (d - 1.0).max(0.0) * rho)).max(4.0)
        })
        .collect();

    let nonzero_supp: Vec<usize> = sol
        .support
        .iter()
        .copied()
        .filter(|&c| class_meta[c].usable_defs > 0)
        .collect();
    let gram_cond = if nonzero_supp.is_empty() {
        if !sol.support.is_empty() {
            Some(1.0)
        } else {
            None
        }
    } else if nonzero_supp.len() == 1 {
        Some(1.0)
    } else {
        let r = nonzero_supp.len();
        let mut g_mat = vec![vec![0.0f64; r]; r];
        for (a, &ca) in nonzero_supp.iter().enumerate() {
            for (b, &cb) in nonzero_supp.iter().enumerate() {
                let mut acc = 0.0f64;
                for ((&sa, &sb), &deff) in class_sigs[ca]
                    .iter()
                    .zip(class_sigs[cb].iter())
                    .zip(site_d_eff.iter())
                {
                    if sa == 1 && sb == 1 {
                        acc += deff;
                    }
                }
                g_mat[a][b] = acc;
            }
        }
        let mut r_mat = vec![vec![0.0f64; r]; r];
        for (a, r_row) in r_mat.iter_mut().enumerate() {
            for (b, cell) in r_row.iter_mut().enumerate() {
                let denom = (g_mat[a][a] * g_mat[b][b]).sqrt().max(1e-18);
                *cell = g_mat[a][b] / denom;
            }
        }
        let eigs = symmetric_eigenvalues_jacobi(r_mat);
        let l_max = eigs.iter().copied().fold(0.0f64, f64::max);
        let l_min = eigs.iter().copied().fold(f64::INFINITY, f64::min).max(1e-12);
        Some(((l_max / l_min) * 1e4).round() / 1e4)
    };

    let non_zero_cls: Vec<usize> = (0..n_cls)
        .filter(|&c| class_meta[c].total_defs > 0)
        .collect();
    let mut zero_cls_excluded = false;
    if non_zero_cls.len() >= 3 && non_zero_cls.len() < n_cls {
        let mut trunk_refs = Vec::new();
        for (j, s) in q_filt_obs.iter().enumerate() {
            if s.depth < 20 {
                continue;
            }
            let carriers = non_zero_cls
                .iter()
                .filter(|&&c| class_sigs[c][j] == 1)
                .count();
            if carriers == non_zero_cls.len() {
                trunk_refs.push((1.0 - (s.alt_count as f64) / (s.depth as f64)).clamp(0.0, 1.0));
            }
        }
        if !trunk_refs.is_empty() {
            trunk_refs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            if trunk_refs[trunk_refs.len() / 2] < 0.05 {
                zero_cls_excluded = true;
            }
        }
    }

    let mut abundances: Vec<AbundanceEstimate> = Vec::with_capacity(sol.support.len());
    let mut any_selected_degenerate = false;
    let mut any_near_tie = false;

    for (i, &c_sel) in sol.support.iter().enumerate() {
        let meta = &class_meta[c_sel];
        if meta.is_degenerate {
            any_selected_degenerate = true;
        }
        let mut near_ties: Vec<NearTieCompetitor> = Vec::new();
        if sol.residual_mass <= 1e-4 {
            for (c_alt, alt_meta) in class_meta.iter().enumerate() {
                if sol.support.contains(&c_alt) {
                    continue;
                }
                if alt_meta.total_defs == 0 && zero_cls_excluded {
                    continue;
                }
                let mut dist_pos = Vec::new();
                let mut eff_dp = 0.0f64;
                for (((&s_sel, &s_alt), obs_j), &deff_j) in class_sigs[c_sel]
                    .iter()
                    .zip(class_sigs[c_alt].iter())
                    .zip(q_filt_obs.iter())
                    .zip(site_d_eff.iter())
                {
                    if s_sel != s_alt {
                        dist_pos.push(obs_j.pos);
                        eff_dp += deff_j;
                    }
                }
                dist_pos.sort_unstable();
                dist_pos.dedup();
                let d_ham = dist_pos.len();
                let mut swapped = sol.support.clone();
                swapped[i] = c_alt;
                let alt_bits = eval_fixed_support_bits_for_margin(
                    &q_matrix,
                    &q_filt_obs,
                    rho,
                    params,
                    &swapped,
                    sol.residual_mass,
                    sol.support.len() == 1,
                );
                let delta_bits = (alt_bits - sol.total_bits).max(0.0);
                if d_ham <= 2 || delta_bits < 10.0 {
                    near_ties.push(NearTieCompetitor {
                        equivalence_class_id: alt_meta.eq_id.clone(),
                        member_lineages: alt_meta.member_lineages.clone(),
                        covered_hamming_distance: d_ham,
                        distinguishing_positions: dist_pos,
                        effective_distinguishing_depth: (eff_dp * 100.0).round() / 100.0,
                        delta_mdl_bits: (delta_bits * 100.0).round() / 100.0,
                    });
                }
            }
            near_ties.sort_by(|a, b| {
                a.delta_mdl_bits
                    .partial_cmp(&b.delta_mdl_bits)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then_with(|| a.covered_hamming_distance.cmp(&b.covered_hamming_distance))
            });
            near_ties.truncate(3);
        }
        if !near_ties.is_empty() {
            any_near_tie = true;
        }
        abundances.push(AbundanceEstimate {
            lineage: meta.display_id.clone(),
            equivalence_class_id: meta.eq_id.clone(),
            member_lineages: meta.member_lineages.clone(),
            is_degenerate_class: meta.is_degenerate,
            eggman_crosswalk: meta.eggman_cw.clone(),
            theta: sol.known_thetas[i],
            ci: sol.known_cis[i],
            usable_defining_sites: meta.usable_defs,
            total_defining_sites: meta.total_defs,
            collapsed_because: meta.collapsed_because.clone(),
            near_tie_competitors: near_ties,
        });
    }
    abundances.sort_by(|a, b| {
        b.theta
            .partial_cmp(&a.theta)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let active_catalog = catalog_total.saturating_sub(n_dropped_entries);
    let id_status = if any_selected_degenerate || n_cls < active_catalog {
        "DEGENERATE_EQUIVALENCE_CLASSES"
    } else if any_near_tie {
        "NEAR_TIE_WARNING"
    } else {
        "IDENTIFIABLE"
    };
    let solver_converged = sol.solver_kkt_gap < 1e-2;
    let rep_support: Vec<usize> = sol.support.iter().map(|&c| class_meta[c].rep_l).collect();

    ContigDemixOutcome {
        filt_obs,
        rep_support,
        known_thetas: sol.known_thetas,
        residual_mass: sol.residual_mass,
        n_residual_sites: sol.n_residual_sites,
        total_bits: sol.total_bits,
        model_bits: sol.model_bits,
        data_bits: sol.data_bits,
        abundances,
        identifiability: ContigIdentifiability {
            status: id_status.to_string(),
            covered_barcode_sites,
            total_barcode_sites,
            primer_masked_barcode_sites,
            dropout_barcode_sites,
            coverage_assumed_from_median,
            catalog_lineages_total: catalog_total,
            distinct_covered_classes: n_cls,
            dropout_unidentifiable_lineages: dropout_unidentifiable,
            support_gram_condition_number: gram_cond,
            solver_kkt_gap: sol.solver_kkt_gap,
            solver_converged,
        },
        insufficient_coverage: false,
    }
}

/// Rank candidate parental lineages for `cis/trans` phasing by F1/Jaccard barcode concordance on
/// 5' and 3' halves of the contig PLUS residual `af >= 0.25` non-primary allele matching (`H7a`),
/// recovering internal `A -> B -> A` Spike-swap donors that do not dominate either genome half.
fn top_two_allele_matching_lineages(matrix: &ContigBarcodeMatrix, obs: &[SiteObs]) -> Vec<usize> {
    let n_lin = matrix.lineages.len();
    if n_lin <= 1 {
        return (0..n_lin).collect();
    }
    let mid_pos = matrix.coding_start.midpoint(matrix.coding_end);
    let mut best_5p = (0usize, -1.0f64);
    let mut best_3p = (0usize, -1.0f64);
    let mut full_scores: Vec<(usize, f64)> = Vec::with_capacity(n_lin);

    for l in 0..n_lin {
        let mut tp_5 = 0.0;
        let mut fp_5 = 0.0;
        let mut fn_5 = 0.0;
        let mut tp_3 = 0.0;
        let mut fp_3 = 0.0;
        let mut fn_3 = 0.0;

        for s in obs {
            if s.depth < 10 || s.lineage_indices.is_empty() {
                continue;
            }
            let af = (s.alt_count as f64) / (s.depth as f64);
            let carries = s.lineage_indices.binary_search(&l).is_ok();
            let (tp, fp, fneg) = if s.pos <= mid_pos {
                (&mut tp_5, &mut fp_5, &mut fn_5)
            } else {
                (&mut tp_3, &mut fp_3, &mut fn_3)
            };
            if carries {
                *tp += af;
                *fneg += 1.0 - af;
            } else if af >= 0.25 {
                *fp += af;
            }
        }
        let j5 = (tp_5 + 0.5) / (tp_5 + fp_5 + fn_5 + 1.0);
        let j3 = (tp_3 + 0.5) / (tp_3 + fp_3 + fn_3 + 1.0);
        let j_full = (tp_5 + tp_3 + 0.5) / (tp_5 + tp_3 + fp_5 + fp_3 + fn_5 + fn_3 + 1.0);
        if j5 > best_5p.1 {
            best_5p = (l, j5);
        }
        if j3 > best_3p.1 {
            best_3p = (l, j3);
        }
        full_scores.push((l, j_full));
    }

    full_scores.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
    let best_primary = full_scores[0].0;

    // Secondary donor ranking over residual `af >= 0.25` barcode sites NOT carried by `best_primary` (`H7a`)
    let mut best_residual: Option<(usize, f64)> = None;
    for l in 0..n_lin {
        if l == best_primary {
            continue;
        }
        let mut res_tp = 0.0f64;
        let mut res_fn = 0.0f64;
        let mut res_fp = 0.0f64;
        for s in obs {
            if s.depth < 10
                || s.lineage_indices.is_empty()
                || s.lineage_indices.binary_search(&best_primary).is_ok()
            {
                continue;
            }
            let af = (s.alt_count as f64) / (s.depth as f64);
            let carries = s.lineage_indices.binary_search(&l).is_ok();
            if af >= 0.25 {
                if carries {
                    res_tp += af;
                } else {
                    res_fn += af;
                }
            } else if carries {
                res_fp += (1.0 - af) * 0.25;
            }
        }
        if res_tp >= 0.5 {
            let score = res_tp / (res_tp + res_fn + res_fp + 0.5);
            if best_residual.is_none_or(|(_, prev)| score > prev) {
                best_residual = Some((l, score));
            }
        }
    }

    let mut out = Vec::new();
    let mut push_unique = |cand: usize| {
        if !out.contains(&cand) && out.len() < 4 {
            out.push(cand);
        }
    };
    push_unique(best_primary);
    if let Some((res_l, _)) = best_residual {
        push_unique(res_l);
    }
    push_unique(best_5p.0);
    push_unique(best_3p.0);
    push_unique(full_scores[1].0);
    out
}

fn evaluate_constellation_concordance(
    expected_segments: &[String],
    per_seg: &[SegmentMixtureResult],
    constellations: &[ConstellationMapEntry],
) -> SegmentConcordance {
    let valid_segs: Vec<&SegmentMixtureResult> = per_seg
        .iter()
        .filter(|s| s.identifiability.status != "INSUFFICIENT_BARCODE_COVERAGE")
        .collect();
    let mut dom_donors = BTreeMap::new();
    let mut dom_thetas = BTreeMap::new();
    let evaluated_names: BTreeSet<&str> = valid_segs.iter().map(|s| s.segment.as_str()).collect();
    let segments_missing: Vec<String> = expected_segments
        .iter()
        .filter(|s| !evaluated_names.contains(s.as_str()))
        .cloned()
        .collect();
    let mut all_single = !valid_segs.is_empty() && segments_missing.is_empty();

    for seg in &valid_segs {
        let active_n = seg.abundances.len() + usize::from(seg.residual_mass >= 0.10);
        if active_n != 1 || seg.verdict == CisTransVerdict::SampleMixture {
            all_single = false;
        }
        if let Some(top) = seg.abundances.first() {
            dom_donors.insert(seg.segment.clone(), top.lineage.clone());
            dom_thetas.insert(seg.segment.clone(), top.theta);
        } else if seg.residual_mass > 0.0 {
            dom_donors.insert(seg.segment.clone(), "NOVEL_RESIDUAL".to_string());
            dom_thetas.insert(seg.segment.clone(), seg.residual_mass);
        }
    }

    let seg_by_name: BTreeMap<&str, &SegmentMixtureResult> = valid_segs
        .iter()
        .map(|&s| (s.segment.as_str(), s))
        .collect();
    let mut matched_geno: Option<String> = None;
    if all_single && segments_missing.is_empty() && dom_donors.len() == expected_segments.len() {
        for ce in constellations {
            let ok = expected_segments.iter().all(|seg_name| {
                let Some(exp_donor) = ce.segment_donors.get(seg_name) else {
                    return false;
                };
                let Some(sr) = seg_by_name.get(seg_name.as_str()) else {
                    return false;
                };
                sr.abundances
                    .first()
                    .is_some_and(|top| top.member_lineages.iter().any(|m| m == exp_donor))
            });
            if ok {
                matched_geno = Some(ce.genotype_label.clone());
                break;
            }
        }
    }

    let mut common_donors: Option<BTreeSet<&str>> = None;
    for seg in &valid_segs {
        if let Some(top) = seg.abundances.first() {
            let mset: BTreeSet<&str> = top.member_lineages.iter().map(|s| s.as_str()).collect();
            common_donors = Some(match common_donors {
                None => mset,
                Some(prev) => prev.intersection(&mset).copied().collect(),
            });
        }
    }
    let has_single_common_donor = common_donors.as_ref().is_some_and(|s| !s.is_empty());

    let is_unlisted_reassortant = all_single
        && segments_missing.is_empty()
        && matched_geno.is_none()
        && !has_single_common_donor;

    let summary = if !segments_missing.is_empty() {
        "PARTIAL_SEGMENT_COVERAGE".to_string()
    } else if !all_single {
        "MULTI_GENOTYPE_SAMPLE_MIXTURE_OR_NOVEL".to_string()
    } else if let Some(ref g) = matched_geno {
        if has_single_common_donor {
            format!("CONCORDANT_PURE_CONSTELLATION:{}", g)
        } else {
            format!("CERTIFIED_REASSORTANT_CONSTELLATION:{}", g)
        }
    } else if is_unlisted_reassortant {
        "NOVEL_INTER_SEGMENT_REASSORTANT".to_string()
    } else {
        "CONCORDANT_SINGLE_DONOR".to_string()
    };

    SegmentConcordance {
        n_segments_expected: expected_segments.len(),
        segments_evaluated: valid_segs.len(),
        segments_missing,
        all_segments_single_dominant: all_single,
        dominant_donors_by_segment: dom_donors,
        dominant_thetas_by_segment: dom_thetas,
        matched_compendium_genotype: matched_geno,
        is_unlisted_reassortant,
        concordance_summary: summary,
    }
}

/// Detect direct `trans` mixture co-segregation across intermediate-AF barcode sites when a known
/// lineage co-occurs with a novel/residual haplotype, applying trans BH-FDR `q < 0.01`.
fn count_residual_trans_pairs(
    obs: &[SiteObs],
    pair_obs: Option<&PairBaseObsMap>,
    min_pair_depth: u32,
) -> usize {
    let Some(pmap) = pair_obs else {
        return 0;
    };
    let poly: Vec<&SiteObs> = obs
        .iter()
        .filter(|s| {
            if s.depth < 20 {
                return false;
            }
            let af = (s.alt_count as f64) / (s.depth as f64);
            (0.18..=0.82).contains(&af)
        })
        .collect();
    let mut n_spanned = 0usize;
    let mut cand_pvals: Vec<f64> = Vec::new();
    for (i, &pi) in poly.iter().enumerate() {
        for &pj in &poly[(i + 1)..] {
            if pi.pos == pj.pos {
                continue;
            }
            let (s1, s2) = if pi.pos < pj.pos {
                (pi, pj)
            } else {
                (pj, pi)
            };
            let Some(m) = pmap.get(&(s1.pos, s2.pos)) else {
                continue;
            };
            let n11 = m.get(&(s1.ref_base, s2.ref_base)).copied().unwrap_or(0);
            let n12 = m.get(&(s1.ref_base, s2.alt_base)).copied().unwrap_or(0);
            let n21 = m.get(&(s1.alt_base, s2.ref_base)).copied().unwrap_or(0);
            let n22 = m.get(&(s1.alt_base, s2.alt_base)).copied().unwrap_or(0);
            let tot = n11 + n12 + n21 + n22;
            if tot < min_pair_depth {
                continue;
            }
            n_spanned += 1;
            let non_deg =
                (n11 + n12) > 0 && (n21 + n22) > 0 && (n11 + n21) > 0 && (n12 + n22) > 0;
            if !non_deg {
                continue;
            }
            let (pf, lor) = crate::stats::fisher_exact_2x2(n11, n12, n21, n22);
            let min_diag_ok =
                (n11 as f64) >= 0.02 * (tot as f64) && (n22 as f64) >= 0.02 * (tot as f64);
            let min_off_ok =
                (n12 as f64) >= 0.02 * (tot as f64) && (n21 as f64) >= 0.02 * (tot as f64);
            if pf < 0.01
                && ((n11 >= 3 && n22 >= 3 && min_diag_ok && lor > 1.0)
                    || (n12 >= 3 && n21 >= 3 && min_off_ok && lor < -1.0))
            {
                cand_pvals.push(pf);
            }
        }
    }
    cand_pvals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    bh_fdr_trans_accepted_count(&cand_pvals, n_spanned)
}

/// Run deconvolution from pre-collected per-contig `SiteObs` + optional fragment co-occurrence tables.
#[allow(clippy::too_many_arguments)]
pub fn demix_from_observations(
    run_id: &str,
    sidecar: &BarcodeSidecar,
    obs_by_contig: &BTreeMap<String, Vec<SiteObs>>,
    pair_obs_by_contig: Option<&ContigPairBaseObsMap>,
    rho_hat: f64,
    primer_scheme_inferred: &str,
    library_structure_inferred: &str,
    mask_policy: &str,
    coverage_assumed_from_median: bool,
    params: &DemixParams,
) -> Result<SampleMixtureResult> {
    let rho = params.override_rho.unwrap_or_else(|| {
        if library_structure_inferred == "tiled_amplicon" {
            // Tiled-amplicon PCR libraries exhibit inter-amplicon pool amplification dispersion
            // across polymorphic barcode loci (`IVAR_DEFECTS.md` §4.4); whole-segment (`segment_end_amplicon`)
            // and shotgun libraries retain empirical `rho_hat` (`H6`).
            rho_hat.max(0.025)
        } else {
            rho_hat
        }
    });
    let prov = MixtureProvenance {
        workflow_trs_id: None,
        workflow_version: None,
        invocation_id: None,
        tool_name: "bircon".to_string(),
        tool_version: env!("CARGO_PKG_VERSION").to_string(),
        profile_pack: sidecar.provenance.profile_pack.clone(),
        pack_version: sidecar.provenance.pack_version.clone(),
        snapshot_date: sidecar.provenance.snapshot_date.clone(),
        designation_release: sidecar.provenance.designation_release.clone(),
        usher_tree_date: sidecar.provenance.usher_tree_date.clone(),
        barcode_matrix_sha256: sidecar.provenance.matrix_sha256.clone(),
        primer_scheme_inferred: primer_scheme_inferred.to_string(),
        mask_policy: mask_policy.to_string(),
        min_mapq: if mask_policy == "table_input" {
            None
        } else {
            Some(params.min_mapq)
        },
    };

    if !sidecar.is_segmented {
        let Some(cmat) = sidecar.contigs.first() else {
            bail!("Sidecar has zero contigs");
        };
        let empty_vec = Vec::new();
        let raw_obs = obs_by_contig
            .get(&cmat.contig)
            .or_else(|| {
                let canon = canonical_contig_alias_names(
                    &cmat.contig,
                    obs_by_contig.keys().map(|s| s.as_str()),
                );
                obs_by_contig.get(&canon)
            })
            .unwrap_or(&empty_vec);
        let out = solve_contig_with_identifiability(
            cmat,
            raw_obs,
            rho,
            coverage_assumed_from_median,
            params,
        );

        let has_multi_or_novel = out
            .known_thetas
            .iter()
            .filter(|&&th| th >= 0.025)
            .count()
            >= 2
            || out.residual_mass >= 0.15;
        let p_obs = pair_obs_by_contig.and_then(|m| {
            m.get(&cmat.contig).or_else(|| {
                let canon =
                    canonical_contig_alias_names(&cmat.contig, m.keys().map(|s| s.as_str()));
                m.get(&canon)
            })
        });
        let mut phasing_cands: Vec<usize> = out
            .rep_support
            .iter()
            .zip(out.known_thetas.iter())
            .filter_map(|(&l, &th)| (th >= 0.025).then_some(l))
            .collect();
        if has_multi_or_novel || out.n_residual_sites > 0 || p_obs.is_some() {
            for l in top_two_allele_matching_lineages(cmat, &out.filt_obs) {
                if !phasing_cands.contains(&l) {
                    phasing_cands.push(l);
                }
            }
        }
        let mut phasing = summarize_phasing(
            cmat,
            &phasing_cands,
            has_multi_or_novel,
            p_obs,
            Some(&out.filt_obs),
            params.min_pair_depth,
            sidecar.forbid_intra_segment_recomb,
        );
        if out.insufficient_coverage {
            phasing.verdict = CisTransVerdict::Indeterminate;
            phasing.breakpoints.clear();
        }
        // Check direct trans segregation across polymorphic sites when known + novel haplotypes co-occur
        if !out.insufficient_coverage
            && out.residual_mass >= 0.15
            && !out.rep_support.is_empty()
            && phasing.verdict != CisTransVerdict::SampleMixture
        {
            let extra_trans =
                count_residual_trans_pairs(&out.filt_obs, p_obs, params.min_pair_depth);
            if extra_trans > 0 {
                phasing.n_trans_mixture_pairs += extra_trans;
                phasing.n_informative_pairs += extra_trans;
                phasing.verdict = CisTransVerdict::SampleMixture;
                phasing.breakpoints.clear();
            }
        }
        // Unified consensus mixture-gate enforcement across SC2 and segmented flu (`DESIGN.md:102`):
        if params.consensus_mixture_gate_blocked {
            phasing.verdict = CisTransVerdict::SampleMixture;
            phasing.breakpoints.clear();
        }

        Ok(SampleMixtureResult {
            schema_version: "bircon-sample-mixture/2".to_string(),
            run_id: run_id.to_string(),
            is_segmented: false,
            rho_overdispersion: (rho * 1e6).round() / 1e6,
            mdl_total_bits: (out.total_bits * 100.0).round() / 100.0,
            abundances: out.abundances,
            residual_mass: out.residual_mass,
            n_residual_transmitted_sites: out.n_residual_sites,
            verdict: phasing.verdict,
            consensus_mixture_gate_blocked: params.consensus_mixture_gate_blocked,
            n_informative_pairs: phasing.n_informative_pairs,
            breakpoints: phasing.breakpoints.clone(),
            identifiability: out.identifiability,
            per_segment: None,
            segment_concordance: None,
            phasing_details: Some(phasing),
            provenance: prov,
        })
    } else {
        // Segmented pathogen (e.g. Influenza A 8-segment pack): one independent MDL demix per segment!
        let mut seg_results = Vec::new();
        let mut tot_bits = 0.0;
        let mut res_sum = 0.0;
        let mut res_sites_sum = 0usize;
        let mut n_eval_segs = 0usize;
        let mut any_mixture = false;
        let mut any_indet = false;
        let mut total_inf_pairs = 0usize;

        for cmat in &sidecar.contigs {
            let Some(raw_obs) = obs_by_contig.get(&cmat.contig).or_else(|| {
                let canon = canonical_contig_alias_names(
                    &cmat.contig,
                    obs_by_contig.keys().map(|s| s.as_str()),
                );
                obs_by_contig.get(&canon)
            }) else {
                continue;
            };
            let any_cov = raw_obs.iter().any(|s| s.depth >= params.min_site_depth);
            if !any_cov {
                continue;
            }

            let out = solve_contig_with_identifiability(
                cmat,
                raw_obs,
                rho,
                coverage_assumed_from_median,
                params,
            );
            let p_obs = pair_obs_by_contig.and_then(|m| {
                m.get(&cmat.contig).or_else(|| {
                    let canon =
                        canonical_contig_alias_names(&cmat.contig, m.keys().map(|s| s.as_str()));
                    m.get(&canon)
                })
            });

            let has_multi_or_novel = out
                .known_thetas
                .iter()
                .filter(|&&th| th >= 0.025)
                .count()
                >= 2
                || out.residual_mass >= 0.15;
            let mut phasing_cands: Vec<usize> = out
                .rep_support
                .iter()
                .zip(out.known_thetas.iter())
                .filter_map(|(&l, &th)| (th >= 0.025).then_some(l))
                .collect();
            if !out.insufficient_coverage
                && (has_multi_or_novel || out.n_residual_sites > 0 || p_obs.is_some())
            {
                for l in top_two_allele_matching_lineages(cmat, &out.filt_obs) {
                    if !phasing_cands.contains(&l) {
                        phasing_cands.push(l);
                    }
                }
            }
            let mut phasing = summarize_phasing(
                cmat,
                &phasing_cands,
                has_multi_or_novel,
                p_obs,
                Some(&out.filt_obs),
                params.min_pair_depth,
                sidecar.forbid_intra_segment_recomb,
            );
            if out.insufficient_coverage {
                phasing.verdict = CisTransVerdict::Indeterminate;
                phasing.breakpoints.clear();
            } else {
                n_eval_segs += 1;
                tot_bits += out.total_bits;
                res_sum += out.residual_mass;
                res_sites_sum += out.n_residual_sites;
                total_inf_pairs += phasing.n_informative_pairs;
                if phasing.verdict == CisTransVerdict::SampleMixture || out.rep_support.len() >= 2
                {
                    any_mixture = true;
                } else if phasing.verdict == CisTransVerdict::Indeterminate {
                    any_indet = true;
                }
            }

            seg_results.push(SegmentMixtureResult {
                segment: cmat.contig.clone(),
                total_lineages_searched: cmat.total_lineages_searched,
                n_evaluated_sites: out.filt_obs.len(),
                rho_overdispersion: (rho * 1e6).round() / 1e6,
                mdl_total_bits: (out.total_bits * 100.0).round() / 100.0,
                mdl_model_bits: (out.model_bits * 100.0).round() / 100.0,
                mdl_data_bits: (out.data_bits * 100.0).round() / 100.0,
                abundances: out.abundances,
                residual_mass: out.residual_mass,
                n_residual_transmitted_sites: out.n_residual_sites,
                verdict: phasing.verdict,
                n_informative_pairs: phasing.n_informative_pairs,
                breakpoints: phasing.breakpoints,
                identifiability: out.identifiability,
            });
        }

        let expected_segs: Vec<String> =
            sidecar.contigs.iter().map(|c| c.contig.clone()).collect();
        let concordance = evaluate_constellation_concordance(
            &expected_segs,
            &seg_results,
            &sidecar.constellations,
        );
        let mean_res = if n_eval_segs > 0 {
            ((res_sum / (n_eval_segs as f64)) * 1e4).round() / 1e4
        } else {
            0.0
        };

        let valid_seg_results: Vec<&SegmentMixtureResult> = seg_results
            .iter()
            .filter(|sr| sr.identifiability.status != "INSUFFICIENT_BARCODE_COVERAGE")
            .collect();

        let sum_usable_defs: usize = valid_seg_results
            .iter()
            .filter_map(|sr| sr.abundances.first().map(|a| a.usable_defining_sites))
            .sum();
        let sum_total_defs: usize = valid_seg_results
            .iter()
            .filter_map(|sr| sr.abundances.first().map(|a| a.total_defining_sites))
            .sum();

        // Top-level summary abundances for segmented flu: propagate real segment CIs across all `n_eval_segs`!
        let mut agg_abundances = Vec::new();
        if n_eval_segs > 0 && !any_mixture && concordance.matched_compendium_genotype.is_some() {
            let g = concordance.matched_compendium_genotype.clone().unwrap();
            let denom = n_eval_segs as f64;
            let mut sum_th = 0.0f64;
            let mut sum_lo = 0.0f64;
            let mut sum_hi = 0.0f64;
            for sr in &valid_seg_results {
                if let Some(ab) = sr.abundances.first() {
                    sum_th += ab.theta;
                    sum_lo += ab.ci[0];
                    sum_hi += ab.ci[1];
                }
            }
            let mean_theta = ((sum_th / denom).clamp(0.0, 1.0) * 1e4).round() / 1e4;
            let lo = (((sum_lo / denom).clamp(0.0, 1.0) * 1e4).round() / 1e4).min(mean_theta);
            let hi = (((sum_hi / denom).clamp(0.0, 1.0) * 1e4).round() / 1e4).max(mean_theta);
            let members = vec![g.clone()];
            agg_abundances.push(AbundanceEstimate {
                lineage: g.clone(),
                equivalence_class_id: equivalence_class_id_for_members(&members),
                member_lineages: members,
                is_degenerate_class: false,
                eggman_crosswalk: Some(g),
                theta: mean_theta,
                ci: [lo, hi],
                usable_defining_sites: sum_usable_defs,
                total_defining_sites: sum_total_defs,
                collapsed_because: Vec::new(),
                near_tie_competitors: Vec::new(),
            });
        } else if n_eval_segs > 0 {
            type DonorAccum = (f64, f64, f64, Vec<String>, usize, usize);
            let mut donor_sum: BTreeMap<String, DonorAccum> = BTreeMap::new();
            for sr in &valid_seg_results {
                for ab in &sr.abundances {
                    let entry = donor_sum.entry(ab.lineage.clone()).or_insert_with(|| {
                        (0.0, 0.0, 0.0, ab.member_lineages.clone(), 0, 0)
                    });
                    entry.0 += ab.theta;
                    entry.1 += ab.ci[0];
                    entry.2 += ab.ci[1];
                    entry.4 += ab.usable_defining_sites;
                    entry.5 += ab.total_defining_sites;
                }
            }
            let denom = n_eval_segs as f64;
            for (lin, (s_w, s_lo, s_hi, members, u_def, t_def)) in donor_sum {
                let w = ((s_w / denom) * 1e4).round() / 1e4;
                if w >= params.min_abundance {
                    let lo = (((s_lo / denom).clamp(0.0, 1.0) * 1e4).round() / 1e4).min(w);
                    let hi = (((s_hi / denom).clamp(0.0, 1.0) * 1e4).round() / 1e4).max(w);
                    agg_abundances.push(AbundanceEstimate {
                        lineage: lin,
                        equivalence_class_id: equivalence_class_id_for_members(&members),
                        is_degenerate_class: members.len() > 1,
                        member_lineages: members,
                        eggman_crosswalk: None,
                        theta: w,
                        ci: [lo, hi],
                        usable_defining_sites: u_def,
                        total_defining_sites: t_def,
                        collapsed_because: Vec::new(),
                        near_tie_competitors: Vec::new(),
                    });
                }
            }
            agg_abundances.sort_by(|a, b| {
                b.theta
                    .partial_cmp(&a.theta)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        }

        let overall_verdict = if any_mixture || params.consensus_mixture_gate_blocked {
            CisTransVerdict::SampleMixture
        } else if !concordance.segments_missing.is_empty() {
            CisTransVerdict::Indeterminate
        } else if concordance.is_unlisted_reassortant {
            CisTransVerdict::IsolateMosaic
        } else if any_indet {
            CisTransVerdict::Indeterminate
        } else {
            CisTransVerdict::Clonal
        };

        let total_expected_sites: usize = sidecar.contigs.iter().map(|c| c.sites.len()).sum();
        let cov_sites_sum: usize = seg_results
            .iter()
            .map(|s| s.identifiability.covered_barcode_sites)
            .sum();
        let masked_sites_sum: usize = seg_results
            .iter()
            .map(|s| s.identifiability.primer_masked_barcode_sites)
            .sum();
        let dropout_sites_sum =
            total_expected_sites.saturating_sub(cov_sites_sum + masked_sites_sum);
        let max_cat = sidecar
            .contigs
            .iter()
            .map(|c| c.lineages.len())
            .max()
            .unwrap_or(0);
        let min_distinct = if !concordance.segments_missing.is_empty() {
            0
        } else {
            valid_seg_results
                .iter()
                .map(|s| s.identifiability.distinct_covered_classes)
                .min()
                .unwrap_or(0)
        };
        let mut drop_lins: Vec<String> = seg_results
            .iter()
            .flat_map(|s| s.identifiability.dropout_unidentifiable_lineages.clone())
            .collect();
        drop_lins.sort();
        drop_lins.dedup();
        let max_cond = valid_seg_results
            .iter()
            .filter_map(|s| s.identifiability.support_gram_condition_number)
            .fold(None, |acc: Option<f64>, x| Some(acc.map_or(x, |a| a.max(x))));
        let max_kkt = valid_seg_results
            .iter()
            .map(|s| s.identifiability.solver_kkt_gap)
            .fold(0.0f64, f64::max);
        let all_conv = !valid_seg_results.is_empty()
            && concordance.segments_missing.is_empty()
            && valid_seg_results
                .iter()
                .all(|s| s.identifiability.solver_converged);
        let rollup_status = if !concordance.segments_missing.is_empty()
            || seg_results
                .iter()
                .any(|s| s.identifiability.status == "INSUFFICIENT_BARCODE_COVERAGE")
        {
            "INSUFFICIENT_BARCODE_COVERAGE"
        } else if seg_results
            .iter()
            .any(|s| s.identifiability.status == "DEGENERATE_EQUIVALENCE_CLASSES")
        {
            "DEGENERATE_EQUIVALENCE_CLASSES"
        } else if seg_results
            .iter()
            .any(|s| s.identifiability.status == "NEAR_TIE_WARNING")
        {
            "NEAR_TIE_WARNING"
        } else {
            "IDENTIFIABLE"
        };

        Ok(SampleMixtureResult {
            schema_version: "bircon-sample-mixture/2".to_string(),
            run_id: run_id.to_string(),
            is_segmented: true,
            rho_overdispersion: (rho * 1e6).round() / 1e6,
            mdl_total_bits: (tot_bits * 100.0).round() / 100.0,
            abundances: agg_abundances,
            residual_mass: mean_res,
            n_residual_transmitted_sites: res_sites_sum,
            verdict: overall_verdict,
            consensus_mixture_gate_blocked: params.consensus_mixture_gate_blocked,
            n_informative_pairs: total_inf_pairs,
            breakpoints: Vec::new(),
            identifiability: ContigIdentifiability {
                status: rollup_status.to_string(),
                covered_barcode_sites: cov_sites_sum,
                total_barcode_sites: total_expected_sites,
                primer_masked_barcode_sites: masked_sites_sum,
                dropout_barcode_sites: dropout_sites_sum,
                coverage_assumed_from_median,
                catalog_lineages_total: max_cat,
                distinct_covered_classes: min_distinct,
                dropout_unidentifiable_lineages: drop_lins,
                support_gram_condition_number: max_cond,
                solver_kkt_gap: max_kkt,
                solver_converged: all_conv,
            },
            per_segment: Some(seg_results),
            segment_concordance: Some(concordance),
            phasing_details: None,
            provenance: prov,
        })
    }
}

/// Full BAM-mode `demix` pipeline: soft-masks primers, collects paired-molecule base + deletion counts
/// at all coding sites (barcode + invariant sites for `rho_hat`), and collects fragment-level `2x2`
/// co-occurrence counts across all barcode diagnostic pairs.
#[cfg(not(target_arch = "wasm32"))]
pub fn demix_from_bam(
    run_id: &str,
    bam_path: &std::path::Path,
    pack: &crate::pack::LoadedPack,
    sidecar: &BarcodeSidecar,
    primer_report: Option<&crate::primers::PrimerReport>,
    params: &DemixParams,
) -> Result<SampleMixtureResult> {
    use crate::bam::{ stream_bam_primary_reads, BamRead, IndelKind };
    use crate::call::{ merge_read_pair_observations, MergedFragment };
    use crate::pack::canonical_contig_alias;
    use crate::primers::CompiledSoftMask;

    let contig_names: Vec<String> = pack.ref_seqs.keys().cloned().collect();
    let n_c = contig_names.len();
    let name_to_cidx: HashMap<&str, usize> = contig_names
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();

    let mask = CompiledSoftMask::from_report(primer_report, &contig_names, &pack.ref_seqs);

    let mut counts_u: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_u: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();
    let mut raw_dp_u: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();
    let mut raw_del_cov: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();

    // Index diagnostic positions per contig (canonicalizing `cmat.contig` and bounds-checking `s.pos`)
    let mut diag_pos_mask: Vec<Vec<bool>> = contig_names
        .iter()
        .map(|k| vec![false; pack.ref_seqs[k].len() + 1])
        .collect();
    for cmat in &sidecar.contigs {
        let pack_cname = canonical_contig_alias(&cmat.contig, &pack.ref_seqs);
        if let Some(&cidx) = name_to_cidx.get(pack_cname.as_str()) {
            let clen = counts_u[cidx].len();
            for s in &cmat.sites {
                if s.pos >= 1 && (s.pos as usize) <= clen {
                    diag_pos_mask[cidx][s.pos as usize] = true;
                }
            }
        }
    }

    let mut pair_obs_vec: Vec<PairBaseObsMap> = vec![BTreeMap::new(); n_c];
    let mut mate_cache: HashMap<(usize, String), BamRead> = HashMap::new();

    let mut process_frag = |frag: MergedFragment| {
        let cidx = frag.contig_idx;
        let clen = counts_u[cidx].len() as u32;
        for b in &frag.raw_q_bases {
            if b.r_pos >= 1 && b.r_pos <= clen {
                raw_dp_u[cidx][(b.r_pos - 1) as usize] += 1;
            }
        }
        for ind in &frag.raw_indels {
            if let IndelKind::Deletion(dlen) = ind.kind {
                let s1 = ind.anchor_pos.saturating_add(1);
                let e1 = ind.anchor_pos.saturating_add(dlen).min(clen);
                if s1 >= 1 && s1 <= e1 {
                    for p in s1..=e1 {
                        raw_del_cov[cidx][(p - 1) as usize] += 1;
                    }
                }
            }
        }
        let mut diag_hits: Vec<(u32, char)> = Vec::new();
        for b in &frag.unmasked_q_bases {
            if b.r_pos >= 1 && b.r_pos <= clen {
                counts_u[cidx][(b.r_pos - 1) as usize][b.base as usize] += 1;
                if diag_pos_mask[cidx][b.r_pos as usize] {
                    diag_hits.push((b.r_pos, b"ACGT"[b.base as usize] as char));
                }
            }
        }
        for ind in &frag.unmasked_indels {
            if let IndelKind::Deletion(dlen) = ind.kind {
                let s1 = ind.anchor_pos.saturating_add(1);
                let e1 = ind.anchor_pos.saturating_add(dlen).min(clen);
                if s1 >= 1 && s1 <= e1 {
                    for p in s1..=e1 {
                        del_cov_u[cidx][(p - 1) as usize] += 1;
                    }
                }
            }
        }
        if diag_hits.len() >= 2 {
            for (i, &(p1, c1)) in diag_hits.iter().enumerate() {
                for &(p2, c2) in &diag_hits[(i + 1)..] {
                    *pair_obs_vec[cidx]
                        .entry((p1, p2))
                        .or_default()
                        .entry((c1, c2))
                        .or_insert(0) += 1;
                }
            }
        }
    };

    let mut n_mapped_reads = 0u64;
    let stream_stats = stream_bam_primary_reads(
        bam_path,
        &contig_names,
        &pack.ref_seqs,
        params.min_mapq,
        |r: BamRead| {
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
                process_frag(merge_read_pair_observations(
                    &r,
                    None,
                    &mask,
                    params.min_qual,
                ));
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
    if n_mapped_reads == 0 {
        if stream_stats.primary_mapped_total > 0 {
            bail!(
                "Zero primary mapped reads passing min_mapq={} (filtered all {} primary mapped reads) in BAM {}; refusing to exit 0 on empty input",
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

    let mut obs_by_contig: BTreeMap<String, Vec<SiteObs>> = BTreeMap::new();
    let mut pair_obs_by_contig: ContigPairBaseObsMap = BTreeMap::new();
    let mut invariant_counts: Vec<(u32, u32)> = Vec::new();

    for cmat in &sidecar.contigs {
        let pack_cname = canonical_contig_alias(&cmat.contig, &pack.ref_seqs);
        let Some(&cidx) = name_to_cidx.get(pack_cname.as_str()) else {
            continue;
        };
        let rseq = &pack.ref_seqs[&contig_names[cidx]];
        let clen = rseq.len();
        let mut site_vec = Vec::new();
        let mut barcode_positions: BTreeSet<u32> = BTreeSet::new();

        for s in &cmat.sites {
            if s.pos == 0 || (s.pos as usize) > clen {
                continue;
            }
            barcode_positions.insert(s.pos);
            let idx = (s.pos - 1) as usize;
            let c = counts_u[cidx][idx];
            let acgt_dp: u32 = c.iter().sum();
            let dp: u32 = acgt_dp.saturating_add(del_cov_u[cidx][idx]);
            let raw_dp = raw_dp_u[cidx][idx]
                .saturating_add(raw_del_cov[cidx][idx])
                .max(dp);
            let alt_idx = match s.alt_base {
                'A' => 0,
                'C' => 1,
                'G' => 2,
                'T' => 3,
                _ => continue,
            };
            site_vec.push(SiteObs {
                pos: s.pos,
                ref_base: s.ref_base,
                alt_base: s.alt_base,
                alt_count: c[alt_idx],
                depth: dp,
                raw_depth: raw_dp,
                lineage_indices: s.lineage_indices.clone(),
            });
        }

        let c_start = cmat.coding_start.max(1);
        let c_end = cmat.coding_end.min(clen as u32);
        if c_start <= c_end {
            for pos in c_start..=c_end {
                if barcode_positions.contains(&pos) {
                    continue;
                }
                let idx = (pos - 1) as usize;
                let c = counts_u[cidx][idx];
                let acgt_dp: u32 = c.iter().sum();
                if acgt_dp < 20 {
                    continue;
                }
                let del_u = del_cov_u[cidx][idx];
                let tot_dp = acgt_dp.saturating_add(del_u);
                if (del_u as f64) / (tot_dp as f64) >= 0.05 {
                    continue;
                }
                let rb = rseq[idx];
                let ref_idx = match rb {
                    b'A' => 0usize,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => continue,
                };
                let non_ref = acgt_dp.saturating_sub(c[ref_idx]);
                if (non_ref as f64) / (acgt_dp as f64) < 0.05 {
                    invariant_counts.push((non_ref, acgt_dp));
                }
            }
        }

        site_vec.sort_by(|a, b| a.pos.cmp(&b.pos).then_with(|| a.alt_base.cmp(&b.alt_base)));
        obs_by_contig.insert(cmat.contig.clone(), site_vec);
        pair_obs_by_contig.insert(cmat.contig.clone(), std::mem::take(&mut pair_obs_vec[cidx]));
    }

    let (p_bg_hat, rho_hat) = estimate_error_and_overdispersion_from_invariant(&invariant_counts);
    let mut eff_params = params.clone();
    eff_params.background_error = p_bg_hat;
    let p_scheme = primer_report
        .map(|r| r.primer_scheme_inferred.as_str())
        .unwrap_or("none");
    let lib_struct = primer_report
        .map(|r| r.library_structure_inferred.as_str())
        .unwrap_or("none");
    let m_pol = primer_report
        .map(|r| r.mask_policy.as_str())
        .unwrap_or("none");

    let mut res = demix_from_observations(
        run_id,
        sidecar,
        &obs_by_contig,
        Some(&pair_obs_by_contig),
        rho_hat,
        p_scheme,
        lib_struct,
        m_pol,
        false,
        &eff_params,
    )?;
    res.provenance.min_mapq = Some(params.min_mapq);
    Ok(res)
}

fn coalesce_intervals(mut ivs: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    ivs.retain(|&(s, e)| s >= 1 && s <= e);
    ivs.sort_unstable();
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
    for (s, e) in ivs {
        if let Some(last) = merged
            .last_mut()
            .filter(|last| s <= last.1.saturating_add(1))
        {
            last.1 = last.1.max(e);
            continue;
        }
        merged.push((s, e));
    }
    merged
}

fn pos_in_sorted_intervals(pos: u32, intervals: &[(u32, u32)]) -> bool {
    let idx = intervals.partition_point(|&(s, _)| s <= pos);
    idx > 0 && pos <= intervals[idx - 1].1
}

/// Parse a `bircon call` JSON (`CallReport` v1/v2) or TSV variant table into `VariantTableObservations`.
pub fn observations_from_variant_table_str(
    content: &str,
    sidecar: &BarcodeSidecar,
    fallback_depth: u32,
) -> Result<VariantTableObservations> {
    let trimmed = content.trim();
    let known_names: Vec<&str> = sidecar.contigs.iter().map(|c| c.contig.as_str()).collect();
    let canon_name = |raw: &str| -> String {
        canonical_contig_alias_names(raw, known_names.iter().copied())
    };

    let mut called_map: HashMap<(String, u32, char), (u32, u32, char)> = HashMap::new();
    let mut pos_depths: HashMap<(String, u32), u32> = HashMap::new();
    let mut contig_var_depths: HashMap<String, Vec<u32>> = HashMap::new();
    let mut covered_med_depths: BTreeMap<String, u32> = BTreeMap::new();
    let mut legacy_med_depths: BTreeMap<String, u32> = BTreeMap::new();
    let mut canon_covered_intervals: Option<BTreeMap<String, Vec<(u32, u32)>>> = None;

    let mut rho_est = 0.005f64;
    let mut scheme = "table_input".to_string();
    let mut lib_struct = "table_input".to_string();
    let mut m_pol = "table_input".to_string();

    if trimmed.starts_with('{') {
        #[derive(Deserialize)]
        struct LiteVar {
            contig: String,
            pos: u32,
            #[serde(default)]
            positions: Vec<u32>,
            variant_type: String,
            ref_allele: String,
            alt_allele: String,
            alt_depth: u32,
            depth: u32,
        }
        #[derive(Deserialize)]
        struct LiteCallReport {
            #[serde(default)]
            primer_scheme_inferred: Option<String>,
            #[serde(default)]
            library_structure_inferred: Option<String>,
            #[serde(default)]
            mask_policy: Option<String>,
            #[serde(default)]
            invariant_rho_estimate: Option<f64>,
            #[serde(default)]
            contig_median_depths: BTreeMap<String, u32>,
            #[serde(default)]
            contig_covered_median_depths: BTreeMap<String, u32>,
            #[serde(default)]
            covered_intervals: Option<BTreeMap<String, Vec<(u32, u32)>>>,
            variants: Vec<LiteVar>,
        }
        let rep: LiteCallReport = serde_json::from_str(trimmed)?;
        if let Some(r) = rep.invariant_rho_estimate {
            rho_est = r;
        }
        if let Some(s) = rep.primer_scheme_inferred {
            scheme = s;
        }
        if let Some(ls) = rep.library_structure_inferred {
            lib_struct = ls;
        }
        if let Some(m) = rep.mask_policy {
            m_pol = m;
        }
        for (k, d) in rep.contig_median_depths {
            let ck = canon_name(&k);
            legacy_med_depths
                .entry(ck)
                .and_modify(|prev| *prev = (*prev).max(d))
                .or_insert(d);
        }
        for (k, d) in rep.contig_covered_median_depths {
            let ck = canon_name(&k);
            covered_med_depths
                .entry(ck)
                .and_modify(|prev| *prev = (*prev).max(d))
                .or_insert(d);
        }
        if let Some(raw_ivs) = rep.covered_intervals {
            let mut iv_map: BTreeMap<String, Vec<(u32, u32)>> = BTreeMap::new();
            for (k, ivs) in raw_ivs {
                iv_map.entry(canon_name(&k)).or_default().extend(ivs);
            }
            for ivs in iv_map.values_mut() {
                let taken = std::mem::take(ivs);
                *ivs = coalesce_intervals(taken);
            }
            canon_covered_intervals = Some(iv_map);
        }
        for v in rep.variants {
            if matches!(
                v.variant_type.as_str(),
                "SNV" | "MNM" | "SPLIT_CODON_MNM"
            ) {
                let r_bytes = v.ref_allele.as_bytes();
                let a_bytes = v.alt_allele.as_bytes();
                if r_bytes.len() != a_bytes.len() {
                    continue;
                }
                if v.variant_type == "SPLIT_CODON_MNM" && v.positions.len() != r_bytes.len() {
                    continue;
                }
                let ck = canon_name(&v.contig);
                contig_var_depths.entry(ck.clone()).or_default().push(v.depth);
                for (off, (&rb_byte, &ab_byte)) in r_bytes.iter().zip(a_bytes.iter()).enumerate() {
                    let p = if v.positions.len() == r_bytes.len() {
                        v.positions[off]
                    } else {
                        v.pos + (off as u32)
                    };
                    let rc = (rb_byte as char).to_ascii_uppercase();
                    let ac = (ab_byte as char).to_ascii_uppercase();
                    pos_depths
                        .entry((ck.clone(), p))
                        .and_modify(|d| *d = (*d).max(v.depth))
                        .or_insert(v.depth);
                    if rc != ac && matches!(ac, 'A' | 'C' | 'G' | 'T') {
                        let e = called_map
                            .entry((ck.clone(), p, ac))
                            .or_insert((0, v.depth, rc));
                        e.1 = e.1.max(v.depth);
                        e.0 = e.0.saturating_add(v.alt_depth).min(e.1);
                    }
                }
            }
        }
    } else {
        // Parse `bircon call` TSV (`bircon-call/2` or `bircon-call/1`) or generic `REGION\tPOS\tREF\tALT\t...` TSV
        let mut lines = trimmed
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
        let Some(hdr_line) = lines.next() else {
            bail!("Empty variant TSV");
        };
        let hdr: Vec<String> = hdr_line
            .split('\t')
            .map(|s| s.trim().to_ascii_uppercase())
            .collect();
        let idx_reg = hdr
            .iter()
            .position(|h| h == "REGION" || h == "CONTIG" || h == "CHROM")
            .unwrap_or(0);
        let idx_pos = hdr
            .iter()
            .position(|h| h == "POS" || h == "POSITION")
            .unwrap_or(1);
        let idx_ref = hdr.iter().position(|h| h == "REF").unwrap_or(2);
        let idx_alt = hdr.iter().position(|h| h == "ALT").unwrap_or(3);
        let idx_positions = hdr.iter().position(|h| h == "POSITIONS");
        let idx_vtype = hdr
            .iter()
            .position(|h| h == "VARIANT_TYPE" || h == "TYPE");
        let idx_ad = hdr
            .iter()
            .position(|h| h == "ALT_DP" || h == "ALT_COUNT");
        let idx_dp = hdr
            .iter()
            .position(|h| h == "DP" || h == "TOTAL_DP" || h == "DEPTH");
        let idx_af = hdr.iter().position(|h| h == "ALT_FREQ" || h == "AF");

        let max_req_idx = idx_reg.max(idx_pos).max(idx_ref).max(idx_alt);

        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() <= max_req_idx {
                continue;
            }
            let vtype_opt = idx_vtype
                .and_then(|i| cols.get(i))
                .map(|s| s.trim().to_ascii_uppercase());
            if matches!(vtype_opt.as_deref(), Some("INS" | "DEL")) {
                continue;
            }
            let contig = canon_name(cols[idx_reg].trim());
            let Ok(pos) = cols[idx_pos].trim().parse::<u32>() else {
                continue;
            };
            let r_str = cols[idx_ref].trim();
            let a_str = cols[idx_alt].trim();
            if a_str.contains('+') || a_str.contains('-') || r_str.len() != a_str.len() {
                continue;
            }

            let parsed_positions: Option<Vec<u32>> = idx_positions
                .and_then(|i| cols.get(i))
                .and_then(|s| {
                    let st = s.trim();
                    if st.is_empty() {
                        return None;
                    }
                    st.split([',', ';'])
                        .filter(|tok| !tok.trim().is_empty())
                        .map(|tok| tok.trim().parse::<u32>().ok())
                        .collect()
                });

            let rb = r_str.as_bytes();
            let ab = a_str.as_bytes();
            if vtype_opt.as_deref() == Some("SPLIT_CODON_MNM")
                && parsed_positions
                    .as_ref()
                    .is_none_or(|ps| ps.len() != rb.len())
            {
                continue;
            }

            let dp = idx_dp
                .and_then(|i| cols.get(i))
                .and_then(|s| s.trim().parse::<u32>().ok())
                .unwrap_or(fallback_depth);
            let ad = if let Some(iad) = idx_ad {
                cols.get(iad)
                    .and_then(|s| s.trim().parse::<u32>().ok())
                    .unwrap_or(0)
            } else if let Some(iaf) = idx_af {
                let af = cols
                    .get(iaf)
                    .and_then(|s| s.trim().parse::<f64>().ok())
                    .unwrap_or(0.0);
                ((af.clamp(0.0, 1.0) * (dp as f64)).round() as u32).min(dp)
            } else {
                0
            };

            contig_var_depths
                .entry(contig.clone())
                .or_default()
                .push(dp);
            for (off, (&rb_byte, &ab_byte)) in rb.iter().zip(ab.iter()).enumerate() {
                let p = if let Some(ref ps) = parsed_positions {
                    if ps.len() == rb.len() {
                        ps[off]
                    } else {
                        pos + (off as u32)
                    }
                } else {
                    pos + (off as u32)
                };
                let rc = (rb_byte as char).to_ascii_uppercase();
                let ac = (ab_byte as char).to_ascii_uppercase();
                pos_depths
                    .entry((contig.clone(), p))
                    .and_modify(|d| *d = (*d).max(dp))
                    .or_insert(dp);
                if rc != ac && matches!(ac, 'A' | 'C' | 'G' | 'T') {
                    let e = called_map
                        .entry((contig.clone(), p, ac))
                        .or_insert((0, dp, rc));
                    e.1 = e.1.max(dp);
                    e.0 = e.0.saturating_add(ad).min(e.1);
                }
            }
        }
    }

    let coverage_assumed_from_median = canon_covered_intervals.is_none();
    let mut obs_by_contig: BTreeMap<String, Vec<SiteObs>> = BTreeMap::new();

    for cmat in &sidecar.contigs {
        let var_med = contig_var_depths
            .get_mut(&cmat.contig)
            .filter(|v| !v.is_empty())
            .map(|v| {
                v.sort_unstable();
                v[v.len() / 2]
            });
        let med_dp = covered_med_depths
            .get(&cmat.contig)
            .copied()
            .filter(|&d| d > 0)
            .or_else(|| {
                legacy_med_depths
                    .get(&cmat.contig)
                    .copied()
                    .filter(|&d| d > 0)
            })
            .or(var_med)
            .unwrap_or_else(|| {
                if covered_med_depths.get(&cmat.contig) == Some(&0)
                    || legacy_med_depths.get(&cmat.contig) == Some(&0)
                {
                    0
                } else {
                    fallback_depth
                }
            });

        let ivs_slice: &[(u32, u32)] = canon_covered_intervals
            .as_ref()
            .and_then(|m| m.get(&cmat.contig))
            .map(|v| v.as_slice())
            .unwrap_or(&[]);

        let mut site_vec = Vec::with_capacity(cmat.sites.len());
        for s in &cmat.sites {
            if let Some(&(ad, dp, _)) = called_map.get(&(cmat.contig.clone(), s.pos, s.alt_base)) {
                site_vec.push(SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: ad.min(dp),
                    depth: dp,
                    raw_depth: dp,
                    lineage_indices: s.lineage_indices.clone(),
                });
            } else {
                let dp = if let Some(&obs_dp) = pos_depths.get(&(cmat.contig.clone(), s.pos)) {
                    obs_dp
                } else if canon_covered_intervals.is_some() {
                    if pos_in_sorted_intervals(s.pos, ivs_slice) {
                        med_dp
                    } else {
                        0
                    }
                } else {
                    med_dp
                };
                site_vec.push(SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: 0,
                    depth: dp,
                    raw_depth: dp,
                    lineage_indices: s.lineage_indices.clone(),
                });
            }
        }
        site_vec.sort_by(|a, b| a.pos.cmp(&b.pos).then_with(|| a.alt_base.cmp(&b.alt_base)));
        obs_by_contig.insert(cmat.contig.clone(), site_vec);
    }

    Ok(VariantTableObservations {
        obs_by_contig,
        rho_estimate: rho_est,
        primer_scheme_inferred: scheme,
        library_structure_inferred: lib_struct,
        mask_policy: m_pol,
        coverage_assumed_from_median,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{ DiagnosticAlleleRow, LineageEntry, SidecarProvenance };

    #[test]
    fn test_mdl_stops_before_cap_and_monotone_continuous_residual() {
        let mut prev = monotone_residual_code_bits(29409, 212, 0, 0.0, 5.0);
        for nu in 1..=212 {
            let cur = monotone_residual_code_bits(29409, 212, nu, (nu as f64) * 3.0, 5.0);
            assert!(
                cur > prev,
                "Residual code bits not strictly monotone at |U|={}: {} <= {}",
                nu,
                cur,
                prev
            );
            prev = cur;
        }

        let lineages: Vec<LineageEntry> = (0..6)
            .map(|i| LineageEntry {
                id: format!("L{}", i),
                category: "Parental".to_string(),
                eggman_crosswalk: None,
                member_profiles: vec![format!("L{}", i)],
                n_defining_alleles: 4,
            })
            .collect();
        let mut sites = Vec::new();
        let mut obs = Vec::new();
        for l in 0..6 {
            for k in 0..4 {
                let pos = (1000 + l * 100 + k * 10) as u32;
                sites.push(DiagnosticAlleleRow {
                    pos,
                    ref_base: 'A',
                    alt_base: 'G',
                    lineage_indices: vec![l],
                });
                let alt_c = if l == 0 {
                    375
                } else if l == 1 {
                    125
                } else {
                    1
                };
                obs.push(SiteObs {
                    pos,
                    ref_base: 'A',
                    alt_base: 'G',
                    alt_count: alt_c,
                    depth: 500,
                    raw_depth: 500,
                    lineage_indices: vec![l],
                });
            }
        }
        let mat = ContigBarcodeMatrix {
            contig: "NC_045512.2".to_string(),
            length: 29903,
            coding_start: 266,
            coding_end: 29674,
            total_lineages_searched: 6,
            invariant_coding_sites: 29000,
            lineages,
            sites,
        };
        let params = DemixParams {
            max_support: 8,
            background_error: 0.002,
            ..DemixParams::default()
        };
        let sol = solve_contig_mdl(&mat, &obs, 0.005, &params);
        assert_eq!(
            sol.support.len(),
            2,
            "MDL should stop at 2 lineages, got {:?}",
            sol.support
        );
        assert_eq!(sol.residual_mass, 0.0);
        assert!(sol.solver_kkt_gap < 1e-4);
    }

    #[test]
    fn test_covered_site_equivalence_classes_and_segmented_tie_reconciliation() {
        let lineages = vec![
            LineageEntry {
                id: "B.1.617.2".to_string(),
                category: "Parental".to_string(),
                eggman_crosswalk: Some("B.1.617.2".to_string()),
                member_profiles: vec!["B.1.617.2".to_string()],
                n_defining_alleles: 6,
            },
            LineageEntry {
                id: "AY.4".to_string(),
                category: "Sublineage".to_string(),
                eggman_crosswalk: Some("B.1.617.2".to_string()),
                member_profiles: vec!["AY.4".to_string()],
                n_defining_alleles: 8,
            },
            LineageEntry {
                id: "AY.4.2".to_string(),
                category: "Sublineage".to_string(),
                eggman_crosswalk: Some("B.1.617.2".to_string()),
                member_profiles: vec!["AY.4.2".to_string()],
                n_defining_alleles: 9,
            },
            LineageEntry {
                id: "DroppedClade".to_string(),
                category: "Parental".to_string(),
                eggman_crosswalk: None,
                member_profiles: vec![
                    "DroppedClade.1".to_string(),
                    "DroppedClade.2".to_string(),
                    "DroppedClade.3".to_string(),
                ],
                n_defining_alleles: 2,
            },
        ];
        let mut sites = Vec::new();
        let mut raw_obs = Vec::new();
        for k in 0..6 {
            let pos = 1000 + k * 50;
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'C',
                alt_base: 'T',
                lineage_indices: vec![0, 1, 2],
            });
            raw_obs.push(SiteObs {
                pos,
                ref_base: 'C',
                alt_base: 'T',
                alt_count: 398,
                depth: 400,
                raw_depth: 400,
                lineage_indices: vec![0, 1, 2],
            });
        }
        sites.push(DiagnosticAlleleRow {
            pos: 16466,
            ref_base: 'C',
            alt_base: 'T',
            lineage_indices: vec![1, 2],
        });
        raw_obs.push(SiteObs {
            pos: 16466,
            ref_base: 'C',
            alt_base: 'T',
            alt_count: 0,
            depth: 3,
            raw_depth: 48,
            lineage_indices: vec![1, 2],
        });
        sites.push(DiagnosticAlleleRow {
            pos: 22227,
            ref_base: 'C',
            alt_base: 'T',
            lineage_indices: vec![1, 2],
        });
        raw_obs.push(SiteObs {
            pos: 22227,
            ref_base: 'C',
            alt_base: 'T',
            alt_count: 0,
            depth: 0,
            raw_depth: 0,
            lineage_indices: vec![1, 2],
        });
        sites.push(DiagnosticAlleleRow {
            pos: 22299,
            ref_base: 'G',
            alt_base: 'T',
            lineage_indices: vec![2],
        });
        raw_obs.push(SiteObs {
            pos: 22299,
            ref_base: 'G',
            alt_base: 'T',
            alt_count: 0,
            depth: 12,
            raw_depth: 12,
            lineage_indices: vec![2],
        });
        for pos in [25000u32, 25050u32] {
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                lineage_indices: vec![3],
            });
            raw_obs.push(SiteObs {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                alt_count: 0,
                depth: 0,
                raw_depth: 0,
                lineage_indices: vec![3],
            });
        }

        let mat = ContigBarcodeMatrix {
            contig: "NC_045512.2".to_string(),
            length: 29903,
            coding_start: 266,
            coding_end: 29674,
            total_lineages_searched: 4,
            invariant_coding_sites: 29000,
            lineages,
            sites,
        };
        let params = DemixParams::default();
        let out = solve_contig_with_identifiability(&mat, &raw_obs, 0.005, false, &params);
        assert_eq!(out.identifiability.status, "DEGENERATE_EQUIVALENCE_CLASSES");
        assert!(!out.identifiability.coverage_assumed_from_median);
        assert_eq!(out.identifiability.covered_barcode_sites, 7);
        assert_eq!(out.identifiability.primer_masked_barcode_sites, 1);
        assert_eq!(out.identifiability.dropout_barcode_sites, 3);
        assert_eq!(
            out.identifiability.dropout_unidentifiable_lineages,
            vec![
                "DroppedClade.1".to_string(),
                "DroppedClade.2".to_string(),
                "DroppedClade.3".to_string()
            ]
        );
        assert_eq!(out.abundances.len(), 1);
        let top = &out.abundances[0];
        assert!(top.is_degenerate_class);
        assert_eq!(
            top.member_lineages,
            vec!["AY.4".to_string(), "B.1.617.2".to_string()]
        );
        assert_eq!(top.collapsed_because.len(), 2);
        assert_eq!(top.collapsed_because[0].pos, 16466);
        assert_eq!(top.collapsed_because[0].reason, "primer_footprint_masked");
        assert_eq!(top.collapsed_because[1].pos, 22227);
        assert_eq!(top.collapsed_because[1].reason, "amplicon_dropout");
        assert!(!top.near_tie_competitors.is_empty());
        assert_eq!(
            top.near_tie_competitors[0].member_lineages,
            vec!["AY.4.2".to_string()]
        );
        assert_eq!(top.near_tie_competitors[0].covered_hamming_distance, 1);
        assert_eq!(top.near_tie_competitors[0].distinguishing_positions, vec![22299]);

        // Segmented flu conserved-segment tie reconciliation
        let make_seg = |name: &str, tie_mp: bool| -> ContigBarcodeMatrix {
            let mut seg_sites = Vec::new();
            for k in 0..5 {
                seg_sites.push(DiagnosticAlleleRow {
                    pos: 100 + k * 20,
                    ref_base: 'A',
                    alt_base: 'G',
                    lineage_indices: if tie_mp { vec![0, 1] } else { vec![1] },
                });
            }
            if !tie_mp {
                seg_sites.push(DiagnosticAlleleRow {
                    pos: 300,
                    ref_base: 'C',
                    alt_base: 'T',
                    lineage_indices: vec![0],
                });
            } else {
                seg_sites.push(DiagnosticAlleleRow {
                    pos: 450,
                    ref_base: 'C',
                    alt_base: 'T',
                    lineage_indices: vec![0],
                });
            }
            ContigBarcodeMatrix {
                contig: name.to_string(),
                length: 1000,
                coding_start: 1,
                coding_end: 1000,
                total_lineages_searched: 2,
                invariant_coding_sites: 900,
                lineages: vec![
                    LineageEntry {
                        id: "EA1".to_string(),
                        category: "Donor".to_string(),
                        eggman_crosswalk: None,
                        member_profiles: vec!["EA1".to_string()],
                        n_defining_alleles: 6,
                    },
                    LineageEntry {
                        id: "EA3".to_string(),
                        category: "Donor".to_string(),
                        eggman_crosswalk: None,
                        member_profiles: vec!["EA3".to_string()],
                        n_defining_alleles: 5,
                    },
                ],
                sites: seg_sites,
            }
        };
        let sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "eggman_coarse".to_string(),
            pathogen_name: "influenza_a_8seg".to_string(),
            is_segmented: true,
            forbid_intra_segment_recomb: true,
            provenance: SidecarProvenance {
                profile_pack: "influenza_a_8seg".to_string(),
                pack_version: "2026.11".to_string(),
                snapshot_date: "2026-11-16".to_string(),
                designation_release: None,
                usher_tree_date: None,
                input_sha256: BTreeMap::new(),
                matrix_sha256: "deadbeef".to_string(),
            },
            contigs: vec![make_seg("HA", false), make_seg("MP", true)],
            constellations: vec![ConstellationMapEntry {
                genotype_label: "B3.13".to_string(),
                category: "Certified".to_string(),
                structural_formula: "EA3".to_string(),
                segment_donors: BTreeMap::from([
                    ("HA".to_string(), "EA3".to_string()),
                    ("MP".to_string(), "EA3".to_string()),
                ]),
            }],
        };
        let mut obs_map = BTreeMap::new();
        obs_map.insert(
            "HA".to_string(),
            sidecar.contigs[0]
                .sites
                .iter()
                .map(|s| SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: if s.lineage_indices.contains(&1) { 200 } else { 0 },
                    depth: 200,
                    raw_depth: 200,
                    lineage_indices: s.lineage_indices.clone(),
                })
                .collect(),
        );
        obs_map.insert(
            "MP".to_string(),
            sidecar.contigs[1]
                .sites
                .iter()
                .map(|s| SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: if s.pos == 450 { 0 } else { 200 },
                    depth: if s.pos == 450 { 0 } else { 200 },
                    raw_depth: if s.pos == 450 { 0 } else { 200 },
                    lineage_indices: s.lineage_indices.clone(),
                })
                .collect(),
        );
        let flu_res = demix_from_observations(
            "flu_tie",
            &sidecar,
            &obs_map,
            None,
            0.005,
            "flu_h5n1_universal",
            "segment_end_amplicon",
            "bed_adopted_intact",
            false,
            &params,
        )
        .unwrap();
        assert_eq!(flu_res.schema_version, "bircon-sample-mixture/2");
        assert_eq!(flu_res.rho_overdispersion, 0.005); // NOT floored to 0.025 on segment_end_amplicon!
        assert_eq!(flu_res.verdict, CisTransVerdict::Clonal);
        let sc = flu_res.segment_concordance.unwrap();
        assert_eq!(sc.matched_compendium_genotype.as_deref(), Some("B3.13"));
        assert!(!sc.is_unlisted_reassortant);
        let mp_seg = &flu_res.per_segment.unwrap()[1];
        assert_eq!(mp_seg.identifiability.status, "DEGENERATE_EQUIVALENCE_CLASSES");
        assert_eq!(
            mp_seg.abundances[0].member_lineages,
            vec!["EA1".to_string(), "EA3".to_string()]
        );
    }

    #[test]
    fn test_variant_table_mnm_accumulation_and_alias() {
        // Build a 2-contig sidecar (`NC_045512.2` and `MP`) to test:
        // 1. Clamped `+=` accumulation across intra-codon 85% SNV + 15% MNM (and >100% clamp safety)
        // 2. `SPLIT_CODON_MNM` `POSITIONS` parsing (`[25, 26, 715]`) in both JSON and TSV
        // 3. Multi-token `|`-delimited contig aliasing (`gi|...|MN908947.3|` -> `NC_045512.2`, `id|PP755596.1|cds` -> `MP`)
        // 4. `covered_intervals` binary search (`depth = 0` outside intervals, `contig_covered_median_depths` inside)
        // 5. Reordered / short TSV row column bounds check (`:2460` fix)
        let sc2_mat = ContigBarcodeMatrix {
            contig: "NC_045512.2".to_string(),
            length: 29903,
            coding_start: 266,
            coding_end: 29674,
            total_lineages_searched: 2,
            invariant_coding_sites: 29000,
            lineages: vec![LineageEntry {
                id: "JN.1".to_string(),
                category: "Parental".to_string(),
                eggman_crosswalk: Some("JN.1".to_string()),
                member_profiles: vec!["JN.1".to_string()],
                n_defining_alleles: 3,
            }],
            sites: vec![
                DiagnosticAlleleRow {
                    pos: 1000,
                    ref_base: 'A',
                    alt_base: 'G',
                    lineage_indices: vec![0],
                },
                DiagnosticAlleleRow {
                    pos: 1500, // inside covered interval [1, 2000], uncalled -> depth = 320
                    ref_base: 'C',
                    alt_base: 'T',
                    lineage_indices: vec![0],
                },
                DiagnosticAlleleRow {
                    pos: 5000, // outside covered intervals [1, 2000] U [8000, 9000] -> depth = 0!
                    ref_base: 'G',
                    alt_base: 'A',
                    lineage_indices: vec![0],
                },
            ],
        };
        let mp_mat = ContigBarcodeMatrix {
            contig: "MP".to_string(),
            length: 982,
            coding_start: 1,
            coding_end: 982,
            total_lineages_searched: 2,
            invariant_coding_sites: 900,
            lineages: vec![LineageEntry {
                id: "EA3".to_string(),
                category: "Donor".to_string(),
                eggman_crosswalk: None,
                member_profiles: vec!["EA3".to_string()],
                n_defining_alleles: 2,
            }],
            sites: vec![
                DiagnosticAlleleRow {
                    pos: 25,
                    ref_base: 'A',
                    alt_base: 'G',
                    lineage_indices: vec![0],
                },
                DiagnosticAlleleRow {
                    pos: 715, // 3rd base of M2 split codon 9 `[25, 26, 715]`!
                    ref_base: 'C',
                    alt_base: 'T',
                    lineage_indices: vec![0],
                },
            ],
        };
        let sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "eggman_coarse".to_string(),
            pathogen_name: "test".to_string(),
            is_segmented: true,
            forbid_intra_segment_recomb: true,
            provenance: SidecarProvenance {
                profile_pack: "test".to_string(),
                pack_version: "0.2.0".to_string(),
                snapshot_date: "2026-12-11".to_string(),
                designation_release: None,
                usher_tree_date: None,
                input_sha256: BTreeMap::new(),
                matrix_sha256: "01234567".to_string(),
            },
            contigs: vec![sc2_mat, mp_mat],
            constellations: Vec::new(),
        };

        let json_v2 = r#"{
            "schema_version": "bircon-call/2",
            "primer_scheme_inferred": "artic_v4.1",
            "library_structure_inferred": "tiled_amplicon",
            "mask_policy": "bed_adopted_intact",
            "invariant_rho_estimate": 0.008,
            "contig_median_depths": { "gi|1798174254|ref|MN908947.3|": 0, "seg7|PP755596.1|MP": 250 },
            "contig_covered_median_depths": { "gi|1798174254|ref|MN908947.3|": 320, "seg7|PP755596.1|MP": 250 },
            "covered_intervals": {
                "Wuhan-Hu-1": [[1, 2000], [8000, 9000]],
                "PP755590.1": [[1, 982]]
            },
            "variants": [
                {
                    "contig": "gi|1798174254|ref|MN908947.3|",
                    "pos": 1000,
                    "positions": [1000],
                    "variant_type": "SNV",
                    "ref_allele": "A",
                    "alt_allele": "G",
                    "alt_depth": 85,
                    "depth": 100
                },
                {
                    "contig": "MN908947.3",
                    "pos": 1000,
                    "positions": [1000, 1001, 1002],
                    "variant_type": "MNM",
                    "ref_allele": "ACT",
                    "alt_allele": "GTT",
                    "alt_depth": 15,
                    "depth": 100
                },
                {
                    "contig": "seg7|PP755590.1|cds",
                    "pos": 25,
                    "positions": [25, 26, 715],
                    "variant_type": "SPLIT_CODON_MNM",
                    "ref_allele": "ATC",
                    "alt_allele": "GTT",
                    "alt_depth": 240,
                    "depth": 250
                }
            ]
        }"#;

        let parsed_json = observations_from_variant_table_str(json_v2, &sidecar, 100).unwrap();
        assert!(!parsed_json.coverage_assumed_from_median);
        assert_eq!(parsed_json.library_structure_inferred, "tiled_amplicon");

        let sc2_obs = &parsed_json.obs_by_contig["NC_045512.2"];
        assert_eq!(sc2_obs[0].pos, 1000);
        assert_eq!(sc2_obs[0].alt_count, 100); // 85% SNV + 15% MNM accumulated to 100!
        assert_eq!(sc2_obs[0].depth, 100);
        assert_eq!(sc2_obs[1].pos, 1500);
        assert_eq!(sc2_obs[1].depth, 320); // Inside [1, 2000], uses contig_covered_median_depths = 320 (not 0!)
        assert_eq!(sc2_obs[2].pos, 5000);
        assert_eq!(sc2_obs[2].depth, 0); // Outside covered_intervals -> depth = 0!

        let mp_obs = &parsed_json.obs_by_contig["MP"];
        assert_eq!(mp_obs[0].pos, 25);
        assert_eq!(mp_obs[0].alt_count, 240);
        assert_eq!(mp_obs[1].pos, 715);
        assert_eq!(mp_obs[1].alt_count, 240); // Mapped to 715 via positions[2], not 27!

        // Test TSV with reordered columns (REF at col 5 > ALT at col 2), truncated row safety,
        // clamped overflow (85 + 25 -> clamped to 100), and POSITIONS column for SPLIT_CODON_MNM!
        let tsv_v2 = concat!(
            "POS\tALT\tALT_DP\tDP\tPOSITIONS\tVARIANT_TYPE\tREGION\tREF\n",
            "1000\tG\n", // Truncated row (len=2 <= max_req_idx=7) -> must skip cleanly without panicking!
            "1000\tG\t85\t100\t1000\tSNV\tgi|1|MN908947.3\tA\n",
            "1000\tGTT\t25\t100\t1000,1001,1002\tMNM\tWuhan-Hu-1\tACT\n",
            "25\tGTT\t210\t220\t25,26,715\tSPLIT_CODON_MNM\tfoo|PP755590|bar\tATC\n"
        );
        let parsed_tsv = observations_from_variant_table_str(tsv_v2, &sidecar, 100).unwrap();
        assert!(parsed_tsv.coverage_assumed_from_median);
        let sc2_tsv = &parsed_tsv.obs_by_contig["NC_045512.2"];
        assert_eq!(sc2_tsv[0].alt_count, 100); // 85 + 25 = 110 clamped to depth 100!
        assert_eq!(sc2_tsv[0].depth, 100);
        let mp_tsv = &parsed_tsv.obs_by_contig["MP"];
        assert_eq!(mp_tsv[1].pos, 715);
        assert_eq!(mp_tsv[1].alt_count, 210);
    }

    #[test]
    fn test_kkt_gap_detects_suboptimal_vertex() {
        // 1. Verify exact capped-simplex Euclidean projection satisfies KKT conditions
        let mut y = vec![0.9, 0.7, -0.2, 0.4];
        let caps = vec![0.35, 0.40, 1.0, 1.0];
        project_capped_simplex(&mut y, &caps);
        let sum_y: f64 = y.iter().sum();
        assert!((sum_y - 1.0).abs() < 1e-12);
        assert!((y[0] - 0.35).abs() < 1e-12);
        assert!((y[1] - 0.40).abs() < 1e-12);
        assert!(y[2].abs() < 1e-12);
        assert!((y[3] - 0.25).abs() < 1e-12);

        // 2. Pure Lineage 0 data: vertex [1.0, 0.0] is optimal (gap == 0), while suboptimal vertex [0.0, 1.0]
        //    MUST report a large positive Frank-Wolfe KKT gap (old free_mass <= 1e-8 bug returned 0.0!).
        let mut obs = Vec::new();
        let mut col0 = Vec::new();
        let mut col1 = Vec::new();
        for k in 0..8 {
            let is_l0 = k < 4;
            obs.push(SiteObs {
                pos: 1000 + (k as u32) * 50,
                ref_base: 'A',
                alt_base: 'G',
                alt_count: if is_l0 { 400 } else { 0 },
                depth: 400,
                raw_depth: 400,
                lineage_indices: vec![if is_l0 { 0 } else { 1 }],
            });
            col0.push(if is_l0 { 1.0 } else { 0.0 });
            col1.push(if is_l0 { 0.0 } else { 1.0 });
        }
        let cols = vec![col0, col1];
        let unit_caps = vec![1.0, 1.0];

        let gap_opt_vertex =
            compute_simplex_kkt_gap(&obs, &cols, &unit_caps, &[1.0, 0.0], 0.005, 0.0015);
        assert_eq!(gap_opt_vertex, 0.0);

        let gap_subopt_vertex =
            compute_simplex_kkt_gap(&obs, &cols, &unit_caps, &[0.0, 1.0], 0.005, 0.0015);
        assert!(
            gap_subopt_vertex > 1.0,
            "Suboptimal vertex must have large positive KKT gap, got {}",
            gap_subopt_vertex
        );

        // Capped optimum: when cap0 = 0.30, w = [0.30, 0.70] is optimal on the capped simplex!
        let capped = vec![0.30, 1.0];
        let (w_cap_fit, _) = fit_simplex_beta_binomial(&obs, &cols, &capped, 0.005, 0.0015);
        assert!((w_cap_fit[0] - 0.30).abs() < 1e-9);
        let gap_cap_opt =
            compute_simplex_kkt_gap(&obs, &cols, &capped, &w_cap_fit, 0.005, 0.0015);
        assert!(
            gap_cap_opt < 1e-6,
            "Optimal capped vertex must have ~0 KKT gap, got {}",
            gap_cap_opt
        );
    }

    #[test]
    fn test_ci_scales_with_depth_and_correlation() {
        let make_mix_matrix_and_obs =
            |depth: u32, n_shared: usize, n_unique_each: usize| -> (ContigBarcodeMatrix, Vec<SiteObs>) {
                let mut sites = Vec::new();
                let mut obs = Vec::new();
                let mut pos = 1000u32;
                for _ in 0..n_shared {
                    sites.push(DiagnosticAlleleRow {
                        pos,
                        ref_base: 'A',
                        alt_base: 'G',
                        lineage_indices: vec![0, 1],
                    });
                    obs.push(SiteObs {
                        pos,
                        ref_base: 'A',
                        alt_base: 'G',
                        alt_count: depth,
                        depth,
                        raw_depth: depth,
                        lineage_indices: vec![0, 1],
                    });
                    pos += 50;
                }
                for l in 0..2 {
                    for _ in 0..n_unique_each {
                        sites.push(DiagnosticAlleleRow {
                            pos,
                            ref_base: 'C',
                            alt_base: 'T',
                            lineage_indices: vec![l],
                        });
                        obs.push(SiteObs {
                            pos,
                            ref_base: 'C',
                            alt_base: 'T',
                            alt_count: if l == 0 {
                                (depth * 60) / 100
                            } else {
                                (depth * 40) / 100
                            },
                            depth,
                            raw_depth: depth,
                            lineage_indices: vec![l],
                        });
                        pos += 50;
                    }
                }
                let mat = ContigBarcodeMatrix {
                    contig: "NC_045512.2".to_string(),
                    length: 29903,
                    coding_start: 266,
                    coding_end: 29674,
                    total_lineages_searched: 2,
                    invariant_coding_sites: 29000,
                    lineages: vec![
                        LineageEntry {
                            id: "L0".to_string(),
                            category: "Parental".to_string(),
                            eggman_crosswalk: None,
                            member_profiles: vec!["L0".to_string()],
                            n_defining_alleles: n_shared + n_unique_each,
                        },
                        LineageEntry {
                            id: "L1".to_string(),
                            category: "Parental".to_string(),
                            eggman_crosswalk: None,
                            member_profiles: vec!["L1".to_string()],
                            n_defining_alleles: n_shared + n_unique_each,
                        },
                    ],
                    sites,
                };
                (mat, obs)
            };

        let params = DemixParams::default();

        // 1. Depth scaling (`m = 2`, orthogonal barcodes: 0 shared, 10 unique each)
        let (mat_d50, obs_d50) = make_mix_matrix_and_obs(50, 0, 10);
        let (mat_d2000, obs_d2000) = make_mix_matrix_and_obs(2000, 0, 10);
        let sol_d50 = solve_contig_mdl(&mat_d50, &obs_d50, 0.001, &params);
        let sol_d2000 = solve_contig_mdl(&mat_d2000, &obs_d2000, 0.001, &params);
        let width_d50 = sol_d50.known_cis[0][1] - sol_d50.known_cis[0][0];
        let width_d2000 = sol_d2000.known_cis[0][1] - sol_d2000.known_cis[0][0];
        assert!(
            width_d50 > width_d2000 * 3.0,
            "Low-depth CI ({:.4}) must be much wider than high-depth CI ({:.4})",
            width_d50,
            width_d2000
        );

        // 2. Overdispersion (`rho`) scaling at fixed depth = 2000
        let sol_high_rho = solve_contig_mdl(&mat_d2000, &obs_d2000, 0.05, &params);
        let width_high_rho = sol_high_rho.known_cis[0][1] - sol_high_rho.known_cis[0][0];
        assert!(
            width_high_rho > width_d2000 * 3.0,
            "High-overdispersion CI ({:.4}) must be wider than low-rho CI ({:.4})",
            width_high_rho,
            width_d2000
        );

        // 3. Barcode correlation scaling (`m = 2`, both have 10 defining sites per lineage at depth 500:
        //    orthogonal = 0 shared + 10 unique vs correlated = 9 shared + 1 unique!)
        let (mat_orth, obs_orth) = make_mix_matrix_and_obs(500, 0, 10);
        let (mat_corr, obs_corr) = make_mix_matrix_and_obs(500, 9, 1);
        let sol_orth = solve_contig_mdl(&mat_orth, &obs_orth, 0.002, &params);
        let sol_corr = solve_contig_mdl(&mat_corr, &obs_corr, 0.002, &params);
        let width_orth = sol_orth.known_cis[0][1] - sol_orth.known_cis[0][0];
        let width_corr = sol_corr.known_cis[0][1] - sol_corr.known_cis[0][0];
        assert!(
            width_corr > width_orth * 2.0,
            "Correlated 9/10-shared CI ({:.4}) must be wider than orthogonal CI ({:.4})",
            width_corr,
            width_orth
        );

        // 4. `m == 1` catalog-invariant single-competitor CI: duplicating competitor L1 in the catalog
        //    must yield the EXACT same `[lo, 1.0]` CI!
        let mut clonal_obs = obs_corr.clone();
        for s in &mut clonal_obs {
            s.alt_count = if s.lineage_indices.contains(&0) { 500 } else { 0 };
        }
        let sol_clonal_2 = solve_contig_mdl(&mat_corr, &clonal_obs, 0.002, &params);
        assert_eq!(sol_clonal_2.support, vec![0]);

        let mut dup_mat = mat_corr.clone();
        let mut dup_obs = clonal_obs.clone();
        for extra_idx in 2..8 {
            dup_mat.lineages.push(LineageEntry {
                id: format!("L1_dup{}", extra_idx),
                category: "Parental".to_string(),
                eggman_crosswalk: None,
                member_profiles: vec![format!("L1_dup{}", extra_idx)],
                n_defining_alleles: 10,
            });
            for s in &mut dup_obs {
                if s.lineage_indices.contains(&1) {
                    s.lineage_indices.push(extra_idx);
                }
            }
        }
        dup_mat.total_lineages_searched = 8;
        let sol_clonal_dup = solve_contig_mdl(&dup_mat, &dup_obs, 0.002, &params);
        assert_eq!(sol_clonal_2.known_cis[0], sol_clonal_dup.known_cis[0]);
    }

    #[test]
    fn test_library_rho_gate_clonal_helper_and_insufficient_flu_segment() {
        // 1. Excluded zero-allele lineage 0 + clonal sublineage `af >= 0.85` helper + fallback lineage check
        let mut sites = Vec::new();
        let mut obs = Vec::new();
        // 8 universal trunk sites shared by L1, L2, and L3 (0% ref -> ancestral L0 `B` with 0 defining alleles is excluded!)
        for k in 0..8 {
            let pos = 1000 + (k as u32) * 50;
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'C',
                alt_base: 'T',
                lineage_indices: vec![1, 2, 3],
            });
            obs.push(SiteObs {
                pos,
                ref_base: 'C',
                alt_base: 'T',
                alt_count: 300,
                depth: 300,
                raw_depth: 300,
                lineage_indices: vec![1, 2, 3],
            });
        }
        // 2 extra unmodeled tip SNPs observed at 96.7% AF (`>= 0.85` -> absorbed as binary clonal private SNPs!)
        for k in 0..2 {
            let pos = 2000 + (k as u32) * 50;
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                lineage_indices: vec![],
            });
            obs.push(SiteObs {
                pos,
                ref_base: 'A',
                alt_base: 'G',
                alt_count: 290,
                depth: 300,
                raw_depth: 300,
                lineage_indices: vec![],
            });
        }
        // Distinct defining sites on L2 and L3 (0/300 observed so L1 is the true parent)
        for (l_idx, pos) in [(2usize, 3000u32), (3usize, 3100u32)] {
            sites.push(DiagnosticAlleleRow {
                pos,
                ref_base: 'G',
                alt_base: 'A',
                lineage_indices: vec![l_idx],
            });
            obs.push(SiteObs {
                pos,
                ref_base: 'G',
                alt_base: 'A',
                alt_count: 0,
                depth: 300,
                raw_depth: 300,
                lineage_indices: vec![l_idx],
            });
        }
        let mat = ContigBarcodeMatrix {
            contig: "NC_045512.2".to_string(),
            length: 29903,
            coding_start: 266,
            coding_end: 29674,
            total_lineages_searched: 4,
            invariant_coding_sites: 29000,
            lineages: vec![
                LineageEntry {
                    id: "B".to_string(),
                    category: "Reference".to_string(),
                    eggman_crosswalk: Some("B".to_string()),
                    member_profiles: vec!["B".to_string()],
                    n_defining_alleles: 0,
                },
                LineageEntry {
                    id: "L1".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: None,
                    member_profiles: vec!["L1".to_string()],
                    n_defining_alleles: 8,
                },
                LineageEntry {
                    id: "L2".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: None,
                    member_profiles: vec!["L2".to_string()],
                    n_defining_alleles: 9,
                },
                LineageEntry {
                    id: "L3".to_string(),
                    category: "Parental".to_string(),
                    eggman_crosswalk: None,
                    member_profiles: vec!["L3".to_string()],
                    n_defining_alleles: 9,
                },
            ],
            sites,
        };
        let sol_clonal = solve_contig_mdl(&mat, &obs, 0.005, &DemixParams::default());
        assert_eq!(sol_clonal.support, vec![1]);
        assert_eq!(sol_clonal.n_residual_sites, 2);
        assert_eq!(sol_clonal.residual_mass, 0.0);

        // Verify `:893` fallback picks first non-excluded lineage (`1`) rather than excluded `0` (`B`)
        let fallback_params = DemixParams {
            max_support: 0,
            max_clonal_private_snps: 0,
            novel_header_bits: 5000.0,
            ..DemixParams::default()
        };
        let sol_fb = solve_contig_mdl(&mat, &obs, 0.005, &fallback_params);
        assert_eq!(sol_fb.support, vec![1]);

        // Verify `0.70 <= af < 0.85` (e.g. 78% mixture allele) is NOT absorbed as a clonal binary private SNP
        let mut sub85_obs = obs.clone();
        for s in &mut sub85_obs {
            if s.pos == 2000 || s.pos == 2050 {
                s.alt_count = 234; // 234 / 300 = 0.78 < 0.85
            }
        }
        let base_l1: Vec<f64> = sub85_obs
            .iter()
            .map(|s| if s.lineage_indices.contains(&1) { 1.0 } else { 0.0 })
            .collect();
        assert!(
            evaluate_clonal_sublineage_candidate(
                &sub85_obs, &base_l1, 4, 29409, 6.0, 0.005, 0.0015, 12
            )
            .is_none()
        );

        // 2. Segmented flu with 1 segment having only 2 covered barcode sites (`INSUFFICIENT_BARCODE_COVERAGE`):
        //    must be excluded from `n_eval_segs` mean abundance denominator and `segments_evaluated`,
        //    while listed in `segments_missing`!
        let make_flu_seg = |name: &str| ContigBarcodeMatrix {
            contig: name.to_string(),
            length: 1500,
            coding_start: 1,
            coding_end: 1500,
            total_lineages_searched: 2,
            invariant_coding_sites: 1400,
            lineages: vec![
                LineageEntry {
                    id: "EA3".to_string(),
                    category: "Donor".to_string(),
                    eggman_crosswalk: None,
                    member_profiles: vec!["EA3".to_string()],
                    n_defining_alleles: 6,
                },
                LineageEntry {
                    id: "Am1".to_string(),
                    category: "Donor".to_string(),
                    eggman_crosswalk: None,
                    member_profiles: vec!["Am1".to_string()],
                    n_defining_alleles: 6,
                },
            ],
            sites: (0..6)
                .map(|k| DiagnosticAlleleRow {
                    pos: 100 + k * 50,
                    ref_base: 'A',
                    alt_base: 'G',
                    lineage_indices: vec![0],
                })
                .collect(),
        };
        let flu_sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "eggman_coarse".to_string(),
            pathogen_name: "influenza_a_8seg".to_string(),
            is_segmented: true,
            forbid_intra_segment_recomb: true,
            provenance: SidecarProvenance {
                profile_pack: "influenza_a_8seg".to_string(),
                pack_version: "2026.11".to_string(),
                snapshot_date: "2026-11-16".to_string(),
                designation_release: None,
                usher_tree_date: None,
                input_sha256: BTreeMap::new(),
                matrix_sha256: "beefcafe".to_string(),
            },
            contigs: vec![make_flu_seg("HA"), make_flu_seg("PB1")],
            constellations: Vec::new(),
        };
        let mut flu_obs = BTreeMap::new();
        flu_obs.insert(
            "HA".to_string(),
            flu_sidecar.contigs[0]
                .sites
                .iter()
                .map(|s| SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: 200,
                    depth: 200,
                    raw_depth: 200,
                    lineage_indices: vec![0],
                })
                .collect(),
        );
        // PB1 has only 2 covered sites (< 5 required) -> INSUFFICIENT_BARCODE_COVERAGE
        flu_obs.insert(
            "PB1".to_string(),
            flu_sidecar.contigs[1]
                .sites
                .iter()
                .enumerate()
                .map(|(idx, s)| SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: if idx < 2 { 50 } else { 0 },
                    depth: if idx < 2 { 50 } else { 0 },
                    raw_depth: if idx < 2 { 50 } else { 0 },
                    lineage_indices: vec![0],
                })
                .collect(),
        );

        let flu_partial = demix_from_observations(
            "flu_partial",
            &flu_sidecar,
            &flu_obs,
            None,
            0.004,
            "flu_h5n1_universal",
            "segment_end_amplicon",
            "bed_adopted_intact",
            false,
            &DemixParams::default(),
        )
        .unwrap();
        assert_eq!(flu_partial.verdict, CisTransVerdict::Indeterminate);
        assert_eq!(flu_partial.abundances[0].theta, 1.0); // Divided by n_eval_segs = 1, NOT diluted to 0.5 by PB1!
        let conc = flu_partial.segment_concordance.unwrap();
        assert_eq!(conc.segments_evaluated, 1);
        assert_eq!(conc.segments_missing, vec!["PB1".to_string()]);
        assert_eq!(conc.concordance_summary, "PARTIAL_SEGMENT_COVERAGE");

        // 3. Unified `consensus_mixture_gate_blocked` across SC2 and Flu -> forces SampleMixture
        let blocked_params = DemixParams {
            consensus_mixture_gate_blocked: true,
            ..DemixParams::default()
        };
        let sc2_sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "eggman_coarse".to_string(),
            pathogen_name: "sars_cov2_wuhan".to_string(),
            is_segmented: false,
            forbid_intra_segment_recomb: false,
            provenance: flu_sidecar.provenance.clone(),
            contigs: vec![mat],
            constellations: Vec::new(),
        };
        let sc2_blocked = demix_from_observations(
            "sc2_blocked",
            &sc2_sidecar,
            &BTreeMap::from([("NC_045512.2".to_string(), obs)]),
            None,
            0.005,
            "artic_v4.1",
            "tiled_amplicon",
            "bed_adopted_intact",
            false,
            &blocked_params,
        )
        .unwrap();
        assert_eq!(sc2_blocked.rho_overdispersion, 0.025); // Floored to 0.025 on tiled_amplicon!
        assert_eq!(sc2_blocked.verdict, CisTransVerdict::SampleMixture);
        assert!(sc2_blocked.consensus_mixture_gate_blocked);
        assert!(sc2_blocked.breakpoints.is_empty());
    }
}
