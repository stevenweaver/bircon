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

use crate::pack::{ BarcodeSidecar, ConstellationMapEntry, ContigBarcodeMatrix };
use crate::phasing::{ summarize_phasing, BreakpointInterval, CisTransVerdict, PhasingSummary };
use crate::stats::{
    beta_binomial_log2_and_grad, beta_binomial_log2_pmf, log2_binom, project_onto_simplex,
};
#[cfg(not(target_arch = "wasm32"))]
use crate::stats::estimate_error_and_overdispersion_from_invariant;

#[derive(Debug, Clone)]
pub struct DemixParams {
    pub min_qual: u8,          // default 20 (BAM mode)
    pub min_site_depth: u32,   // default 10
    pub min_abundance: f64,    // default 0.01 (1% reporting floor)
    pub max_support: usize,    // default 8
    pub min_pair_depth: u32,   // default 5 for cis/trans phasing
    pub background_error: f64, // default 0.0015 (estimated from invariant coding sites in BAM mode)
    pub override_rho: Option<f64>,
    /// When set (e.g. via `--consensus-json` where `is_sample_mixture == true`), gates off `ISOLATE_MOSAIC` calling.
    pub consensus_mixture_gate_blocked: bool,
}

impl Default for DemixParams {
    fn default() -> Self {
        Self {
            min_qual: 20,
            min_site_depth: 10,
            min_abundance: 0.01,
            max_support: 8,
            min_pair_depth: 5,
            background_error: 0.0015,
            override_rho: None,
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
    pub breakpoint_ci: Option<BreakpointInterval>,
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
    pub breakpoint_ci: Option<BreakpointInterval>,
    pub identifiability: ContigIdentifiability,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub per_segment: Option<Vec<SegmentMixtureResult>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub segment_concordance: Option<SegmentConcordance>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub phasing_details: Option<PhasingSummary>,
    pub provenance: MixtureProvenance,
}

fn project_capped_simplex(v: &mut [f64], max_w: &[f64]) {
    project_onto_simplex(v);
    for _pass in 0..3 {
        let mut capped_mass = 0.0;
        let mut uncapped_idx = Vec::new();
        let mut any_exceed = false;
        for i in 0..v.len() {
            let cap = max_w.get(i).copied().unwrap_or(1.0);
            if v[i] > cap + 1e-12 {
                v[i] = cap;
                capped_mass += cap;
                any_exceed = true;
            } else if (v[i] - cap).abs() <= 1e-12 && cap < 1.0 {
                v[i] = cap;
                capped_mass += cap;
            } else {
                uncapped_idx.push(i);
            }
        }
        if !any_exceed || uncapped_idx.is_empty() {
            break;
        }
        let rem = (1.0 - capped_mass).max(0.0);
        if rem <= 1e-12 {
            for &i in &uncapped_idx {
                v[i] = 0.0;
            }
            break;
        }
        let mut sub: Vec<f64> = uncapped_idx.iter().map(|&i| v[i] / rem).collect();
        project_onto_simplex(&mut sub);
        for (k_i, &i) in uncapped_idx.iter().enumerate() {
            v[i] = sub[k_i] * rem;
        }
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
    let n_sites = obs.len();
    let bg = p_bg.clamp(5e-4, 0.02);
    let scale = (1.0 - 2.0 * bg).max(0.90);
    if m == 0 {
        return (Vec::new(), f64::NEG_INFINITY);
    }
    if m == 1 {
        let mut ll = 0.0;
        for j in 0..n_sites {
            let p_obs = bg + scale * design_cols[0][j].clamp(0.0, 1.0);
            ll += beta_binomial_log2_pmf(obs[j].alt_count, obs[j].depth, p_obs, rho);
        }
        return (vec![1.0], ll);
    }

    let mut w = vec![1.0 / (m as f64); m];
    project_capped_simplex(&mut w, max_w);
    let eval_ll_and_grad = |weights: &[f64], grad_out: &mut [f64]| -> f64 {
        grad_out.fill(0.0);
        let mut total_ll = 0.0;
        for j in 0..n_sites {
            let mut pj = 0.0;
            for c in 0..m {
                pj += weights[c] * design_cols[c][j];
            }
            let p_obs = bg + scale * pj.clamp(0.0, 1.0);
            let (ll_j, d_dp) =
                beta_binomial_log2_and_grad(obs[j].alt_count, obs[j].depth, p_obs, rho);
            total_ll += ll_j;
            for c in 0..m {
                grad_out[c] += d_dp * scale * design_cols[c][j];
            }
        }
        total_ll
    };

    let mut grad = vec![0.0; m];
    let mut cur_ll = eval_ll_and_grad(&w, &mut grad);
    let mut step = 0.05;

    for _iter in 0..160 {
        let g_max = grad
            .iter()
            .fold(0.0f64, |acc, &x| acc.max(x.abs()))
            .max(1.0);
        let mut improved = false;
        let mut alpha = step / g_max;
        for _bt in 0..12 {
            let mut cand = vec![0.0; m];
            for c in 0..m {
                cand[c] = w[c] + alpha * grad[c];
            }
            project_capped_simplex(&mut cand, max_w);
            let mut diff_norm = 0.0;
            for c in 0..m {
                diff_norm += (cand[c] - w[c]).abs();
            }
            if diff_norm < 1e-9 {
                break;
            }
            let mut next_grad = vec![0.0; m];
            let cand_ll = eval_ll_and_grad(&cand, &mut next_grad);
            if cand_ll > cur_ll + 1e-7 {
                w = cand;
                cur_ll = cand_ll;
                grad = next_grad;
                step = (step * 1.25).min(2.0);
                improved = true;
                break;
            }
            alpha *= 0.4;
        }
        if !improved {
            step *= 0.5;
            if step < 1e-7 {
                break;
            }
        }
    }

    (w, cur_ll)
}

/// Compute approximate 95% CIs on fitted simplex abundances from observed Beta-Binomial Fisher information.
fn compute_abundance_cis(
    obs: &[SiteObs],
    design_cols: &[Vec<f64>],
    w: &[f64],
    rho: f64,
) -> Vec<[f64; 2]> {
    let m = w.len();
    let mut cis = Vec::with_capacity(m);
    let eps = 1e-4;
    for c in 0..m {
        // Numerical 2nd derivative along simplex tangent `e_c - w`
        let mut diag_info = 0.0;
        for j in 0..obs.len() {
            let mut pj = 0.0;
            for k in 0..m {
                pj += w[k] * design_cols[k][j];
            }
            let dir = design_cols[c][j] - pj;
            if dir.abs() < 1e-9 {
                continue;
            }
            let p_plus = (pj + eps * dir).clamp(1e-6, 1.0 - 1e-6);
            let p_minus = (pj - eps * dir).clamp(1e-6, 1.0 - 1e-6);
            let (_, g_plus) =
                beta_binomial_log2_and_grad(obs[j].alt_count, obs[j].depth, p_plus, rho);
            let (_, g_minus) =
                beta_binomial_log2_and_grad(obs[j].alt_count, obs[j].depth, p_minus, rho);
            // Convert bits second derivative to nats (`* ln(2)`):
            let d2_ln = ((g_plus - g_minus) / (2.0 * eps * dir)).min(0.0) * std::f64::consts::LN_2;
            diag_info += (-d2_ln) * dir * dir;
        }
        let se = if diag_info > 1e-6 {
            (1.0 / diag_info).sqrt().min(0.5)
        } else {
            0.05
        };
        let lo = ((w[c] - 1.96 * se).clamp(0.0, 1.0) * 1e4).round() / 1e4;
        let hi = ((w[c] + 1.96 * se).clamp(0.0, 1.0) * 1e4).round() / 1e4;
        cis.push([lo, hi]);
    }
    cis
}

/// Strictly monotone Rissanen code length (in bits) for transmitting a novel haplotype column with
/// `n_u` active continuous per-position allele frequencies (`f_j in (0, 1]`) across coding space `coding_space`:
///   `C_res(U, f_U) = log2 C(max(coding_space, 2*n_sites + 4), |U|) + sum_{j in U} 0.5*log2(d_eff_j) + 0.5*log2(N_eff)`
/// Clamping `g_eff >= 2 * n_sites + 4` guarantees `log2 C(g_eff, |U|)` is strictly monotone increasing
/// for every `0 <= |U| <= n_sites`, and `sum_{j in U} 0.5*log2(d_eff_j)` charges explicitly for WHAT
/// continuous frequency is transmitted at each active site (`DESIGN.md:146`).
pub fn monotone_residual_code_bits(
    coding_space: usize,
    n_sites: usize,
    n_u: usize,
    freq_param_bits_sum: f64,
    rissanen_param_bits: f64,
) -> f64 {
    const NOVEL_HEADER_BITS: f64 = 48.0;
    if n_u == 0 {
        return NOVEL_HEADER_BITS + rissanen_param_bits;
    }
    let g_eff = coding_space.max(2 * n_sites + 4).max(2 * n_u + 4);
    NOVEL_HEADER_BITS + log2_binom(g_eff, n_u) + freq_param_bits_sum + rissanen_param_bits
}
fn equivalence_class_id_for_members(members: &[String]) -> String {
    let mut sorted = members.to_vec();
    sorted.sort();
    sorted.dedup();
    let joined = sorted.join("\0");
    let hex = crate::sha256::sha256_bytes(joined.as_bytes());
    format!("cls_{}", &hex[..8])
}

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
    for j in 0..obs.len() {
        let mut pj = 0.0;
        for c in 0..m {
            pj += w[c] * design_cols[c][j];
        }
        let p_obs = bg + scale * pj.clamp(0.0, 1.0);
        let (_, d_dp) = beta_binomial_log2_and_grad(obs[j].alt_count, obs[j].depth, p_obs, rho);
        for c in 0..m {
            grad[c] += d_dp * scale * design_cols[c][j];
        }
    }
    let mut free_mass = 0.0f64;
    let mut wg_sum = 0.0f64;
    for c in 0..m {
        let cap = max_w.get(c).copied().unwrap_or(1.0);
        if w[c] > 1e-8 && w[c] < cap - 1e-6 {
            free_mass += w[c];
            wg_sum += w[c] * grad[c];
        }
    }
    if free_mass <= 1e-8 {
        return 0.0;
    }
    let lam = wg_sum / free_mass;
    let mut max_viol = 0.0f64;
    for c in 0..m {
        let cap = max_w.get(c).copied().unwrap_or(1.0);
        if w[c] < cap - 1e-6 {
            max_viol = max_viol.max(grad[c] - lam);
        }
    }
    let per_site = max_viol / (obs.len() as f64);
    ((per_site.max(0.0)) * 1e9).round() / 1e9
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

/// Core MDL solver on a single contig/segment.
pub fn solve_contig_mdl(
    matrix: &ContigBarcodeMatrix,
    obs: &[SiteObs],
    rho: f64,
    params: &DemixParams,
) -> MdlSolution {
    let total_l = matrix.total_lineages_searched.max(matrix.lineages.len()).max(1);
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
    // Effective Beta-Binomial Fisher sample size across evaluated barcode loci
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

    // Identifiability guard for reference-identical ancestral columns (`n_defining_alleles == 0`, e.g. SC2 `B`):
    // An all-zero column has zero derived markers and can otherwise act as a reference-matching slack sink
    // when amplicons dip slightly below 1.0. If universal post-reference trunk sites exist (shared by >=90%
    // of derived lineages, e.g. SC2 `C3037T`, `C14408T`, `A23403G`) and their median reference allele fraction
    // is `< 0.02`, the ancestral reference lineage is physically absent and excluded from candidate supports!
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
            let carriers = non_zero_lins.iter().filter(|&&l| b_cols[l][j] > 0.5).count();
            if carriers == non_zero_lins.len() {
                let ref_frac = 1.0 - ((s.alt_count as f64) / (s.depth as f64));
                trunk_ref_fracs.push(ref_frac.clamp(0.0, 1.0));
            }
        }
        if !trunk_ref_fracs.is_empty() {
            trunk_ref_fracs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let med_ref = trunk_ref_fracs[trunk_ref_fracs.len() / 2];
            for l in 0..n_lin {
                if matrix.lineages[l].n_defining_alleles == 0 {
                    if med_ref < 0.05 {
                        excluded_zero_col[l] = true;
                        max_zero_col_theta[l] = 0.0;
                    } else {
                        max_zero_col_theta[l] = (med_ref + 0.04).min(1.0);
                    }
                }
            }
        }
    }

    // Helper: evaluate known-only support `S`
    let eval_known_support = |supp: &[usize]| -> MdlSolution {
        let cols: Vec<Vec<f64>> = supp.iter().map(|&l| b_cols[l].clone()).collect();
        let max_w: Vec<f64> = supp.iter().map(|&l| max_zero_col_theta[l]).collect();
        let (w, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg);
        let k = supp.len();
        let model_bits = log2_binom(total_l, k) + (k as f64) * rissanen_param_bits;
        let data_bits = -ll_bits;
        let cis = compute_abundance_cis(obs, &cols, &w, rho);
        let kkt_gap = compute_simplex_kkt_gap(obs, &cols, &max_w, &w, rho, p_bg);
        MdlSolution {
            support: supp.to_vec(),
            known_thetas: w,
            known_cis: cis,
            residual_mass: 0.0,
            n_residual_sites: 0,
            total_bits: model_bits + data_bits,
            model_bits,
            data_bits,
            solver_kkt_gap: kkt_gap,
        }
    };

    // Helper: evaluate clonal descendant sublineage of a single known clade `l` (`theta_l = 1.0`),
    // where `>= 90%` of `l`'s defining alleles are fixed in the sample AND `<= 12` derived branch SNPs
    // (`b_cols[l][j] == 0.0`, `AF_j >= 0.70`) sit in cis on top of `l` (e.g. `AY.4` descending from `B.1.617.2`).
    let g_eff = coding_space.max(2 * n_sites + 4);
    let eval_clonal_sublineage = |l: usize| -> Option<MdlSolution> {
        let mut n_def_cov = 0usize;
        let mut n_def_ret = 0usize;
        for (j, s) in obs.iter().enumerate() {
            if b_cols[l][j] > 0.5 && s.depth >= 20 {
                n_def_cov += 1;
                if (s.alt_count as f64) / (s.depth as f64) >= 0.50 {
                    n_def_ret += 1;
                }
            }
        }
        if n_def_cov < 8 || n_def_ret * 10 < n_def_cov * 9 {
            return None;
        }
        let mut col = b_cols[l].clone();
        let mut branch_gains: Vec<(f64, usize, f64, f64)> = Vec::new();
        let marginal_idx_bits = (log2_binom(g_eff, 1)).max(10.0);
        for (j, s) in obs.iter().enumerate() {
            if col[j] > 0.5 || s.depth < 20 {
                continue;
            }
            let af = (s.alt_count as f64) / (s.depth as f64);
            if af < 0.70 {
                continue;
            }
            let p0 = p_bg;
            let p1 = p_bg + scale_bg * af.clamp(0.70, 1.0);
            let cost0 = -beta_binomial_log2_pmf(s.alt_count, s.depth, p0, rho);
            let f_bits = 0.5 * site_d_eff[j].log2();
            let cost1 = marginal_idx_bits + f_bits - beta_binomial_log2_pmf(s.alt_count, s.depth, p1, rho);
            if cost1 + 2.0 < cost0 {
                branch_gains.push((cost0 - cost1, j, af.clamp(0.70, 1.0), f_bits));
            }
        }
        if branch_gains.is_empty() || branch_gains.len() > 12 {
            return None;
        }
        let mut n_priv = 0usize;
        let mut priv_freq_bits = 0.0f64;
        for &(_gain, j, af_val, f_bits) in &branch_gains {
            col[j] = af_val;
            n_priv += 1;
            priv_freq_bits += f_bits;
        }
        let cols = vec![col];
        let (_, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &[1.0], rho, p_bg);
        let cis = compute_abundance_cis(obs, &cols, &[1.0], rho);
        let model_bits = log2_binom(total_l, 1)
            + rissanen_param_bits
            + log2_binom(g_eff, n_priv)
            + priv_freq_bits;
        let data_bits = -ll_bits;
        Some(MdlSolution {
            support: vec![l],
            known_thetas: vec![1.0],
            known_cis: cis,
            residual_mass: 0.0,
            n_residual_sites: n_priv,
            total_bits: model_bits + data_bits,
            model_bits,
            data_bits,
            solver_kkt_gap: 0.0,
        })
    };

    // Helper: evaluate support `S` + synthetic continuous-frequency novel haplotype column (`f_col[j] in [0.0, 1.0]`, DESIGN.md:146)
    let eval_with_residual = |supp: &[usize], init_res: f64| -> MdlSolution {
        let k = supp.len();
        let mut f_col = vec![0.0f64; n_sites];

        let mut cur_known_w = if k == 0 {
            Vec::new()
        } else {
            vec![(1.0 - init_res) / (k as f64); k]
        };
        let mut cur_res_w = if k == 0 { 1.0 } else { init_res.clamp(0.05, 0.95) };
        let mut cur_nu = 0usize;

        for _outer in 0..5 {
            // Strictly positive marginal locus-index bits at current `cur_nu`
            let marginal_idx_bits =
                (log2_binom(g_eff, cur_nu + 1) - log2_binom(g_eff, cur_nu)).max(6.0);

            let mut next_nu = 0usize;
            for j in 0..n_sites {
                let mut qj = 0.0;
                for (idx, &l) in supp.iter().enumerate() {
                    qj += cur_known_w[idx] * b_cols[l][j];
                }
                let kj = obs[j].alt_count;
                let dj = obs[j].depth;
                if dj == 0 || cur_res_w <= 1e-4 {
                    f_col[j] = 0.0;
                    continue;
                }
                let p0 = p_bg + scale_bg * qj.clamp(0.0, 1.0);
                let cost0 = -beta_binomial_log2_pmf(kj, dj, p0, rho);

                // Optimal continuous residual frequency `f_j in (0, 1]` at site `j`
                let obs_af = (kj as f64) / (dj as f64);
                let f_plug = ((obs_af - qj) / cur_res_w.max(0.02)).clamp(0.02, 1.0);
                let freq_param_bits = 0.5 * site_d_eff[j].log2();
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

            // 2. Refit simplex weights `(theta_S, theta_res)` holding continuous `f_col` fixed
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
        for j in 0..n_sites {
            if f_col[j] > 1e-4 {
                n_u += 1;
                freq_bits_sum += 0.5 * site_d_eff[j].log2();
            }
        }
        let res_code_bits = if cur_res_w > 1e-4 && n_u > 0 {
            monotone_residual_code_bits(
                coding_space,
                n_sites,
                n_u,
                freq_bits_sum,
                rissanen_param_bits,
            )
        } else {
            monotone_residual_code_bits(coding_space, n_sites, 0, 0.0, rissanen_param_bits)
        };

        let mut cols: Vec<Vec<f64>> = supp.iter().map(|&l| b_cols[l].clone()).collect();
        cols.push(f_col);
        let max_w: Vec<f64> = supp
            .iter()
            .map(|&l| max_zero_col_theta[l])
            .chain(std::iter::once(1.0))
            .collect();
        let (w_all, ll_bits) = fit_simplex_beta_binomial(obs, &cols, &max_w, rho, p_bg);
        let cis_all = compute_abundance_cis(obs, &cols, &w_all, rho);

        let model_bits =
            log2_binom(total_l, k) + (k as f64) * rissanen_param_bits + res_code_bits;
        let data_bits = -ll_bits;

        let kkt_gap = compute_simplex_kkt_gap(obs, &cols, &max_w, &w_all, rho, p_bg);
        MdlSolution {
            support: supp.to_vec(),
            known_thetas: w_all[..k].to_vec(),
            known_cis: cis_all[..k].to_vec(),
            residual_mass: w_all[k],
            n_residual_sites: n_u,
            total_bits: model_bits + data_bits,
            model_bits,
            data_bits,
            solver_kkt_gap: kkt_gap,
        }
    };

    // Step 1: Forward stepwise selection over known lineages `1..=max_support`.
    // Every admitted lineage in a candidate `k`-component model MUST retain non-collapsed simplex weight
    // `>= params.min_abundance` so forward selection genuinely halts before `max_support` on low-complexity
    // mixtures rather than accumulating sub-1% noise components and hiding them post-hoc!
    let mut best_known: Option<MdlSolution> = None;
    let mut active_supp: Vec<usize> = Vec::new();
    let mut forward_path: Vec<Vec<usize>> = vec![Vec::new()];

    for _step in 0..params.max_support.min(n_lin) {
        let mut best_cand: Option<MdlSolution> = None;
        for l in 0..n_lin {
            if active_supp.contains(&l) || excluded_zero_col[l] {
                continue;
            }
            let mut trial = active_supp.clone();
            trial.push(l);
            let sol = eval_known_support(&trial);
            // Require every component in `trial` to carry supported simplex mass `>= min_abundance`
            if trial.len() > 1 && sol.known_thetas.iter().any(|&w| w < params.min_abundance) {
                continue;
            }
            if best_cand
                .as_ref()
                .map_or(true, |b| sol.total_bits < b.total_bits)
            {
                best_cand = Some(sol);
            }
        }
        let Some(cand) = best_cand else { break };
        if best_known
            .as_ref()
            .map_or(true, |b| cand.total_bits + 1e-6 < b.total_bits)
        {
            active_supp = cand.support.clone();
            forward_path.push(active_supp.clone());
            best_known = Some(cand);
        } else {
            break;
        }
    }

    // Backward pruning pass on known-only support (removes any stepping-stone ancestor whose weight collapsed)
    if let Some(mut bk) = best_known {
        loop {
            if bk.support.len() <= 1 {
                break;
            }
            let mut improved_drop: Option<MdlSolution> = None;
            for drop_i in 0..bk.support.len() {
                let mut sub = bk.support.clone();
                sub.remove(drop_i);
                let sol = eval_known_support(&sub);
                if sol.total_bits + 1e-6 < bk.total_bits
                    && improved_drop
                        .as_ref()
                        .map_or(true, |d| sol.total_bits < d.total_bits)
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

    let mut global_best = best_known.unwrap_or_else(|| eval_known_support(&[0]));
    for l in 0..n_lin {
        if !excluded_zero_col[l] {
            if let Some(sub_sol) = eval_clonal_sublineage(l) {
                if sub_sol.total_bits + 1e-6 < global_best.total_bits {
                    global_best = sub_sol;
                }
            }
        }
    }

    // Step 2: Evaluate residual/novel haplotype candidates (`S = []` pure OOD + `S` along forward/pruned path)
    // Deduplicate supports to test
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
    // Also check if dropping tiny-weight known lineages from a winning residual solution reduces MDL further
    if global_best.residual_mass >= params.min_abundance && !global_best.support.is_empty() {
        loop {
            let mut better_res: Option<MdlSolution> = None;
            for i in 0..global_best.support.len() {
                if global_best.known_thetas[i] < 0.05 {
                    let mut sub = global_best.support.clone();
                    sub.remove(i);
                    let sol = eval_with_residual(&sub, global_best.residual_mass.clamp(0.1, 0.95));
                    if sol.total_bits + 1e-6 < global_best.total_bits
                        && better_res
                            .as_ref()
                            .map_or(true, |b| sol.total_bits < b.total_bits)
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

    // Filter out trace numerical noise `< min_abundance` and renormalize reported known weights if residual==0
    let mut filt_supp = Vec::new();
    let mut filt_w = Vec::new();
    let mut filt_ci = Vec::new();
    for i in 0..global_best.support.len() {
        if global_best.known_thetas[i] >= params.min_abundance {
            filt_supp.push(global_best.support[i]);
            filt_w.push(global_best.known_thetas[i]);
            filt_ci.push(global_best.known_cis[i]);
        }
    }
    let mut res_mass = if global_best.residual_mass >= params.min_abundance {
        global_best.residual_mass
    } else {
        0.0
    };
    let tot_mass: f64 = filt_w.iter().sum::<f64>() + res_mass;
    if tot_mass > 0.0 {
        for x in &mut filt_w {
            *x = ((*x / tot_mass) * 1e4).round() / 1e4;
        }
        res_mass = ((res_mass / tot_mass) * 1e4).round() / 1e4;
    }

    global_best.support = filt_supp;
    global_best.known_thetas = filt_w;
    global_best.known_cis = filt_ci;
    global_best.residual_mass = res_mass;
    if res_mass == 0.0 {
        global_best.n_residual_sites = 0;
    }
    global_best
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
    let total_l = matrix.total_lineages_searched.max(matrix.lineages.len()).max(1);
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
        let mut n_def_cov = 0usize;
        let mut n_def_ret = 0usize;
        for (j, s) in obs.iter().enumerate() {
            if b_cols[l][j] > 0.5 && s.depth >= 20 {
                n_def_cov += 1;
                if (s.alt_count as f64) / (s.depth as f64) >= 0.50 {
                    n_def_ret += 1;
                }
            }
        }
        if n_def_cov >= 8 && n_def_ret * 10 >= n_def_cov * 9 {
            let mut col = b_cols[l].clone();
            let marginal_idx_bits = log2_binom(g_eff, 1).max(10.0);
            let mut n_priv = 0usize;
            let mut priv_freq_bits = 0.0f64;
            for (j, s) in obs.iter().enumerate() {
                if col[j] > 0.5 || s.depth < 20 {
                    continue;
                }
                let af = (s.alt_count as f64) / (s.depth as f64);
                if af < 0.70 {
                    continue;
                }
                let cost0 = -beta_binomial_log2_pmf(s.alt_count, s.depth, p_bg, rho);
                let f_bits = 0.5 * site_d_eff[j].log2();
                let p1 = p_bg + scale_bg * af.clamp(0.70, 1.0);
                let cost1 = marginal_idx_bits + f_bits - beta_binomial_log2_pmf(s.alt_count, s.depth, p1, rho);
                if cost1 + 2.0 < cost0 {
                    col[j] = af.clamp(0.70, 1.0);
                    n_priv += 1;
                    priv_freq_bits += f_bits;
                }
            }
            if n_priv > 0 && n_priv <= 12 {
                let (_, ll_sub) = fit_simplex_beta_binomial(obs, &[col], &[1.0], rho, p_bg);
                let m_sub = log2_binom(total_l, 1) + rissanen_param_bits + log2_binom(g_eff, n_priv) + priv_freq_bits;
                best_bits = best_bits.min(m_sub - ll_sub);
            }
        }
    }
    best_bits
}

fn solve_contig_with_identifiability(
    matrix: &ContigBarcodeMatrix,
    raw_obs: &[SiteObs],
    rho: f64,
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
            let (raw_dp, unm_dp) = raw_lookup.get(&(ms.pos, ms.alt_base)).copied().unwrap_or((0, 0));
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
                catalog_lineages_total: catalog_total,
                distinct_covered_classes: 0,
                dropout_unidentifiable_lineages: matrix
                    .lineages
                    .iter()
                    .flat_map(|l| l.member_profiles.clone())
                    .collect(),
                support_gram_condition_number: None,
                solver_kkt_gap: 0.0,
                solver_converged: false,
            },
            insufficient_coverage: true,
        };
    }

    // Step 1 (Pre-Solve Quotient): Partition catalog lineages by exact signature over `filt_obs`,
    // separating dropout-erased lineages (`n_defining_alleles > 0` with `usable_defs == 0`) from true `B`.
    let mut dropout_unidentifiable: Vec<String> = Vec::new();
    let mut sig_to_cidx: HashMap<(bool, Vec<u8>), usize> = HashMap::new();
    let mut class_lins: Vec<Vec<usize>> = Vec::new();
    let mut class_sigs: Vec<Vec<u8>> = Vec::new();
    let mut l_to_cidx: Vec<Option<usize>> = vec![None; catalog_total];

    for l in 0..catalog_total {
        let sig: Vec<u8> = filt_obs
            .iter()
            .map(|s| u8::from(s.lineage_indices.contains(&l)))
            .collect();
        let usable_defs = sig.iter().filter(|&&b| b == 1).count();
        let total_defs = matrix.lineages[l].n_defining_alleles;
        if total_defs > 0 && usable_defs == 0 {
            if matrix.lineages[l].member_profiles.is_empty() {
                dropout_unidentifiable.push(matrix.lineages[l].id.clone());
            } else {
                dropout_unidentifiable.extend(matrix.lineages[l].member_profiles.iter().cloned());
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
        let eggman_cw = if lins.iter().all(|&l| matrix.lineages[l].eggman_crosswalk == first_cw) {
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
                for j in 0..q_filt_obs.len() {
                    if class_sigs[ca][j] == 1 && class_sigs[cb][j] == 1 {
                        acc += site_d_eff[j];
                    }
                }
                g_mat[a][b] = acc;
            }
        }
        let mut r_mat = vec![vec![0.0f64; r]; r];
        for a in 0..r {
            for b in 0..r {
                let denom = (g_mat[a][a] * g_mat[b][b]).sqrt().max(1e-18);
                r_mat[a][b] = g_mat[a][b] / denom;
            }
        }
        let eigs = symmetric_eigenvalues_jacobi(r_mat);
        let l_max = eigs.iter().copied().fold(0.0f64, f64::max);
        let l_min = eigs.iter().copied().fold(f64::INFINITY, f64::min).max(1e-12);
        Some(((l_max / l_min) * 1e4).round() / 1e4)
    };

    // Determine whether zero-defining-allele column is excluded on this sample so we don't flag an excluded `B` as a near-tie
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
            let carriers = non_zero_cls.iter().filter(|&&c| class_sigs[c][j] == 1).count();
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
            for c_alt in 0..n_cls {
                if sol.support.contains(&c_alt) {
                    continue;
                }
                if class_meta[c_alt].total_defs == 0 && zero_cls_excluded {
                    continue;
                }
                let mut dist_pos = Vec::new();
                let mut eff_dp = 0.0f64;
                for j in 0..q_filt_obs.len() {
                    if class_sigs[c_sel][j] != class_sigs[c_alt][j] {
                        dist_pos.push(q_filt_obs[j].pos);
                        eff_dp += site_d_eff[j];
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
                        equivalence_class_id: class_meta[c_alt].eq_id.clone(),
                        member_lineages: class_meta[c_alt].member_lineages.clone(),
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

    let active_catalog = catalog_total.saturating_sub(dropout_unidentifiable.len());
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
/// 5' and 3' halves of the contig so true mosaic donors (e.g. `BA.1` + `BA.2`, `B.1.1.7` + `B.1.617.2`,
/// `BJ.1` + `BM.1.1.1`) are selected without admitting unrelated high-mutation lineages (`JN.1`).
fn top_two_allele_matching_lineages(matrix: &ContigBarcodeMatrix, obs: &[SiteObs]) -> Vec<usize> {
    let n_lin = matrix.lineages.len();
    if n_lin <= 1 {
        return (0..n_lin).collect();
    }
    let mid_pos = (matrix.coding_start + matrix.coding_end) / 2;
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
    let mut out = Vec::new();
    for cand in [best_5p.0, best_3p.0, full_scores[0].0, full_scores[1].0] {
        if !out.contains(&cand) && out.len() < 3 {
            out.push(cand);
        }
    }
    out
}

fn evaluate_constellation_concordance(
    expected_segments: &[String],
    per_seg: &[SegmentMixtureResult],
    constellations: &[ConstellationMapEntry],
) -> SegmentConcordance {
    let mut dom_donors = BTreeMap::new();
    let mut dom_thetas = BTreeMap::new();
    let evaluated_names: BTreeSet<&str> = per_seg.iter().map(|s| s.segment.as_str()).collect();
    let segments_missing: Vec<String> = expected_segments
        .iter()
        .filter(|s| !evaluated_names.contains(s.as_str()))
        .cloned()
        .collect();
    let mut all_single = !per_seg.is_empty() && segments_missing.is_empty();

    for seg in per_seg {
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

    // Match dominant donor per segment against compendium constellations (only when all expected segments are present!)
    // Uses `top.member_lineages` set membership so a conserved-segment equivalence class tie (e.g. `MP = EA1 | EA3`)
    // reconciles cleanly with unique donor calls on `PB2/PB1/PA/HA`!
    let seg_by_name: BTreeMap<&str, &SegmentMixtureResult> =
        per_seg.iter().map(|s| (s.segment.as_str(), s)).collect();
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
                    .map_or(false, |top| top.member_lineages.iter().any(|m| m == exp_donor))
            });
            if ok {
                matched_geno = Some(ce.genotype_label.clone());
                break;
            }
        }
    }

    // Intersect `top.member_lineages` across all evaluated segments: if non-empty, a single common donor
    // is compatible with all segments (even if a conserved segment like `MP` had a tie `EA1 | EA3`!).
    // If empty, at least two distinct donors are mathematically required across the genome!
    let mut common_donors: Option<BTreeSet<&str>> = None;
    for seg in per_seg {
        if let Some(top) = seg.abundances.first() {
            let mset: BTreeSet<&str> = top.member_lineages.iter().map(|s| s.as_str()).collect();
            common_donors = Some(match common_donors {
                None => mset,
                Some(prev) => prev.intersection(&mset).copied().collect(),
            });
        }
    }
    let has_single_common_donor = common_donors.as_ref().map_or(false, |s| !s.is_empty());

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
        segments_evaluated: per_seg.len(),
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
/// lineage co-occurs with a novel/residual haplotype (e.g. `50% XDV + 50% JN.1`), where the novel
/// haplotype is not one of the discrete columns in `cmat.lineages`.
fn count_residual_trans_pairs(
    obs: &[SiteObs],
    pair_obs: Option<&BTreeMap<(u32, u32), HashMap<(char, char), u32>>>,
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
    let mut n_trans = 0usize;
    for i in 0..poly.len() {
        for j in (i + 1)..poly.len() {
            if poly[i].pos == poly[j].pos {
                continue;
            }
            let (s1, s2) = if poly[i].pos < poly[j].pos {
                (poly[i], poly[j])
            } else {
                (poly[j], poly[i])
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
            let non_deg = (n11 + n12) > 0 && (n21 + n22) > 0 && (n11 + n21) > 0 && (n12 + n22) > 0;
            if !non_deg {
                continue;
            }
            let (pf, lor) = crate::stats::fisher_exact_2x2(n11, n12, n21, n22);
            let min_diag_ok = (n11 as f64) >= 0.02 * (tot as f64) && (n22 as f64) >= 0.02 * (tot as f64);
            let min_off_ok = (n12 as f64) >= 0.02 * (tot as f64) && (n21 as f64) >= 0.02 * (tot as f64);
            if pf < 0.01 && ((n11 >= 3 && n22 >= 3 && min_diag_ok && lor > 1.0) || (n12 >= 3 && n21 >= 3 && min_off_ok && lor < -1.0)) {
                n_trans += 1;
            }
        }
    }
    n_trans
}

/// Run deconvolution from pre-collected per-contig `SiteObs` + optional fragment co-occurrence tables.
pub fn demix_from_observations(
    run_id: &str,
    sidecar: &BarcodeSidecar,
    obs_by_contig: &BTreeMap<String, Vec<SiteObs>>,
    pair_obs_by_contig: Option<&BTreeMap<String, BTreeMap<(u32, u32), HashMap<(char, char), u32>>>>,
    rho_hat: f64,
    primer_scheme_inferred: &str,
    mask_policy: &str,
    params: &DemixParams,
) -> Result<SampleMixtureResult> {
    let rho = params.override_rho.unwrap_or_else(|| {
        if primer_scheme_inferred != "none" && !primer_scheme_inferred.is_empty() {
            // Tiled-amplicon PCR libraries exhibit inter-amplicon pool amplification dispersion
            // across polymorphic barcode loci (`IVAR_DEFECTS.md` §4.4) beyond invariant-site error.
            rho_hat.max(0.025)
        } else {
            rho_hat
        }
    });
    let prov = MixtureProvenance {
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
    };

    if !sidecar.is_segmented {
        let Some(cmat) = sidecar.contigs.first() else {
            bail!("Sidecar has zero contigs");
        };
        let empty_vec = Vec::new();
        let raw_obs = obs_by_contig.get(&cmat.contig).unwrap_or(&empty_vec);
        let out = solve_contig_with_identifiability(cmat, raw_obs, rho, params);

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
        if has_multi_or_novel {
            for l in top_two_allele_matching_lineages(cmat, &out.filt_obs) {
                if !phasing_cands.contains(&l) {
                    phasing_cands.push(l);
                }
            }
        }
        let p_obs = pair_obs_by_contig.and_then(|m| m.get(&cmat.contig));
        let mut phasing = summarize_phasing(
            cmat,
            &phasing_cands,
            has_multi_or_novel,
            p_obs,
            params.min_pair_depth,
            sidecar.forbid_intra_segment_recomb,
        );
        if out.insufficient_coverage {
            phasing.verdict = CisTransVerdict::Indeterminate;
            phasing.breakpoint_ci = None;
        }
        // Check direct trans segregation across polymorphic sites when known + novel haplotypes co-occur
        if !out.insufficient_coverage
            && out.residual_mass >= 0.15
            && !out.rep_support.is_empty()
            && phasing.verdict != CisTransVerdict::SampleMixture
        {
            let extra_trans = count_residual_trans_pairs(&out.filt_obs, p_obs, params.min_pair_depth);
            if extra_trans > 0 {
                phasing.n_trans_mixture_pairs += extra_trans;
                phasing.n_informative_pairs += extra_trans;
                phasing.verdict = CisTransVerdict::SampleMixture;
                phasing.breakpoint_ci = None;
            }
        }
        // Explicit consensus mixture-gate enforcement (`DESIGN.md:102`):
        if params.consensus_mixture_gate_blocked && phasing.verdict == CisTransVerdict::IsolateMosaic {
            phasing.verdict = CisTransVerdict::SampleMixture;
            phasing.breakpoint_ci = None;
        }

        Ok(SampleMixtureResult {
            schema_version: "bircon-sample-mixture/1".to_string(),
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
            breakpoint_ci: phasing.breakpoint_ci.clone(),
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
            let Some(raw_obs) = obs_by_contig.get(&cmat.contig) else {
                continue;
            };
            let any_cov = raw_obs.iter().any(|s| s.depth >= params.min_site_depth);
            if !any_cov {
                continue;
            }
            n_eval_segs += 1;

            let out = solve_contig_with_identifiability(cmat, raw_obs, rho, params);
            tot_bits += out.total_bits;
            res_sum += out.residual_mass;
            res_sites_sum += out.n_residual_sites;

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
            if has_multi_or_novel {
                for l in top_two_allele_matching_lineages(cmat, &out.filt_obs) {
                    if !phasing_cands.contains(&l) {
                        phasing_cands.push(l);
                    }
                }
            }
            let p_obs = pair_obs_by_contig.and_then(|m| m.get(&cmat.contig));
            let mut phasing = summarize_phasing(
                cmat,
                &phasing_cands,
                has_multi_or_novel,
                p_obs,
                params.min_pair_depth,
                sidecar.forbid_intra_segment_recomb,
            );
            if out.insufficient_coverage {
                phasing.verdict = CisTransVerdict::Indeterminate;
                phasing.breakpoint_ci = None;
            }
            total_inf_pairs += phasing.n_informative_pairs;
            if phasing.verdict == CisTransVerdict::SampleMixture || out.rep_support.len() >= 2 {
                any_mixture = true;
            } else if phasing.verdict == CisTransVerdict::Indeterminate {
                any_indet = true;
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
                breakpoint_ci: phasing.breakpoint_ci,
                identifiability: out.identifiability,
            });
        }

        let expected_segs: Vec<String> = sidecar.contigs.iter().map(|c| c.contig.clone()).collect();
        let concordance = evaluate_constellation_concordance(&expected_segs, &seg_results, &sidecar.constellations);
        let mean_res = if n_eval_segs > 0 {
            ((res_sum / (n_eval_segs as f64)) * 1e4).round() / 1e4
        } else {
            0.0
        };

        let sum_usable_defs: usize = seg_results
            .iter()
            .filter_map(|sr| sr.abundances.first().map(|a| a.usable_defining_sites))
            .sum();
        let sum_total_defs: usize = seg_results
            .iter()
            .filter_map(|sr| sr.abundances.first().map(|a| a.total_defining_sites))
            .sum();

        // Top-level summary abundances for segmented flu: if matched a compendium constellation, report it;
        // otherwise report segment-averaged donor weights.
        let mut agg_abundances = Vec::new();
        if !any_mixture && concordance.matched_compendium_genotype.is_some() {
            let g = concordance.matched_compendium_genotype.clone().unwrap();
            let mean_theta = (1.0 - mean_res).clamp(0.0, 1.0);
            let members = vec![g.clone()];
            agg_abundances.push(AbundanceEstimate {
                lineage: g.clone(),
                equivalence_class_id: equivalence_class_id_for_members(&members),
                member_lineages: members,
                is_degenerate_class: false,
                eggman_crosswalk: Some(g),
                theta: (mean_theta * 1e4).round() / 1e4,
                ci: [(mean_theta - 0.02).max(0.0), (mean_theta + 0.02).min(1.0)],
                usable_defining_sites: sum_usable_defs,
                total_defining_sites: sum_total_defs,
                collapsed_because: Vec::new(),
                near_tie_competitors: Vec::new(),
            });
        } else {
            let mut donor_sum: BTreeMap<String, (f64, Vec<String>, usize, usize)> = BTreeMap::new();
            for sr in &seg_results {
                for ab in &sr.abundances {
                    let entry = donor_sum
                        .entry(ab.lineage.clone())
                        .or_insert_with(|| (0.0, ab.member_lineages.clone(), 0, 0));
                    entry.0 += ab.theta;
                    entry.2 += ab.usable_defining_sites;
                    entry.3 += ab.total_defining_sites;
                }
            }
            for (lin, (s_w, members, u_def, t_def)) in donor_sum {
                let w = ((s_w / (n_eval_segs.max(1) as f64)) * 1e4).round() / 1e4;
                if w >= params.min_abundance {
                    agg_abundances.push(AbundanceEstimate {
                        lineage: lin,
                        equivalence_class_id: equivalence_class_id_for_members(&members),
                        is_degenerate_class: members.len() > 1,
                        member_lineages: members,
                        eggman_crosswalk: None,
                        theta: w,
                        ci: [(w - 0.05).max(0.0), (w + 0.05).min(1.0)],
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
            // Missing segments cannot certify whole-genome clonality or reassortment (`AXOMEME` Defect #9)
            CisTransVerdict::Indeterminate
        } else if concordance.is_unlisted_reassortant {
            // Inter-segment reassortment across segments!
            CisTransVerdict::IsolateMosaic
        } else if any_indet {
            CisTransVerdict::Indeterminate
        } else {
            CisTransVerdict::Clonal
        };

        // Genome-wide rollup of per-segment identifiability
        let total_expected_sites: usize = sidecar.contigs.iter().map(|c| c.sites.len()).sum();
        let cov_sites_sum: usize = seg_results.iter().map(|s| s.identifiability.covered_barcode_sites).sum();
        let masked_sites_sum: usize = seg_results.iter().map(|s| s.identifiability.primer_masked_barcode_sites).sum();
        let dropout_sites_sum = total_expected_sites.saturating_sub(cov_sites_sum + masked_sites_sum);
        let max_cat = sidecar.contigs.iter().map(|c| c.lineages.len()).max().unwrap_or(0);
        let min_distinct = seg_results
            .iter()
            .map(|s| s.identifiability.distinct_covered_classes)
            .min()
            .unwrap_or(0);
        let mut drop_lins: Vec<String> = seg_results
            .iter()
            .flat_map(|s| s.identifiability.dropout_unidentifiable_lineages.clone())
            .collect();
        drop_lins.sort();
        drop_lins.dedup();
        let max_cond = seg_results
            .iter()
            .filter_map(|s| s.identifiability.support_gram_condition_number)
            .fold(None, |acc: Option<f64>, x| Some(acc.map_or(x, |a| a.max(x))));
        let max_kkt = seg_results
            .iter()
            .map(|s| s.identifiability.solver_kkt_gap)
            .fold(0.0f64, f64::max);
        let all_conv = !seg_results.is_empty()
            && concordance.segments_missing.is_empty()
            && seg_results.iter().all(|s| s.identifiability.solver_converged);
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
            schema_version: "bircon-sample-mixture/1".to_string(),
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
            breakpoint_ci: None,
            identifiability: ContigIdentifiability {
                status: rollup_status.to_string(),
                covered_barcode_sites: cov_sites_sum,
                total_barcode_sites: total_expected_sites,
                primer_masked_barcode_sites: masked_sites_sum,
                dropout_barcode_sites: dropout_sites_sum,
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

/// Full BAM-mode `demix` pipeline: soft-masks primers, collects paired-molecule base counts at all
/// coding sites (barcode + non-barcode OOD SNVs + invariant sites for `rho_hat`), and collects
/// fragment-level `2x2` co-occurrence counts across all barcode diagnostic pairs!
#[cfg(not(target_arch = "wasm32"))]
pub fn demix_from_bam(
    run_id: &str,
    bam_path: &std::path::Path,
    pack: &crate::pack::LoadedPack,
    sidecar: &BarcodeSidecar,
    primer_report: Option<&crate::primers::PrimerReport>,
    params: &DemixParams,
) -> Result<SampleMixtureResult> {
    use crate::bam::{ stream_bam_primary_reads, BamRead };
    use crate::call::{ merge_read_pair_observations, MergedFragment };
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
    let mut raw_dp_u: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();

    // Index diagnostic positions per contig for single-pass fragment pair co-occurrence accumulation
    let mut diag_pos_mask: Vec<Vec<bool>> = contig_names
        .iter()
        .map(|k| vec![false; pack.ref_seqs[k].len() + 1])
        .collect();
    for cmat in &sidecar.contigs {
        if let Some(&cidx) = name_to_cidx.get(cmat.contig.as_str()) {
            for s in &cmat.sites {
                if (s.pos as usize) < diag_pos_mask[cidx].len() {
                    diag_pos_mask[cidx][s.pos as usize] = true;
                }
            }
        }
    }

    let mut pair_obs_vec: Vec<BTreeMap<(u32, u32), HashMap<(char, char), u32>>> =
        vec![BTreeMap::new(); n_c];
    let mut mate_cache: HashMap<(usize, String), BamRead> = HashMap::new();

    let mut process_frag = |frag: MergedFragment| {
        let cidx = frag.contig_idx;
        for b in &frag.raw_q_bases {
            raw_dp_u[cidx][(b.r_pos - 1) as usize] += 1;
        }
        let mut diag_hits: Vec<(u32, char)> = Vec::new();
        for b in &frag.unmasked_q_bases {
            counts_u[cidx][(b.r_pos - 1) as usize][b.base as usize] += 1;
            if diag_pos_mask[cidx][b.r_pos as usize] {
                diag_hits.push((b.r_pos, b"ACGT"[b.base as usize] as char));
            }
        }
        if diag_hits.len() >= 2 {
            for i in 0..diag_hits.len() {
                for j in (i + 1)..diag_hits.len() {
                    let (p1, c1) = diag_hits[i];
                    let (p2, c2) = diag_hits[j];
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
        bail!(
            "Zero primary mapped reads in BAM {}; refusing to exit 0 on empty input",
            bam_path.display()
        );
    }

    // Build `SiteObs` (barcode sites + any non-barcode coding SNVs with AF >= 0.08 and DP >= 20!)
    // AND collect invariant coding site `(non_ref, depth)` counts for Beta-Binomial `rho_hat`!
    let mut obs_by_contig: BTreeMap<String, Vec<SiteObs>> = BTreeMap::new();
    let mut pair_obs_by_contig: BTreeMap<String, BTreeMap<(u32, u32), HashMap<(char, char), u32>>> =
        BTreeMap::new();
    let mut invariant_counts: Vec<(u32, u32)> = Vec::new();

    for cmat in &sidecar.contigs {
        let Some(&cidx) = name_to_cidx.get(cmat.contig.as_str()) else {
            continue;
        };
        let rseq = &pack.ref_seqs[&cmat.contig];
        let mut site_vec = Vec::new();
        let mut covered_alleles: BTreeSet<(u32, char)> = BTreeSet::new();
        let mut barcode_positions: BTreeSet<u32> = BTreeSet::new();

        for s in &cmat.sites {
            barcode_positions.insert(s.pos);
            covered_alleles.insert((s.pos, s.alt_base));
            let c = counts_u[cidx][(s.pos - 1) as usize];
            let dp: u32 = c.iter().sum();
            let raw_dp = raw_dp_u[cidx][(s.pos - 1) as usize].max(dp);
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

        // Scan coding region for invariant positions -> Beta-Binomial overdispersion `rho_hat`.
        // Note: Known-vs-residual MDL lineage deconvolution operates strictly over the barcode matrix
        // (`cmat.sites`, Design B), so neutral private tip SNPs on descendant clinical isolates never
        // penalize their true parental lineage!
        let c_start = cmat.coding_start.max(1);
        let c_end = cmat.coding_end.min(rseq.len() as u32);
        for pos in c_start..=c_end {
            if barcode_positions.contains(&pos) {
                continue;
            }
            let c = counts_u[cidx][(pos - 1) as usize];
            let dp: u32 = c.iter().sum();
            if dp < 20 {
                continue;
            }
            let rb = rseq[(pos - 1) as usize];
            let ref_idx = match rb {
                b'A' => 0usize,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => continue,
            };
            let non_ref = dp.saturating_sub(c[ref_idx]);
            if (non_ref as f64) / (dp as f64) < 0.05 {
                invariant_counts.push((non_ref, dp));
            }
        }
        let _ = covered_alleles;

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
    let m_pol = primer_report
        .map(|r| r.mask_policy.as_str())
        .unwrap_or("none");

    demix_from_observations(
        run_id,
        sidecar,
        &obs_by_contig,
        Some(&pair_obs_by_contig),
        rho_hat,
        p_scheme,
        m_pol,
        &eff_params,
    )
}

/// Parse a `bircon call` JSON (`CallReport`) or TSV variant table into `obs_by_contig` + `(rho, scheme, mask_policy)`.
pub fn observations_from_variant_table_str(
    content: &str,
    sidecar: &BarcodeSidecar,
    fallback_depth: u32,
) -> Result<(BTreeMap<String, Vec<SiteObs>>, f64, String, String)> {
    let trimmed = content.trim();
    // Map `(contig, pos, alt_char) -> (alt_count, depth, ref_char)` + per-contig depth samples
    let mut called_map: HashMap<(String, u32, char), (u32, u32, char)> = HashMap::new();
    let mut pos_depths: HashMap<(String, u32), u32> = HashMap::new();
    let mut contig_depths: HashMap<String, Vec<u32>> = HashMap::new();
    let mut rho_est = 0.005f64;
    let mut scheme = "table_input".to_string();
    let mut m_pol = "table_input".to_string();

    if trimmed.starts_with('{') {
        #[derive(Deserialize)]
        struct LiteVar {
            contig: String,
            pos: u32,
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
            mask_policy: Option<String>,
            #[serde(default)]
            invariant_rho_estimate: Option<f64>,
            #[serde(default)]
            contig_median_depths: BTreeMap<String, u32>,
            variants: Vec<LiteVar>,
        }
        let rep: LiteCallReport = serde_json::from_str(trimmed)?;
        if let Some(r) = rep.invariant_rho_estimate {
            rho_est = r;
        }
        if let Some(s) = rep.primer_scheme_inferred {
            scheme = s;
        }
        if let Some(m) = rep.mask_policy {
            m_pol = m;
        }
        for (k, d) in rep.contig_median_depths {
            contig_depths.entry(k).or_default().push(d);
        }
        for v in rep.variants {
            if v.variant_type == "SNV" || v.variant_type == "MNM" {
                let r_bytes = v.ref_allele.as_bytes();
                let a_bytes = v.alt_allele.as_bytes();
                if r_bytes.len() == a_bytes.len() {
                    for off in 0..r_bytes.len() {
                        let p = v.pos + (off as u32);
                        let rc = (r_bytes[off] as char).to_ascii_uppercase();
                        let ac = (a_bytes[off] as char).to_ascii_uppercase();
                        if rc != ac && matches!(ac, 'A' | 'C' | 'G' | 'T') {
                            called_map.insert((v.contig.clone(), p, ac), (v.alt_depth, v.depth, rc));
                            pos_depths.insert((v.contig.clone(), p), v.depth);
                            contig_depths.entry(v.contig.clone()).or_default().push(v.depth);
                        }
                    }
                }
            }
        }
    } else {
        // Parse `bircon call` TSV or generic `REGION\tPOS\tREF\tALT\t...` TSV
        let mut lines = trimmed.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
        let Some(hdr_line) = lines.next() else {
            bail!("Empty variant TSV");
        };
        let hdr: Vec<String> = hdr_line
            .split('\t')
            .map(|s| s.trim().to_ascii_uppercase())
            .collect();
        let idx_reg = hdr.iter().position(|h| h == "REGION" || h == "CONTIG" || h == "CHROM").unwrap_or(0);
        let idx_pos = hdr.iter().position(|h| h == "POS" || h == "POSITION").unwrap_or(1);
        let idx_ref = hdr.iter().position(|h| h == "REF").unwrap_or(2);
        let idx_alt = hdr.iter().position(|h| h == "ALT").unwrap_or(3);
        let idx_ad = hdr.iter().position(|h| h == "ALT_DP" || h == "ALT_COUNT");
        let idx_dp = hdr.iter().position(|h| h == "DP" || h == "TOTAL_DP" || h == "DEPTH");
        let idx_af = hdr.iter().position(|h| h == "ALT_FREQ" || h == "AF");

        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() <= idx_alt.max(idx_pos) {
                continue;
            }
            let contig = cols[idx_reg].trim().to_string();
            let Ok(pos) = cols[idx_pos].trim().parse::<u32>() else { continue };
            let r_str = cols[idx_ref].trim();
            let a_str = cols[idx_alt].trim();
            if a_str.contains('+') || a_str.contains('-') || r_str.len() != a_str.len() {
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
                ((af * (dp as f64)).round() as u32).min(dp)
            } else {
                0
            };
            let rb = r_str.as_bytes();
            let ab = a_str.as_bytes();
            for off in 0..rb.len() {
                let p = pos + (off as u32);
                let rc = (rb[off] as char).to_ascii_uppercase();
                let ac = (ab[off] as char).to_ascii_uppercase();
                if rc != ac && matches!(ac, 'A' | 'C' | 'G' | 'T') {
                    called_map.insert((contig.clone(), p, ac), (ad, dp, rc));
                    pos_depths.insert((contig.clone(), p), dp);
                    contig_depths.entry(contig.clone()).or_default().push(dp);
                }
            }
        }
    }

    let mut obs_by_contig: BTreeMap<String, Vec<SiteObs>> = BTreeMap::new();
    for cmat in &sidecar.contigs {
        let mut med_dp = fallback_depth;
        if let Some(v) = contig_depths.get_mut(&cmat.contig) {
            if !v.is_empty() {
                v.sort_unstable();
                med_dp = v[v.len() / 2];
            }
        }
        let mut site_vec = Vec::new();
        let mut covered: BTreeSet<(u32, char)> = BTreeSet::new();
        for s in &cmat.sites {
            covered.insert((s.pos, s.alt_base));
            if let Some(&(ad, dp, _)) = called_map.get(&(cmat.contig.clone(), s.pos, s.alt_base)) {
                site_vec.push(SiteObs {
                    pos: s.pos,
                    ref_base: s.ref_base,
                    alt_base: s.alt_base,
                    alt_count: ad,
                    depth: dp,
                    raw_depth: dp,
                    lineage_indices: s.lineage_indices.clone(),
                });
            } else {
                let dp = pos_depths
                    .get(&(cmat.contig.clone(), s.pos))
                    .copied()
                    .unwrap_or(med_dp);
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
        let _ = covered;
        site_vec.sort_by(|a, b| a.pos.cmp(&b.pos).then_with(|| a.alt_base.cmp(&b.alt_base)));
        obs_by_contig.insert(cmat.contig.clone(), site_vec);
    }

    Ok((obs_by_contig, rho_est, scheme, m_pol))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{ DiagnosticAlleleRow, LineageEntry };

    #[test]
    fn test_mdl_stops_before_cap_and_monotone_continuous_residual() {
        // 1. Verify residual code length is strictly monotone increasing across ALL |U| = 0..=212!
        let mut prev = monotone_residual_code_bits(29409, 212, 0, 0.0, 5.0);
        for nu in 1..=212 {
            let cur = monotone_residual_code_bits(29409, 212, nu, (nu as f64) * 3.0, 5.0);
            assert!(cur > prev, "Residual code bits not strictly monotone at |U|={}: {} <= {}", nu, cur, prev);
            prev = cur;
        }

        // 2. Verify forward stepwise MDL stops at |S| = 2 (`<< max_support = 8`) on a 2-lineage truth!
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
                // True 75% L0 + 25% L1 + 0.1% background error on L2..L5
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
        assert_eq!(sol.support.len(), 2, "MDL should stop at 2 lineages, got {:?}", sol.support);
        assert_eq!(sol.residual_mass, 0.0);
    }

    #[test]
    fn test_covered_site_equivalence_classes_and_segmented_tie_reconciliation() {
        use crate::pack::SidecarProvenance;

        // 1. Pre-solve covered-site equivalence collapse + Phase 1 reason tagging + near-tie margin
        //    + dropout-erased lineage exclusion (`L3 + L4`)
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
                member_profiles: vec!["DroppedClade".to_string()],
                n_defining_alleles: 2,
            },
        ];
        let mut sites = Vec::new();
        let mut raw_obs = Vec::new();
        // 6 shared Delta sites covered at 400x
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
        // 16466 distinguishes AY.4/AY.4.2 from B.1.617.2 -> lost to Phase 1 primer soft-masking (raw=48, unmasked=3 < 10)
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
        // 22227 distinguishes AY.4/AY.4.2 from B.1.617.2 -> lost to amplicon dropout (raw=0, unmasked=0)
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
        // 22299 distinguishes AY.4.2 -> covered at low depth (depth = 12, alt = 0 => d_H = 1 near-tie!)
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
        // 25000 & 25050 define DroppedClade -> both dropped out (depth = 0)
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
        let out = solve_contig_with_identifiability(&mat, &raw_obs, 0.005, &params);
        assert_eq!(out.identifiability.status, "DEGENERATE_EQUIVALENCE_CLASSES");
        assert_eq!(out.identifiability.covered_barcode_sites, 7);
        assert_eq!(out.identifiability.primer_masked_barcode_sites, 1);
        assert_eq!(out.identifiability.dropout_barcode_sites, 3);
        assert_eq!(out.identifiability.dropout_unidentifiable_lineages, vec!["DroppedClade".to_string()]);
        assert_eq!(out.abundances.len(), 1);
        let top = &out.abundances[0];
        assert!(top.is_degenerate_class);
        assert_eq!(top.member_lineages, vec!["AY.4".to_string(), "B.1.617.2".to_string()]);
        assert_eq!(top.collapsed_because.len(), 2);
        assert_eq!(top.collapsed_because[0].pos, 16466);
        assert_eq!(top.collapsed_because[0].reason, "primer_footprint_masked");
        assert_eq!(top.collapsed_because[1].pos, 22227);
        assert_eq!(top.collapsed_because[1].reason, "amplicon_dropout");
        assert!(!top.near_tie_competitors.is_empty());
        assert_eq!(top.near_tie_competitors[0].member_lineages, vec!["AY.4.2".to_string()]);
        assert_eq!(top.near_tie_competitors[0].covered_hamming_distance, 1);
        assert_eq!(top.near_tie_competitors[0].distinguishing_positions, vec![22299]);

        // 2. Segmented flu conserved-segment tie reconciliation:
        //    HA uniquely calls EA3, while MP has a coverage tie `EA1 | EA3` -> reconciles as CLONAL `B3.13`!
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
                // Distinguishing MP site at 450 dropped out in sample!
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
        let flu_res = demix_from_observations("flu_tie", &sidecar, &obs_map, None, 0.005, "none", "none", &params).unwrap();
        assert_eq!(flu_res.verdict, CisTransVerdict::Clonal);
        let sc = flu_res.segment_concordance.unwrap();
        assert_eq!(sc.matched_compendium_genotype.as_deref(), Some("B3.13"));
        assert!(!sc.is_unlisted_reassortant);
        let mp_seg = &flu_res.per_segment.unwrap()[1];
        assert_eq!(mp_seg.identifiability.status, "DEGENERATE_EQUIVALENCE_CLASSES");
        assert_eq!(mp_seg.abundances[0].member_lineages, vec!["EA1".to_string(), "EA3".to_string()]);
    }
}
