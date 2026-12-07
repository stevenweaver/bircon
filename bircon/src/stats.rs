//! Exact statistical primitives: Lanczos log-gamma, digamma, combinadic log2(C(n,k)),
//! two-sided Fisher's exact test on 2x2 tables, and Beta-Binomial likelihood + overdispersion.

use std::f64::consts::{ LN_2, PI };

const LANCZOS_COEFFS: [f64; 9] = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7,
];

/// Natural log-gamma ln(Gamma(z)) for z > 0 (Lanczos g=7, ~15 digits accuracy).
pub fn ln_gamma(z: f64) -> f64 {
    if z < 0.5 {
        return PI.ln() - (PI * z).sin().ln() - ln_gamma(1.0 - z);
    }
    let zm = z - 1.0;
    let mut x = LANCZOS_COEFFS[0];
    for (i, &c) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        x += c / (zm + i as f64);
    }
    let t = zm + 7.5;
    0.5 * (2.0 * PI).ln() + (zm + 0.5) * t.ln() - t + x.ln()
}

/// Digamma psi(x) = d/dx ln(Gamma(x)) for x > 0.
pub fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 6.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result += x.ln() - 0.5 * inv
        - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0)));
    result
}

pub fn ln_binom(n: usize, k: usize) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if k == 0 || k == n {
        return 0.0;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

/// Exact base-2 logarithm of binomial coefficient C(n, k) for MDL combinadic code length.
pub fn log2_binom(n: usize, k: usize) -> f64 {
    ln_binom(n, k) / LN_2
}

/// Two-sided Fisher's exact test on a 2x2 table `[[n11, n12], [n21, n22]]`.
/// Returns `(p_value, haldane_log2_odds_ratio)`.
/// Positive log2_odds_ratio => diagonal (n11, n22) trans/mixture enrichment;
/// Negative log2_odds_ratio => off-diagonal (n12, n21) cis/recombinant enrichment.
pub fn fisher_exact_2x2(n11: u32, n12: u32, n21: u32, n22: u32) -> (f64, f64) {
    let r1 = (n11 + n12) as usize;
    let r2 = (n21 + n22) as usize;
    let c1 = (n11 + n21) as usize;
    let c2 = (n12 + n22) as usize;
    let tot = r1 + r2;

    let log2_or = (((n11 as f64 + 0.5) * (n22 as f64 + 0.5))
        / ((n12 as f64 + 0.5) * (n21 as f64 + 0.5)))
        .log2();

    if tot == 0 {
        return (1.0, 0.0);
    }

    let x_min = r1.saturating_sub(c2);
    let x_max = r1.min(c1);
    let denom = ln_binom(tot, r1);

    let ln_p = |x: usize| -> f64 { ln_binom(c1, x) + ln_binom(c2, r1 - x) - denom };

    let obs_ln_p = ln_p(n11 as usize);
    let cutoff = obs_ln_p + 1e-11;

    let mut p_sum = 0.0;
    for x in x_min..=x_max {
        let lp = ln_p(x);
        if lp <= cutoff {
            p_sum += lp.exp();
        }
    }
    (p_sum.clamp(0.0, 1.0), log2_or)
}

/// Exact one-sided Binomial tail p-value Pr(X >= k | n, p0) computed in log-space.
pub fn binomial_tail_pvalue(k: u32, n: u32, p0: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > n || p0 <= 0.0 {
        return 0.0;
    }
    if p0 >= 1.0 {
        return 1.0;
    }
    let ln_p = p0.ln();
    let ln_q = (1.0 - p0).ln();
    let mut terms = Vec::with_capacity((n - k + 1) as usize);
    let mut max_lp = f64::NEG_INFINITY;
    for j in k..=n {
        let lp = ln_binom(n as usize, j as usize)
            + (j as f64) * ln_p
            + ((n - j) as f64) * ln_q;
        if lp > max_lp {
            max_lp = lp;
        }
        terms.push(lp);
    }
    if !max_lp.is_finite() {
        return 0.0;
    }
    let sum_scaled: f64 = terms.into_iter().map(|lp| (lp - max_lp).exp()).sum();
    (max_lp + sum_scaled.ln()).exp().clamp(0.0, 1.0)
}

/// Base-2 log-likelihood log2 Pr_BetaBin(k | d, p, rho) and its derivative d/dp (in bits).
/// `rho` in `[0, 1)` is intra-class correlation / overdispersion (`M = (1 - rho) / rho`).
pub fn beta_binomial_log2_and_grad(k: u32, d: u32, p_raw: f64, rho: f64) -> (f64, f64) {
    if d == 0 {
        return (0.0, 0.0);
    }
    let p = p_raw.clamp(5e-4, 1.0 - 5e-4);
    let kf = k as f64;
    let df = d as f64;
    let comb_bits = ln_binom(d as usize, k as usize) / LN_2;

    if rho <= 1e-7 {
        let ll = comb_bits + (kf * p.ln() + (df - kf) * (1.0 - p).ln()) / LN_2;
        let grad = (kf / p - (df - kf) / (1.0 - p)) / LN_2;
        return (ll, grad);
    }

    let rho_c = rho.min(0.99);
    let m = (1.0 - rho_c) / rho_c;
    let alpha = p * m;
    let beta = (1.0 - p) * m;

    let ln_part = ln_gamma(kf + alpha) + ln_gamma(df - kf + beta) - ln_gamma(df + m)
        - ln_gamma(alpha)
        - ln_gamma(beta)
        + ln_gamma(m);
    let ll = comb_bits + ln_part / LN_2;

    // d/dp [ln_part] = M * [psi(k + alpha) - psi(alpha) - psi(d - k + beta) + psi(beta)]
    let d_ln = m * (digamma(kf + alpha) - digamma(alpha) - digamma(df - kf + beta) + digamma(beta));
    (ll, d_ln / LN_2)
}

pub fn beta_binomial_log2_pmf(k: u32, d: u32, p: f64, rho: f64) -> f64 {
    beta_binomial_log2_and_grad(k, d, p, rho).0
}

/// Estimate per-run background non-reference error rate `p_bg` AND Beta-Binomial overdispersion `rho`
/// from positions that are invariant across all candidate barcodes `(alt_count, depth)`.
pub fn estimate_error_and_overdispersion_from_invariant(counts: &[(u32, u32)]) -> (f64, f64) {
    let valid: Vec<(u32, u32)> = counts.iter().copied().filter(|&(_, d)| d >= 20).collect();
    if valid.len() < 10 {
        return (0.0015, 0.005); // Conservative viral amplicon default when invariant depth data absent
    }
    let tot_k: u64 = valid.iter().map(|&(k, _)| k as u64).sum();
    let tot_d: u64 = valid.iter().map(|&(_, d)| d as u64).sum();
    let p_bar = ((tot_k as f64) / (tot_d.max(1) as f64)).clamp(5e-4, 0.015);

    let grid = [
        1e-5, 1e-4, 5e-4, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.08, 0.12, 0.18, 0.25,
    ];
    let mut best_rho = 0.005;
    let mut best_ll = f64::NEG_INFINITY;
    for &rho in &grid {
        let ll: f64 = valid
            .iter()
            .map(|&(k, d)| beta_binomial_log2_pmf(k, d, p_bar, rho))
            .sum();
        if ll > best_ll {
            best_ll = ll;
            best_rho = rho;
        }
    }
    (p_bar, best_rho)
}

pub fn estimate_overdispersion_from_invariant(counts: &[(u32, u32)]) -> f64 {
    estimate_error_and_overdispersion_from_invariant(counts).1
}

/// Project a vector onto the probability simplex `{x >= 0, sum(x) == 1}` (Duchi et al. 2008 O(K log K)).
pub fn project_onto_simplex(v: &mut [f64]) {
    let n = v.len();
    if n == 0 {
        return;
    }
    let mut u = v.to_vec();
    u.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
    let mut cssv = 0.0;
    let mut rho_idx = 0usize;
    for (i, &val) in u.iter().enumerate() {
        cssv += val;
        let cond = val + (1.0 - cssv) / ((i + 1) as f64);
        if cond > 0.0 {
            rho_idx = i;
        }
    }
    let sum_top: f64 = u[..=rho_idx].iter().sum();
    let theta = (1.0 - sum_top) / ((rho_idx + 1) as f64);
    for x in v.iter_mut() {
        *x = (*x + theta).max(0.0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fisher_and_simplex() {
        // Strong trans diagonal: [[40, 0], [0, 40]]
        let (p_trans, lor_trans) = fisher_exact_2x2(40, 0, 0, 40);
        assert!(p_trans < 1e-18);
        assert!(lor_trans > 10.0);

        // Strong cis off-diagonal: [[0, 35], [35, 0]]
        let (p_cis, lor_cis) = fisher_exact_2x2(0, 35, 35, 0);
        assert!(p_cis < 1e-15);
        assert!(lor_cis < -10.0);

        // Null balanced: [[10, 10], [10, 10]]
        let (p_null, _) = fisher_exact_2x2(10, 10, 10, 10);
        assert!((p_null - 1.0).abs() < 1e-9);

        let mut vec = vec![0.6, -0.2, 0.8];
        project_onto_simplex(&mut vec);
        let s: f64 = vec.iter().sum();
        assert!((s - 1.0).abs() < 1e-12);
        assert!(vec.iter().all(|&x| x >= 0.0));
    }
}
