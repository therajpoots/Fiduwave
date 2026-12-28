//! Multivariate statistics that complete the MATLAB Statistics set: maximum-likelihood factor
//! analysis with varimax rotation (`factoran`) and N-way analysis of variance (`anovan`).

use crate::ByValue;
use crate::linalg::{Mat, inverse, symmetric_eigen};
use crate::stats;
use crate::{DspError, DspResult};

/// Result of a factor analysis.
#[derive(Debug, Clone)]
pub struct FactorAnalysis {
    /// Loadings (variables × factors) after varimax rotation.
    pub loadings: Mat,
    /// Specific (unique) variance of every variable.
    pub specific_variances: Vec<f64>,
    /// Communality of every variable (1 - specific variance on the correlation scale).
    pub communalities: Vec<f64>,
    /// Log-likelihood of the fitted model.
    pub log_likelihood: f64,
    pub iterations: usize,
    /// Factor scores (observations × factors) by the regression method.
    pub scores: Mat,
}

fn correlation_matrix(columns: &[Vec<f64>]) -> (Mat, Vec<f64>, Vec<f64>) {
    let p = columns.len();
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(0);
    let means: Vec<f64> = columns.iter().map(|c| stats::mean(&c[..n])).collect();
    let sds: Vec<f64> = columns.iter().map(|c| stats::std(&c[..n], 1).max(1e-300)).collect();
    let mut r = Mat::identity(p);
    for i in 0..p {
        for j in i + 1..p {
            let mut s = 0.0;
            for k in 0..n {
                s += (columns[i][k] - means[i]) * (columns[j][k] - means[j]);
            }
            let v = s / ((n as f64 - 1.0) * sds[i] * sds[j]);
            r.set(i, j, v);
            r.set(j, i, v);
        }
    }
    (r, means, sds)
}

/// Varimax rotation of a loadings matrix (Kaiser normalisation on, as MATLAB's default).
pub fn varimax(loadings: &Mat, max_iter: usize) -> Mat {
    let (p, k) = (loadings.rows, loadings.cols);
    if k < 2 {
        return loadings.clone();
    }
    // Kaiser normalisation: rows scaled to unit length
    let norms: Vec<f64> = (0..p).map(|i| (0..k).map(|j| loadings.get(i, j).powi(2)).sum::<f64>().sqrt().max(1e-300)).collect();
    let mut l = loadings.clone();
    for i in 0..p {
        for j in 0..k {
            l.set(i, j, l.get(i, j) / norms[i]);
        }
    }
    for _ in 0..max_iter {
        let mut total_change = 0.0;
        for a in 0..k {
            for b in a + 1..k {
                // optimal angle for the pair of factors (a, b)
                let (mut num, mut den) = (0.0, 0.0);
                let (mut sum_u, mut sum_v, mut sum_u2v2, mut sum_uv) = (0.0, 0.0, 0.0, 0.0);
                for i in 0..p {
                    let (x, y) = (l.get(i, a), l.get(i, b));
                    let u = x * x - y * y;
                    let v = 2.0 * x * y;
                    sum_u += u;
                    sum_v += v;
                    sum_u2v2 += u * u - v * v;
                    sum_uv += u * v;
                }
                num += 2.0 * sum_uv - 2.0 * sum_u * sum_v / p as f64;
                den += sum_u2v2 - (sum_u * sum_u - sum_v * sum_v) / p as f64;
                let phi = 0.25 * num.atan2(den);
                if phi.abs() < 1e-10 {
                    continue;
                }
                total_change += phi.abs();
                let (c, s) = (phi.cos(), phi.sin());
                for i in 0..p {
                    let (x, y) = (l.get(i, a), l.get(i, b));
                    l.set(i, a, c * x + s * y);
                    l.set(i, b, -s * x + c * y);
                }
            }
        }
        if total_change < 1e-8 {
            break;
        }
    }
    for i in 0..p {
        for j in 0..k {
            l.set(i, j, l.get(i, j) * norms[i]);
        }
    }
    // sign convention: the largest-magnitude loading of each factor is positive
    for j in 0..k {
        let (mut best, mut best_abs) = (0.0, 0.0);
        for i in 0..p {
            if l.get(i, j).abs() > best_abs {
                best_abs = l.get(i, j).abs();
                best = l.get(i, j);
            }
        }
        if best < 0.0 {
            for i in 0..p {
                l.set(i, j, -l.get(i, j));
            }
        }
    }
    l
}

/// Maximum-likelihood factor analysis (MATLAB `factoran`) of `columns` (variables, equal length)
/// with `n_factors` common factors, fitted on the correlation matrix by the EM algorithm of Rubin
/// and Thayer, then varimax-rotated. Scores are regression estimates on standardised data.
pub fn factoran(columns: &[Vec<f64>], n_factors: usize) -> DspResult<FactorAnalysis> {
    let p = columns.len();
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(0);
    if p < 2 || n_factors == 0 {
        return Err(DspError::InvalidArgument("factor analysis needs at least two variables and one factor".into()));
    }
    // Lederman bound: (p - k)² ≥ p + k
    if ((p as f64 - n_factors as f64).powi(2)) < (p + n_factors) as f64 {
        return Err(DspError::InvalidArgument(format!(
            "{n_factors} factors are too many for {p} variables (the model would have more parameters than correlations)"
        )));
    }
    if n < p + 2 {
        return Err(DspError::TooShort { needed: p + 2, got: n });
    }
    let (r, means, sds) = correlation_matrix(columns);
    let k = n_factors;
    // start: principal components of R scaled by their roots
    let (evals, evecs) = symmetric_eigen(&r)?;
    let mut order: Vec<usize> = (0..p).collect();
    order.sort_by(|a, b| evals[*b].by_value(&evals[*a]));
    let mut lambda = Mat::zeros(p, k);
    for (j, &idx) in order.iter().take(k).enumerate() {
        let scale = evals[idx].max(1e-6).sqrt();
        for i in 0..p {
            lambda.set(i, j, evecs.get(i, idx) * scale);
        }
    }
    let mut psi: Vec<f64> = (0..p).map(|i| (1.0 - (0..k).map(|j| lambda.get(i, j).powi(2)).sum::<f64>()).clamp(0.005, 1.0)).collect();
    let mut log_lik = f64::NEG_INFINITY;
    let mut iterations = 0;
    let max_iter = 500;
    for it in 0..max_iter {
        iterations = it + 1;
        // Σ = ΛΛᵀ + Ψ ; β = Λᵀ Σ⁻¹ ; E[z zᵀ] = I - βΛ + β S βᵀ ; Λ = S βᵀ (E[zzᵀ])⁻¹ ; Ψ = diag(S - Λ β S)
        let mut sigma = lambda.matmul(&lambda.transpose())?;
        for i in 0..p {
            sigma.set(i, i, sigma.get(i, i) + psi[i]);
        }
        let sigma_inv = inverse(&sigma)?;
        let beta = lambda.transpose().matmul(&sigma_inv)?; // k × p
        let beta_s = beta.matmul(&r)?; // k × p
        let mut ezz = beta_s.matmul(&beta.transpose())?; // k × k
        let beta_lambda = beta.matmul(&lambda)?;
        for i in 0..k {
            for j in 0..k {
                let identity = if i == j { 1.0 } else { 0.0 };
                ezz.set(i, j, identity - beta_lambda.get(i, j) + ezz.get(i, j));
            }
        }
        let ezz_inv = inverse(&ezz)?;
        let new_lambda = r.matmul(&beta.transpose())?.matmul(&ezz_inv)?; // p × k
        let lambda_beta_s = new_lambda.matmul(&beta_s)?; // p × p
        let new_psi: Vec<f64> = (0..p).map(|i| (r.get(i, i) - lambda_beta_s.get(i, i)).clamp(0.005, 1.0)).collect();
        // log-likelihood (up to a constant): -n/2 [ln|Σ| + tr(Σ⁻¹ S)]
        let det = {
            let (ev, _) = symmetric_eigen(&sigma)?;
            ev.iter().map(|v| v.max(1e-300).ln()).sum::<f64>()
        };
        let trace: f64 = (0..p).map(|i| (0..p).map(|j| sigma_inv.get(i, j) * r.get(j, i)).sum::<f64>()).sum();
        let ll = -0.5 * n as f64 * (det + trace);
        let change: f64 = (0..p).map(|i| (0..k).map(|j| (new_lambda.get(i, j) - lambda.get(i, j)).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
        lambda = new_lambda;
        psi = new_psi;
        let converged = (ll - log_lik).abs() < 1e-9 * ll.abs().max(1.0) && change < 1e-6;
        log_lik = ll;
        if converged {
            break;
        }
    }
    let loadings = varimax(&lambda, 200);
    let communalities: Vec<f64> = (0..p).map(|i| (0..k).map(|j| loadings.get(i, j).powi(2)).sum()).collect();
    // regression scores: F = Z R⁻¹ Λ (observations × factors) on standardised data
    let r_inv = inverse(&r)?;
    let weights = r_inv.matmul(&loadings)?; // p × k
    let mut scores = Mat::zeros(n, k);
    for obs in 0..n {
        for j in 0..k {
            let mut s = 0.0;
            for i in 0..p {
                s += (columns[i][obs] - means[i]) / sds[i] * weights.get(i, j);
            }
            scores.set(obs, j, s);
        }
    }
    Ok(FactorAnalysis { loadings, specific_variances: psi, communalities, log_likelihood: log_lik, iterations, scores })
}

// ---------------------------------------------------------------------------------------------
// N-way ANOVA

/// One term of an N-way ANOVA table.
#[derive(Debug, Clone)]
pub struct AnovaTerm {
    pub name: String,
    pub sum_sq: f64,
    pub df: usize,
    pub mean_sq: f64,
    pub f: f64,
    pub p_value: f64,
}

/// N-way ANOVA table.
#[derive(Debug, Clone)]
pub struct AnovaN {
    pub terms: Vec<AnovaTerm>,
    pub error_sum_sq: f64,
    pub error_df: usize,
    pub total_sum_sq: f64,
    pub r_squared: f64,
}

fn levels_of(factor: &[i64]) -> Vec<i64> {
    let mut v = factor.to_vec();
    v.sort_unstable();
    v.dedup();
    v
}

/// Sum-to-zero (effect) coded columns of one factor: levels - 1 columns.
fn effect_columns(factor: &[i64], levels: &[i64]) -> Vec<Vec<f64>> {
    let last = *levels.last().unwrap();
    levels[..levels.len() - 1]
        .iter()
        .map(|&lv| {
            factor
                .iter()
                .map(|&f| {
                    if f == lv {
                        1.0
                    } else if f == last {
                        -1.0
                    } else {
                        0.0
                    }
                })
                .collect()
        })
        .collect()
}

fn residual_sum_sq(columns: &[Vec<f64>], y: &[f64]) -> DspResult<f64> {
    let model = crate::regression::fit_linear(columns, y, true, None)?;
    Ok(model.sse)
}

/// N-way analysis of variance (MATLAB `anovan`) of `y` on `factors` (integer level codes, one
/// vector per factor, same length as `y`), with main effects and, when `interactions` is set, all
/// two-way interactions. Sums of squares are type III (each term dropped from the full model with
/// effect coding), as MATLAB's default for balanced designs. Returns the table.
pub fn anovan(y: &[f64], factors: &[Vec<i64>], names: &[String], interactions: bool) -> DspResult<AnovaN> {
    let n = y.len();
    if factors.is_empty() || factors.iter().any(|f| f.len() != n) {
        return Err(DspError::InvalidArgument("anovan needs at least one factor with one level code per observation".into()));
    }
    let levels: Vec<Vec<i64>> = factors.iter().map(|f| levels_of(f)).collect();
    if levels.iter().any(|l| l.len() < 2) {
        return Err(DspError::InvalidArgument("every factor needs at least two levels".into()));
    }
    // design columns per term
    let mut term_columns: Vec<(String, Vec<Vec<f64>>)> = Vec::new();
    let main: Vec<Vec<Vec<f64>>> = factors.iter().zip(&levels).map(|(f, l)| effect_columns(f, l)).collect();
    for (i, cols) in main.iter().enumerate() {
        term_columns.push((names.get(i).cloned().unwrap_or_else(|| format!("factor {}", i + 1)), cols.clone()));
    }
    if interactions {
        for i in 0..factors.len() {
            for j in i + 1..factors.len() {
                let mut cols = Vec::new();
                for a in &main[i] {
                    for b in &main[j] {
                        cols.push(a.iter().zip(b).map(|(x, y)| x * y).collect());
                    }
                }
                let name = format!(
                    "{} × {}",
                    names.get(i).cloned().unwrap_or_else(|| format!("factor {}", i + 1)),
                    names.get(j).cloned().unwrap_or_else(|| format!("factor {}", j + 1))
                );
                term_columns.push((name, cols));
            }
        }
    }
    let full: Vec<Vec<f64>> = term_columns.iter().flat_map(|(_, c)| c.iter().cloned()).collect();
    let p_full = full.len() + 1;
    if n <= p_full {
        return Err(DspError::TooShort { needed: p_full + 1, got: n });
    }
    let sse_full = residual_sum_sq(&full, y)?;
    let error_df = n - p_full;
    let mean_y = stats::mean(y);
    let total_sum_sq: f64 = y.iter().map(|v| (v - mean_y).powi(2)).sum();
    let mut terms = Vec::new();
    for (ti, (name, cols)) in term_columns.iter().enumerate() {
        let reduced: Vec<Vec<f64>> = term_columns.iter().enumerate().filter(|(k, _)| *k != ti).flat_map(|(_, (_, c))| c.iter().cloned()).collect();
        let sse_reduced = residual_sum_sq(&reduced, y)?;
        let sum_sq = (sse_reduced - sse_full).max(0.0);
        let df = cols.len();
        let mean_sq = sum_sq / df.max(1) as f64;
        let f = if sse_full > 0.0 && error_df > 0 { mean_sq / (sse_full / error_df as f64) } else { f64::INFINITY };
        let p_value = if f.is_finite() { 1.0 - stats::f_cdf(f, df as f64, error_df as f64) } else { 0.0 };
        terms.push(AnovaTerm { name: name.clone(), sum_sq, df, mean_sq, f, p_value });
    }
    Ok(AnovaN { terms, error_sum_sq: sse_full, error_df, total_sum_sq, r_squared: 1.0 - sse_full / total_sum_sq.max(1e-300) })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factor_analysis_recovers_two_factors() {
        // six variables from two independent factors plus noise
        let n = 400;
        let mut seed = 7u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 3.4641 // unit variance
        };
        let f1: Vec<f64> = (0..n).map(|_| rnd()).collect();
        let f2: Vec<f64> = (0..n).map(|_| rnd()).collect();
        let loads = [(0.9, 0.0), (0.8, 0.1), (0.7, 0.0), (0.0, 0.9), (0.1, 0.8), (0.0, 0.7)];
        let columns: Vec<Vec<f64>> = loads.iter().map(|(a, b)| (0..n).map(|i| a * f1[i] + b * f2[i] + 0.3 * rnd()).collect()).collect();
        let fa = factoran(&columns, 2).unwrap();
        assert_eq!(fa.loadings.rows, 6);
        // each variable loads mainly on one factor; variables 0..3 share one, 3..6 the other
        let dominant: Vec<usize> = (0..6).map(|i| if fa.loadings.get(i, 0).abs() > fa.loadings.get(i, 1).abs() { 0 } else { 1 }).collect();
        assert_eq!(dominant[0], dominant[1]);
        assert_eq!(dominant[1], dominant[2]);
        assert_eq!(dominant[3], dominant[4]);
        assert_ne!(dominant[0], dominant[3]);
        assert!(fa.communalities[0] > 0.6 && fa.communalities[5] > 0.5, "{:?}", fa.communalities);
        assert!(fa.specific_variances.iter().all(|v| *v > 0.0 && *v < 1.0));
        assert_eq!(fa.scores.rows, n);
        assert!(factoran(&columns[..3], 2).is_err());
    }

    #[test]
    fn n_way_anova_finds_the_active_factors() {
        // factor A (3 levels) has an effect, factor B (2 levels) none, balanced 3 × 2 × 10
        let mut y = Vec::new();
        let mut fa = Vec::new();
        let mut fb = Vec::new();
        let mut seed = 3u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for a in 0..3 {
            for b in 0..2 {
                for _ in 0..10 {
                    y.push(a as f64 * 2.0 + rnd());
                    fa.push(a);
                    fb.push(b);
                }
            }
        }
        let table = anovan(&y, &[fa.clone(), fb.clone()], &["A".into(), "B".into()], true).unwrap();
        assert_eq!(table.terms.len(), 3);
        assert_eq!(table.terms[0].df, 2);
        assert_eq!(table.terms[1].df, 1);
        assert_eq!(table.terms[2].df, 2);
        assert!(table.terms[0].p_value < 1e-6, "A: {:?}", table.terms[0]);
        assert!(table.terms[1].p_value > 0.05, "B: {:?}", table.terms[1]);
        assert_eq!(table.error_df, 60 - 6);
        // the one-way case agrees with the classical F test
        let one = anovan(&y, &[fa], &["A".into()], false).unwrap();
        let (f_classic, _) = {
            let groups: Vec<Vec<f64>> =
                (0..3).map(|a| y.iter().zip(&fb).enumerate().filter(|(i, _)| i / 20 == a).map(|(_, (v, _))| *v).collect()).collect();
            let k = groups.len() as f64;
            let n = y.len() as f64;
            let grand = stats::mean(&y);
            let ssb: f64 = groups.iter().map(|g| g.len() as f64 * (stats::mean(g) - grand).powi(2)).sum();
            let ssw: f64 = groups
                .iter()
                .map(|g| {
                    let m = stats::mean(g);
                    g.iter().map(|v| (v - m).powi(2)).sum::<f64>()
                })
                .sum();
            ((ssb / (k - 1.0)) / (ssw / (n - k)), 0.0)
        };
        assert!((one.terms[0].f - f_classic).abs() < 1e-6 * f_classic, "{} vs {f_classic}", one.terms[0].f);
    }
}
