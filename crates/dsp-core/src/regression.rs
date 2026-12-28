//! Regression (MATLAB `fitlm`/`regress`, `polyfit` with bounds, `robustfit`, `stepwiselm`,
//! `ridge`, `lasso`, `glmfit` logistic/Poisson, a random-intercept `fitlme`, and `canoncorr`).

use crate::ByValue;
use crate::linalg::{Mat, lstsq};
use crate::stats::{f_cdf, normal_cdf, t_ppf, t_sf2};
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};

/// Ordinary least squares with the usual inference (`fitlm`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct LinearModel {
    /// Coefficients, intercept first when `intercept` was requested.
    pub coefficients: Vec<f64>,
    pub standard_errors: Vec<f64>,
    pub t_values: Vec<f64>,
    pub p_values: Vec<f64>,
    /// 95% confidence intervals of the coefficients.
    pub confidence_intervals: Vec<(f64, f64)>,
    pub fitted: Vec<f64>,
    pub residuals: Vec<f64>,
    pub sse: f64,
    pub r_squared: f64,
    pub adjusted_r_squared: f64,
    pub rmse: f64,
    pub dfe: f64,
    pub f_statistic: f64,
    pub f_p_value: f64,
    pub aic: f64,
    pub bic: f64,
    /// (XᵀX)⁻¹ scaled by the error variance (row-major, for prediction bounds).
    pub covariance: Mat,
    pub intercept: bool,
}

fn design_matrix(columns: &[Vec<f64>], intercept: bool, n: usize) -> Mat {
    let mut cols: Vec<Vec<f64>> = Vec::new();
    if intercept {
        cols.push(vec![1.0; n]);
    }
    for c in columns {
        cols.push(c[..n].to_vec());
    }
    Mat::from_columns(&cols)
}

/// Fit `y ≈ X β` by least squares with weights `w` (None = unweighted).
pub fn fit_linear(columns: &[Vec<f64>], y: &[f64], intercept: bool, weights: Option<&[f64]>) -> DspResult<LinearModel> {
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(y.len()).min(y.len());
    let p = columns.len() + usize::from(intercept);
    if n <= p {
        return Err(DspError::TooShort { needed: p + 1, got: n });
    }
    let x = design_matrix(columns, intercept, n);
    let (xw, yw) = match weights {
        Some(w) => {
            let mut xw = x.clone();
            let mut yw = y[..n].to_vec();
            for i in 0..n {
                let s = w[i].max(0.0).sqrt();
                for j in 0..p {
                    xw.set(i, j, x.get(i, j) * s);
                }
                yw[i] *= s;
            }
            (xw, yw)
        }
        None => (x.clone(), y[..n].to_vec()),
    };
    let beta = lstsq(&xw, &yw)?;
    let fitted = x.mul_vec(&beta);
    let residuals: Vec<f64> = (0..n).map(|i| y[i] - fitted[i]).collect();
    let wts: Vec<f64> = weights.map(|w| w[..n].to_vec()).unwrap_or_else(|| vec![1.0; n]);
    let sse: f64 = residuals.iter().zip(&wts).map(|(r, w)| w * r * r).sum();
    let dfe = (n - p) as f64;
    let sigma2 = sse / dfe;
    let xtx = xw.transpose().matmul(&xw)?;
    let mut cov = crate::linalg::inverse(&xtx)?;
    cov.scale(sigma2);
    let se: Vec<f64> = (0..p).map(|j| cov.get(j, j).max(0.0).sqrt()).collect();
    let t: Vec<f64> = (0..p).map(|j| if se[j] > 0.0 { beta[j] / se[j] } else { f64::INFINITY }).collect();
    let pv: Vec<f64> = t.iter().map(|tv| t_sf2(*tv, dfe)).collect();
    let tcrit = t_ppf(0.975, dfe);
    let ci: Vec<(f64, f64)> = (0..p).map(|j| (beta[j] - tcrit * se[j], beta[j] + tcrit * se[j])).collect();
    let wsum: f64 = wts.iter().sum();
    let ymean = y[..n].iter().zip(&wts).map(|(v, w)| v * w).sum::<f64>() / wsum;
    let sst: f64 = y[..n].iter().zip(&wts).map(|(v, w)| w * (v - ymean).powi(2)).sum();
    let r2 = if intercept && sst > 0.0 {
        1.0 - sse / sst
    } else if sst > 0.0 {
        1.0 - sse / y[..n].iter().map(|v| v * v).sum::<f64>()
    } else {
        1.0
    };
    let adj = 1.0 - (1.0 - r2) * (n as f64 - 1.0) / dfe;
    let df_model = (p - usize::from(intercept)).max(1) as f64;
    let ssr = (sst - sse).max(0.0);
    let f = (ssr / df_model) / sigma2.max(1e-300);
    let f_p = 1.0 - f_cdf(f, df_model, dfe);
    let nf = n as f64;
    let loglik = -nf / 2.0 * ((2.0 * std::f64::consts::PI * sse / nf).ln() + 1.0);
    let k = p as f64 + 1.0;
    Ok(LinearModel {
        coefficients: beta,
        standard_errors: se,
        t_values: t,
        p_values: pv,
        confidence_intervals: ci,
        fitted,
        residuals,
        sse,
        r_squared: r2,
        adjusted_r_squared: adj,
        rmse: sigma2.sqrt(),
        dfe,
        f_statistic: f,
        f_p_value: f_p,
        aic: 2.0 * k - 2.0 * loglik,
        bic: k * nf.ln() - 2.0 * loglik,
        covariance: cov,
        intercept,
    })
}

impl LinearModel {
    /// Prediction at a new row of predictors (without the intercept column) with the 95%
    /// confidence interval of the mean response and the prediction interval of a new observation.
    pub fn predict(&self, predictors: &[f64]) -> (f64, (f64, f64), (f64, f64)) {
        let mut row: Vec<f64> = Vec::new();
        if self.intercept {
            row.push(1.0);
        }
        row.extend_from_slice(predictors);
        let yhat: f64 = row.iter().zip(&self.coefficients).map(|(a, b)| a * b).sum();
        let var: f64 = (0..row.len()).map(|i| (0..row.len()).map(|j| row[i] * self.covariance.get(i, j) * row[j]).sum::<f64>()).sum();
        let tcrit = t_ppf(0.975, self.dfe);
        let se_mean = var.max(0.0).sqrt();
        let se_obs = (var + self.rmse * self.rmse).sqrt();
        (yhat, (yhat - tcrit * se_mean, yhat + tcrit * se_mean), (yhat - tcrit * se_obs, yhat + tcrit * se_obs))
    }
}

/// Polynomial fit of any degree with inference (`polyfit` + `S`): coefficients lowest order first.
pub fn polyfit_stats(x: &[f64], y: &[f64], degree: usize) -> DspResult<LinearModel> {
    let n = x.len().min(y.len());
    let columns: Vec<Vec<f64>> = (1..=degree).map(|k| x[..n].iter().map(|v| v.powi(k as i32)).collect()).collect();
    fit_linear(&columns, &y[..n], true, None)
}

/// Evaluate a polynomial model at `xq` with mean-response and prediction bounds (`polyval` with `delta`).
pub fn polyval_bounds(model: &LinearModel, xq: &[f64]) -> Vec<(f64, (f64, f64), (f64, f64))> {
    let degree = model.coefficients.len().saturating_sub(1);
    xq.iter()
        .map(|&v| {
            let row: Vec<f64> = (1..=degree).map(|k| v.powi(k as i32)).collect();
            model.predict(&row)
        })
        .collect()
}

/// Robust regression by iteratively reweighted least squares with the bisquare weight
/// (`robustfit`, tuning constant 4.685, MAD scale). Returns the model and the final weights.
pub fn robustfit(columns: &[Vec<f64>], y: &[f64], intercept: bool, tuning: f64) -> DspResult<(LinearModel, Vec<f64>)> {
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(y.len()).min(y.len());
    let mut weights = vec![1.0; n];
    let mut model = fit_linear(columns, y, intercept, None)?;
    let p = model.coefficients.len();
    let x = design_matrix(columns, intercept, n);
    // leverage of each observation (the diagonal of the hat matrix) does not change between
    // iterations, so it is computed once
    let xtx = x.transpose().matmul(&x)?;
    let inv = crate::linalg::inverse(&xtx)?;
    let leverage: Vec<f64> = (0..n).map(|i| (0..p).map(|a| (0..p).map(|b| x.get(i, a) * inv.get(a, b) * x.get(i, b)).sum::<f64>()).sum()).collect();
    for _ in 0..50 {
        // leverage-adjusted residuals; the MAD ignores the p smallest residuals, as MATLAB does,
        // and is found by selection rather than a full sort
        let mut abs: Vec<f64> = model.residuals.iter().map(|r| r.abs()).collect();
        let start = p.min(abs.len().saturating_sub(1));
        let mad = if abs.is_empty() {
            0.0
        } else {
            let k = start + (abs.len() - start) / 2;
            *abs.select_nth_unstable_by(k, |a, b| a.by_value(b)).1
        };
        let s = (mad / 0.6745).max(1e-12);
        let new_weights: Vec<f64> = model
            .residuals
            .iter()
            .zip(&leverage)
            .map(|(r, h)| {
                let u = r / (tuning * s * (1.0 - h).max(1e-6).sqrt());
                if u.abs() < 1.0 { (1.0 - u * u).powi(2) } else { 0.0 }
            })
            .collect();
        let change: f64 = new_weights.iter().zip(&weights).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        weights = new_weights;
        model = fit_linear(columns, y, intercept, Some(&weights))?;
        if change < 1e-6 {
            break;
        }
    }
    Ok((model, weights))
}

/// Stepwise selection by p-value (`stepwiselm`): forward entry when p < `p_enter`, backward
/// removal when p > `p_remove`. Returns the selected column indices and the final model.
pub fn stepwise(columns: &[Vec<f64>], y: &[f64], p_enter: f64, p_remove: f64) -> DspResult<(Vec<usize>, LinearModel)> {
    let mut selected: Vec<usize> = Vec::new();
    let total = columns.len();
    for _ in 0..(2 * total + 2) {
        let mut changed = false;
        // forward step: the candidate with the smallest p-value
        let mut best: Option<(usize, f64)> = None;
        for j in 0..total {
            if selected.contains(&j) {
                continue;
            }
            let mut trial = selected.clone();
            trial.push(j);
            let cols: Vec<Vec<f64>> = trial.iter().map(|&k| columns[k].clone()).collect();
            if let Ok(m) = fit_linear(&cols, y, true, None) {
                let p = *m.p_values.last().unwrap_or(&1.0);
                if best.map(|(_, bp)| p < bp).unwrap_or(true) {
                    best = Some((j, p));
                }
            }
        }
        if let Some((j, p)) = best {
            if p < p_enter {
                selected.push(j);
                changed = true;
            }
        }
        // backward step: remove the worst
        if selected.len() > 1 {
            let cols: Vec<Vec<f64>> = selected.iter().map(|&k| columns[k].clone()).collect();
            let m = fit_linear(&cols, y, true, None)?;
            let (worst, pw) = m.p_values.iter().enumerate().skip(1).fold((0usize, 0.0f64), |acc, (i, p)| if *p > acc.1 { (i, *p) } else { acc });
            if pw > p_remove {
                selected.remove(worst - 1);
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let cols: Vec<Vec<f64>> = selected.iter().map(|&k| columns[k].clone()).collect();
    let model = if cols.is_empty() { fit_linear(&[], y, true, None)? } else { fit_linear(&cols, y, true, None)? };
    Ok((selected, model))
}

/// Ridge regression (`ridge`) on standardised predictors; returns coefficients on the original scale with the intercept first.
pub fn ridge(columns: &[Vec<f64>], y: &[f64], lambda: f64) -> DspResult<Vec<f64>> {
    let (xs, means, scales, n) = standardise(columns, y.len())?;
    let p = columns.len();
    let ymean = y[..n].iter().sum::<f64>() / n as f64;
    let mut xtx = xs.transpose().matmul(&xs)?;
    for j in 0..p {
        let v = xtx.get(j, j) + lambda;
        xtx.set(j, j, v);
    }
    let yc: Vec<f64> = y[..n].iter().map(|v| v - ymean).collect();
    let xty = xs.transpose().mul_vec(&yc);
    let b_std = crate::linalg::solve(&xtx, &xty)?;
    let b: Vec<f64> = (0..p).map(|j| b_std[j] / scales[j]).collect();
    let intercept = ymean - (0..p).map(|j| b[j] * means[j]).sum::<f64>();
    let mut out = vec![intercept];
    out.extend(b);
    Ok(out)
}

fn standardise(columns: &[Vec<f64>], n_y: usize) -> DspResult<(Mat, Vec<f64>, Vec<f64>, usize)> {
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(n_y).min(n_y);
    if n < 3 || columns.is_empty() {
        return Err(DspError::InvalidArgument("needs at least one predictor and three observations".into()));
    }
    let p = columns.len();
    let means: Vec<f64> = columns.iter().map(|c| c[..n].iter().sum::<f64>() / n as f64).collect();
    let scales: Vec<f64> =
        columns.iter().zip(&means).map(|(c, m)| (c[..n].iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n as f64 - 1.0)).sqrt().max(1e-12)).collect();
    let mut xs = Mat::zeros(n, p);
    for j in 0..p {
        for i in 0..n {
            xs.set(i, j, (columns[j][i] - means[j]) / scales[j]);
        }
    }
    Ok((xs, means, scales, n))
}

/// Lasso by cyclic coordinate descent on standardised predictors (`lasso`): returns the
/// coefficients on the original scale (intercept first) and the number of non-zero predictors.
pub fn lasso(columns: &[Vec<f64>], y: &[f64], lambda: f64, max_iter: usize) -> DspResult<(Vec<f64>, usize)> {
    let (xs, means, scales, n) = standardise(columns, y.len())?;
    let p = columns.len();
    let nf = n as f64;
    let ymean = y[..n].iter().sum::<f64>() / nf;
    let yc: Vec<f64> = y[..n].iter().map(|v| v - ymean).collect();
    let mut beta = vec![0.0; p];
    let mut residual = yc.clone();
    let col_norm: Vec<f64> = (0..p).map(|j| (0..n).map(|i| xs.get(i, j).powi(2)).sum::<f64>() / nf).collect();
    for _ in 0..max_iter.max(1) {
        let mut max_change: f64 = 0.0;
        for j in 0..p {
            let rho = (0..n).map(|i| xs.get(i, j) * (residual[i] + xs.get(i, j) * beta[j])).sum::<f64>() / nf;
            let new = if rho > lambda {
                (rho - lambda) / col_norm[j]
            } else if rho < -lambda {
                (rho + lambda) / col_norm[j]
            } else {
                0.0
            };
            if new != beta[j] {
                let delta = new - beta[j];
                for i in 0..n {
                    residual[i] -= delta * xs.get(i, j);
                }
                max_change = max_change.max(delta.abs());
                beta[j] = new;
            }
        }
        if max_change < 1e-9 {
            break;
        }
    }
    let b: Vec<f64> = (0..p).map(|j| beta[j] / scales[j]).collect();
    let intercept = ymean - (0..p).map(|j| b[j] * means[j]).sum::<f64>();
    let nonzero = beta.iter().filter(|v| **v != 0.0).count();
    let mut out = vec![intercept];
    out.extend(b);
    Ok((out, nonzero))
}

/// Generalised linear model family (`glmfit`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GlmFamily {
    /// Bernoulli outcome with the logit link.
    Logistic,
    /// Count outcome with the log link.
    Poisson,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct GlmModel {
    pub coefficients: Vec<f64>,
    pub standard_errors: Vec<f64>,
    pub z_values: Vec<f64>,
    pub p_values: Vec<f64>,
    pub fitted: Vec<f64>,
    pub deviance: f64,
    pub null_deviance: f64,
    pub log_likelihood: f64,
    pub aic: f64,
    pub iterations: usize,
    pub converged: bool,
}

/// Fit a GLM by iteratively reweighted least squares (Fisher scoring). The intercept is always included.
pub fn glmfit(columns: &[Vec<f64>], y: &[f64], family: GlmFamily) -> DspResult<GlmModel> {
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(y.len()).min(y.len());
    let p = columns.len() + 1;
    if n <= p {
        return Err(DspError::TooShort { needed: p + 1, got: n });
    }
    let x = design_matrix(columns, true, n);
    let y = &y[..n];
    let mut beta = vec![0.0; p];
    let ymean = y.iter().sum::<f64>() / n as f64;
    beta[0] = match family {
        GlmFamily::Logistic => (ymean.clamp(1e-6, 1.0 - 1e-6) / (1.0 - ymean.clamp(1e-6, 1.0 - 1e-6))).ln(),
        GlmFamily::Poisson => ymean.max(1e-6).ln(),
    };
    let mean_of = |eta: f64| -> f64 {
        match family {
            GlmFamily::Logistic => 1.0 / (1.0 + (-eta).exp()),
            GlmFamily::Poisson => eta.exp(),
        }
    };
    let deviance_of = |mu: &[f64]| -> f64 {
        match family {
            GlmFamily::Logistic => {
                2.0 * y
                    .iter()
                    .zip(mu)
                    .map(|(yi, m)| {
                        let m = m.clamp(1e-12, 1.0 - 1e-12);
                        let a = if *yi > 0.0 { yi * (yi / m).ln() } else { 0.0 };
                        let b = if *yi < 1.0 { (1.0 - yi) * ((1.0 - yi) / (1.0 - m)).ln() } else { 0.0 };
                        a + b
                    })
                    .sum::<f64>()
            }
            GlmFamily::Poisson => {
                2.0 * y
                    .iter()
                    .zip(mu)
                    .map(|(yi, m)| {
                        let a = if *yi > 0.0 { yi * (yi / m.max(1e-300)).ln() } else { 0.0 };
                        a - (yi - m)
                    })
                    .sum::<f64>()
            }
        }
    };
    let mut converged = false;
    let mut iterations = 0;
    let mut mu: Vec<f64> = x.mul_vec(&beta).iter().map(|e| mean_of(*e)).collect();
    let mut dev = deviance_of(&mu);
    for it in 0..100 {
        iterations = it + 1;
        let eta = x.mul_vec(&beta);
        // working response and weights
        let mut w = vec![0.0; n];
        let mut z = vec![0.0; n];
        for i in 0..n {
            let m = mu[i];
            let (dmu, var) = match family {
                GlmFamily::Logistic => {
                    let m = m.clamp(1e-10, 1.0 - 1e-10);
                    (m * (1.0 - m), m * (1.0 - m))
                }
                GlmFamily::Poisson => (m.max(1e-10), m.max(1e-10)),
            };
            w[i] = dmu * dmu / var;
            z[i] = eta[i] + (y[i] - m) / dmu;
        }
        let mut xw = x.clone();
        let mut zw = z.clone();
        for i in 0..n {
            let s = w[i].sqrt();
            for j in 0..p {
                xw.set(i, j, x.get(i, j) * s);
            }
            zw[i] *= s;
        }
        let new_beta = lstsq(&xw, &zw)?;
        let new_mu: Vec<f64> = x.mul_vec(&new_beta).iter().map(|e| mean_of(*e)).collect();
        let new_dev = deviance_of(&new_mu);
        let change = beta.iter().zip(&new_beta).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        beta = new_beta;
        mu = new_mu;
        let rel = (dev - new_dev).abs() / (dev.abs() + 0.1);
        dev = new_dev;
        if change < 1e-8 || rel < 1e-10 {
            converged = true;
            break;
        }
    }
    // covariance from the final weights
    let mut xtwx = Mat::zeros(p, p);
    for i in 0..n {
        let wi = match family {
            GlmFamily::Logistic => mu[i] * (1.0 - mu[i]),
            GlmFamily::Poisson => mu[i],
        };
        for a in 0..p {
            for b in 0..p {
                let v = xtwx.get(a, b) + wi * x.get(i, a) * x.get(i, b);
                xtwx.set(a, b, v);
            }
        }
    }
    let cov = crate::linalg::inverse(&xtwx)?;
    let se: Vec<f64> = (0..p).map(|j| cov.get(j, j).max(0.0).sqrt()).collect();
    let z_values: Vec<f64> = (0..p).map(|j| if se[j] > 0.0 { beta[j] / se[j] } else { 0.0 }).collect();
    let p_values: Vec<f64> = z_values.iter().map(|z| 2.0 * (1.0 - normal_cdf(z.abs()))).collect();
    let null_mu = vec![ymean; n];
    let null_deviance = deviance_of(&null_mu);
    let log_likelihood = match family {
        GlmFamily::Logistic => y
            .iter()
            .zip(&mu)
            .map(|(yi, m)| {
                let m = m.clamp(1e-12, 1.0 - 1e-12);
                yi * m.ln() + (1.0 - yi) * (1.0 - m).ln()
            })
            .sum::<f64>(),
        GlmFamily::Poisson => y.iter().zip(&mu).map(|(yi, m)| yi * m.max(1e-300).ln() - m - crate::stats::ln_gamma(yi + 1.0)).sum::<f64>(),
    };
    Ok(GlmModel {
        coefficients: beta,
        standard_errors: se,
        z_values,
        p_values,
        fitted: mu,
        deviance: dev,
        null_deviance,
        log_likelihood,
        aic: 2.0 * p as f64 - 2.0 * log_likelihood,
        iterations,
        converged,
    })
}

/// Linear mixed model with one random intercept per group (`fitlme(y ~ x + (1|group))`),
/// estimated by maximum likelihood with an EM iteration on the variance components.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct MixedModel {
    pub fixed_effects: Vec<f64>,
    pub fixed_standard_errors: Vec<f64>,
    pub fixed_p_values: Vec<f64>,
    pub group_names: Vec<String>,
    pub random_intercepts: Vec<f64>,
    pub sigma_group: f64,
    pub sigma_residual: f64,
    pub intraclass_correlation: f64,
    pub log_likelihood: f64,
    pub iterations: usize,
}

pub fn mixed_random_intercept(columns: &[Vec<f64>], y: &[f64], groups: &[String]) -> DspResult<MixedModel> {
    let n = columns.iter().map(|c| c.len()).min().unwrap_or(y.len()).min(y.len()).min(groups.len());
    let p = columns.len() + 1;
    if n <= p + 1 {
        return Err(DspError::TooShort { needed: p + 2, got: n });
    }
    let mut names: Vec<String> = groups[..n].to_vec();
    names.sort();
    names.dedup();
    let g = names.len();
    if g < 2 {
        return Err(DspError::InvalidArgument("a mixed model needs at least two groups".into()));
    }
    let index: Vec<usize> = groups[..n].iter().map(|s| names.iter().position(|t| t == s).unwrap()).collect();
    let x = design_matrix(columns, true, n);
    let y = &y[..n];
    let ols = fit_linear(columns, y, true, None)?;
    let mut beta = ols.coefficients.clone();
    let mut sigma2_e = ols.rmse.powi(2) * 0.5;
    let mut sigma2_b = ols.rmse.powi(2) * 0.5;
    let counts: Vec<f64> = (0..g).map(|k| index.iter().filter(|i| **i == k).count() as f64).collect();
    let mut b = vec![0.0; g];
    let mut iterations = 0;
    for it in 0..500 {
        iterations = it + 1;
        // E-step: posterior of the random intercepts given beta
        let xb = x.mul_vec(&beta);
        let mut sums = vec![0.0; g];
        for i in 0..n {
            sums[index[i]] += y[i] - xb[i];
        }
        let mut post_var = vec![0.0; g];
        for k in 0..g {
            let lambda = sigma2_b / (sigma2_b + sigma2_e / counts[k]);
            b[k] = lambda * sums[k] / counts[k];
            post_var[k] = 1.0 / (1.0 / sigma2_b + counts[k] / sigma2_e);
        }
        // M-step: beta from y − b, then the variance components
        let yb: Vec<f64> = (0..n).map(|i| y[i] - b[index[i]]).collect();
        let new_beta = lstsq(&x, &yb)?;
        let xb = x.mul_vec(&new_beta);
        let mut sse = 0.0;
        for i in 0..n {
            sse += (y[i] - xb[i] - b[index[i]]).powi(2) + post_var[index[i]];
        }
        let new_sigma2_e = (sse / n as f64).max(1e-12);
        let new_sigma2_b = ((0..g).map(|k| b[k] * b[k] + post_var[k]).sum::<f64>() / g as f64).max(1e-12);
        let change =
            (new_sigma2_e - sigma2_e).abs() + (new_sigma2_b - sigma2_b).abs() + beta.iter().zip(&new_beta).map(|(a, c)| (a - c).abs()).sum::<f64>();
        beta = new_beta;
        sigma2_e = new_sigma2_e;
        sigma2_b = new_sigma2_b;
        if change < 1e-10 {
            break;
        }
    }
    // GLS covariance of the fixed effects: (Xᵀ V⁻¹ X)⁻¹ with V block-diagonal compound symmetry
    let mut xtvx = Mat::zeros(p, p);
    let mut loglik = 0.0;
    let xb = x.mul_vec(&beta);
    for k in 0..g {
        let rows: Vec<usize> = (0..n).filter(|i| index[*i] == k).collect();
        let m = rows.len() as f64;
        // V⁻¹ = (1/σe²)(I − c 11ᵀ), c = σb² / (σe² + m σb²)
        let c = sigma2_b / (sigma2_e + m * sigma2_b);
        let col_sums: Vec<f64> = (0..p).map(|j| rows.iter().map(|&i| x.get(i, j)).sum()).collect();
        for a in 0..p {
            for bb in 0..p {
                let direct: f64 = rows.iter().map(|&i| x.get(i, a) * x.get(i, bb)).sum();
                let v = xtvx.get(a, bb) + (direct - c * col_sums[a] * col_sums[bb]) / sigma2_e;
                xtvx.set(a, bb, v);
            }
        }
        let r: Vec<f64> = rows.iter().map(|&i| y[i] - xb[i]).collect();
        let rsum: f64 = r.iter().sum();
        let quad = (r.iter().map(|v| v * v).sum::<f64>() - c * rsum * rsum) / sigma2_e;
        let logdet = m * sigma2_e.ln() + (1.0 + m * sigma2_b / sigma2_e).ln();
        loglik += -0.5 * (m * (2.0 * std::f64::consts::PI).ln() + logdet + quad);
    }
    let cov = crate::linalg::inverse(&xtvx)?;
    let se: Vec<f64> = (0..p).map(|j| cov.get(j, j).max(0.0).sqrt()).collect();
    let df = (n - p) as f64;
    let pv: Vec<f64> = (0..p).map(|j| if se[j] > 0.0 { t_sf2(beta[j] / se[j], df) } else { 0.0 }).collect();
    Ok(MixedModel {
        fixed_effects: beta,
        fixed_standard_errors: se,
        fixed_p_values: pv,
        group_names: names,
        random_intercepts: b,
        sigma_group: sigma2_b.sqrt(),
        sigma_residual: sigma2_e.sqrt(),
        intraclass_correlation: sigma2_b / (sigma2_b + sigma2_e),
        log_likelihood: loglik,
        iterations,
    })
}

/// Canonical correlations between two sets of variables (`canoncorr`): returns the correlations
/// (descending) and the canonical coefficient matrices A (p × d) and B (q × d).
pub fn canoncorr(x: &[Vec<f64>], y: &[Vec<f64>]) -> DspResult<(Vec<f64>, Mat, Mat)> {
    let n = x.iter().chain(y.iter()).map(|c| c.len()).min().unwrap_or(0);
    let (p, q) = (x.len(), y.len());
    if p == 0 || q == 0 || n <= p + q {
        return Err(DspError::InvalidArgument("canoncorr needs more observations than variables".into()));
    }
    let centre = |cols: &[Vec<f64>]| -> Mat {
        let mut m = Mat::zeros(n, cols.len());
        for (j, c) in cols.iter().enumerate() {
            let mean = c[..n].iter().sum::<f64>() / n as f64;
            for i in 0..n {
                m.set(i, j, c[i] - mean);
            }
        }
        m
    };
    let xc = centre(x);
    let yc = centre(y);
    let (qx, rx) = crate::matrix::qr(&xc);
    let (qy, ry) = crate::matrix::qr(&yc);
    // thin Q: first p (q) columns
    let thin = |qm: &Mat, k: usize| -> Mat {
        let mut t = Mat::zeros(n, k);
        for i in 0..n {
            for j in 0..k {
                t.set(i, j, qm.get(i, j));
            }
        }
        t
    };
    let qx = thin(&qx, p);
    let qy = thin(&qy, q);
    let m = qx.transpose().matmul(&qy)?;
    let s = crate::matrix::svd(&m)?;
    let d = p.min(q);
    let rx_small = {
        let mut t = Mat::zeros(p, p);
        for i in 0..p {
            for j in 0..p {
                t.set(i, j, rx.get(i, j));
            }
        }
        t
    };
    let ry_small = {
        let mut t = Mat::zeros(q, q);
        for i in 0..q {
            for j in 0..q {
                t.set(i, j, ry.get(i, j));
            }
        }
        t
    };
    let a = crate::linalg::inverse(&rx_small)?.matmul(&s.u)?;
    let b = crate::linalg::inverse(&ry_small)?.matmul(&s.v)?;
    let scale = ((n - 1) as f64).sqrt();
    let mut a_out = Mat::zeros(p, d);
    let mut b_out = Mat::zeros(q, d);
    for j in 0..d {
        for i in 0..p {
            a_out.set(i, j, a.get(i, j) * scale);
        }
        for i in 0..q {
            b_out.set(i, j, b.get(i, j) * scale);
        }
    }
    Ok((s.singular_values[..d].to_vec(), a_out, b_out))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::distributions::{Distribution, Rng};

    #[test]
    fn linear_model_inference_and_prediction() {
        let x: Vec<f64> = (0..40).map(|i| i as f64 * 0.25).collect();
        let mut rng = Rng::new(1);
        let y: Vec<f64> = x.iter().map(|v| 1.5 + 2.0 * v + 0.3 * rng.normal()).collect();
        let m = fit_linear(&[x.clone()], &y, true, None).unwrap();
        assert!((m.coefficients[1] - 2.0).abs() < 0.1 && (m.coefficients[0] - 1.5).abs() < 0.3, "{:?}", m.coefficients);
        assert!(m.p_values[1] < 1e-10 && m.r_squared > 0.98);
        assert!(m.confidence_intervals[1].0 < 2.0 && m.confidence_intervals[1].1 > 2.0);
        let (yhat, ci, pi) = m.predict(&[5.0]);
        assert!((yhat - 11.5).abs() < 0.3 && ci.0 < yhat && pi.0 < ci.0 && pi.1 > ci.1);
        let poly = polyfit_stats(&x, &y, 2).unwrap();
        assert!(poly.coefficients[2].abs() < 0.05 && poly.p_values[2] > 0.05);
        let bounds = polyval_bounds(&poly, &[1.0, 2.0]);
        assert_eq!(bounds.len(), 2);
    }

    #[test]
    fn robust_fit_ignores_outliers() {
        let x: Vec<f64> = (0..50).map(|i| i as f64 * 0.2).collect();
        let mut y: Vec<f64> = x.iter().map(|v| 1.0 + 3.0 * v).collect();
        y[10] += 40.0;
        y[30] -= 35.0;
        let ols = fit_linear(&[x.clone()], &y, true, None).unwrap();
        let (robust, weights) = robustfit(&[x.clone()], &y, true, 4.685).unwrap();
        assert!((robust.coefficients[1] - 3.0).abs() < 0.05, "{:?}", robust.coefficients);
        assert!((ols.coefficients[1] - 3.0).abs() > (robust.coefficients[1] - 3.0).abs());
        assert!(weights[10] < 0.01 && weights[30] < 0.01 && weights[0] > 0.9);
    }

    #[test]
    fn stepwise_ridge_and_lasso_select_true_predictors() {
        let mut rng = Rng::new(5);
        let n = 120;
        let x1: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
        let x2: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
        let x3: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
        let y: Vec<f64> = (0..n).map(|i| 2.0 * x1[i] - 1.5 * x3[i] + 0.2 * rng.normal()).collect();
        let (selected, model) = stepwise(&[x1.clone(), x2.clone(), x3.clone()], &y, 0.05, 0.10).unwrap();
        let mut s = selected.clone();
        s.sort();
        assert_eq!(s, vec![0, 2], "{selected:?}");
        assert!(model.r_squared > 0.95);
        let (coef, nonzero) = lasso(&[x1.clone(), x2.clone(), x3.clone()], &y, 0.1, 500).unwrap();
        assert_eq!(nonzero, 2, "{coef:?}");
        assert!(coef[2].abs() < 1e-9 && (coef[1] - 2.0).abs() < 0.2 && (coef[3] + 1.5).abs() < 0.2);
        let r = ridge(&[x1.clone(), x2.clone(), x3.clone()], &y, 1.0).unwrap();
        assert!((r[1] - 2.0).abs() < 0.1 && r[2].abs() < 0.1);
    }

    #[test]
    fn glm_logistic_and_poisson() {
        let mut rng = Rng::new(8);
        let n = 400;
        let x: Vec<f64> = (0..n).map(|_| rng.normal() * 2.0).collect();
        let y: Vec<f64> = x.iter().map(|v| if rng.uniform() < 1.0 / (1.0 + (-(0.5 + 1.5 * v)).exp()) { 1.0 } else { 0.0 }).collect();
        let m = glmfit(&[x.clone()], &y, GlmFamily::Logistic).unwrap();
        assert!(m.converged);
        assert!((m.coefficients[1] - 1.5).abs() < 0.4 && (m.coefficients[0] - 0.5).abs() < 0.4, "{:?}", m.coefficients);
        assert!(m.p_values[1] < 1e-6 && m.deviance < m.null_deviance);
        let counts: Vec<f64> = x.iter().map(|v| Distribution::Poisson { lambda: (0.3 + 0.4 * v).exp() }.random(&mut rng, 1)[0]).collect();
        let pm = glmfit(&[x.clone()], &counts, GlmFamily::Poisson).unwrap();
        assert!((pm.coefficients[1] - 0.4).abs() < 0.1 && (pm.coefficients[0] - 0.3).abs() < 0.15, "{:?}", pm.coefficients);
    }

    #[test]
    fn mixed_model_recovers_group_variance() {
        let mut rng = Rng::new(21);
        let groups_n = 12;
        let per = 15;
        let mut x = Vec::new();
        let mut y = Vec::new();
        let mut g = Vec::new();
        let offsets: Vec<f64> = (0..groups_n).map(|_| 2.0 * rng.normal()).collect();
        for k in 0..groups_n {
            for _ in 0..per {
                let xi = rng.normal();
                x.push(xi);
                y.push(1.0 + 0.8 * xi + offsets[k] + 0.5 * rng.normal());
                g.push(format!("s{k}"));
            }
        }
        let m = mixed_random_intercept(&[x], &y, &g).unwrap();
        assert!((m.fixed_effects[1] - 0.8).abs() < 0.1, "{:?}", m.fixed_effects);
        assert!((m.sigma_residual - 0.5).abs() < 0.1, "sigma_e {}", m.sigma_residual);
        assert!(m.sigma_group > 1.0 && m.sigma_group < 3.5, "sigma_b {}", m.sigma_group);
        assert!(m.intraclass_correlation > 0.8);
        assert_eq!(m.random_intercepts.len(), groups_n);
    }

    #[test]
    fn canonical_correlation_of_shared_component() {
        let mut rng = Rng::new(2);
        let n = 200;
        let shared: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
        let x = vec![shared.iter().map(|s| s + 0.3 * rng.normal()).collect::<Vec<f64>>(), (0..n).map(|_| rng.normal()).collect::<Vec<f64>>()];
        let y = vec![
            shared.iter().map(|s| -s + 0.3 * rng.normal()).collect::<Vec<f64>>(),
            (0..n).map(|_| rng.normal()).collect::<Vec<f64>>(),
            (0..n).map(|_| rng.normal()).collect::<Vec<f64>>(),
        ];
        let (rho, a, b) = canoncorr(&x, &y).unwrap();
        assert_eq!(rho.len(), 2);
        assert!(rho[0] > 0.85 && rho[1] < 0.3, "{rho:?}");
        assert_eq!(a.rows, 2);
        assert_eq!(b.rows, 3);
    }
}
