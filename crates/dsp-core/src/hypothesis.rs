//! Hypothesis tests beyond the basic set in `stats.rs` (MATLAB `signtest`, `kstest`, `kstest2`,
//! `lillietest`, `jbtest`, `adtest`, `chi2gof`, `crosstab`, `fishertest`, `vartest`, `vartest2`,
//! `bartlett`, `levene`, `runstest`, `ztest`, `anova2`, `friedman`, `multcompare` Tukey HSD,
//! effect sizes, `sampsizepwr`, Kendall's tau and `partialcorr`).

use crate::ByValue;
use crate::distributions::Distribution;
use crate::stats::{TestResult, chi2_cdf, f_cdf, ln_gamma, mean, normal_cdf, rankdata, std, t_cdf, t_ppf};
use crate::{DspError, DspResult};
use std::f64::consts::PI;

fn two_sided_normal(z: f64) -> f64 {
    2.0 * (1.0 - normal_cdf(z.abs()))
}

fn ln_binomial(n: f64, k: f64) -> f64 {
    ln_gamma(n + 1.0) - ln_gamma(k + 1.0) - ln_gamma(n - k + 1.0)
}

/// Exact binomial CDF P(X ≤ k) with n trials and success probability p.
fn binomial_cdf(k: i64, n: i64, p: f64) -> f64 {
    if k < 0 {
        return 0.0;
    }
    if k >= n {
        return 1.0;
    }
    let nf = n as f64;
    (0..=k).map(|i| (ln_binomial(nf, i as f64) + i as f64 * p.ln() + (nf - i as f64) * (1.0 - p).ln()).exp()).sum::<f64>().min(1.0)
}

/// Sign test (`signtest`): paired `x` vs `y`, or `x` vs the median `mu` when `y` is `None`. Exact two-sided.
pub fn signtest(x: &[f64], y: Option<&[f64]>, mu: f64) -> DspResult<TestResult> {
    let diffs: Vec<f64> = match y {
        Some(y) => x.iter().zip(y).map(|(a, b)| a - b).collect(),
        None => x.iter().map(|a| a - mu).collect(),
    };
    let nonzero: Vec<f64> = diffs.into_iter().filter(|d| *d != 0.0).collect();
    let n = nonzero.len() as i64;
    if n == 0 {
        return Err(DspError::InvalidArgument("sign test: all differences are zero".into()));
    }
    let plus = nonzero.iter().filter(|d| **d > 0.0).count() as i64;
    let minus = n - plus;
    let k = plus.min(minus);
    let p = (2.0 * binomial_cdf(k, n, 0.5)).min(1.0);
    Ok(TestResult {
        statistic: k as f64,
        p_value: p,
        df: n as f64,
        effect_size: (plus - minus) as f64 / n as f64,
        n1: plus as usize,
        n2: minus as usize,
    })
}

/// Kolmogorov distribution survival function (asymptotic series), with the small-sample
/// correction of Stephens used by MATLAB's `kstest` for n ≥ 4.
fn kolmogorov_sf(d: f64, n: f64) -> f64 {
    let lambda = d * (n.sqrt() + 0.12 + 0.11 / n.sqrt());
    if lambda < 1e-6 {
        return 1.0;
    }
    let mut sum = 0.0;
    for k in 1..200 {
        let term = (-2.0 * (k as f64).powi(2) * lambda * lambda).exp();
        sum += if k % 2 == 1 { term } else { -term };
        if term < 1e-12 {
            break;
        }
    }
    (2.0 * sum).clamp(0.0, 1.0)
}

/// One-sample Kolmogorov–Smirnov test against a continuous distribution (`kstest`).
pub fn kstest(x: &[f64], reference: &Distribution) -> DspResult<TestResult> {
    let n = x.len();
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.by_value(b));
    let nf = n as f64;
    let mut d: f64 = 0.0;
    for (i, &v) in s.iter().enumerate() {
        let cdf = reference.cdf(v);
        d = d.max((cdf - i as f64 / nf).abs()).max(((i + 1) as f64 / nf - cdf).abs());
    }
    Ok(TestResult { statistic: d, p_value: kolmogorov_sf(d, nf), df: nf, effect_size: d, n1: n, n2: 0 })
}

/// Two-sample Kolmogorov–Smirnov test (`kstest2`).
pub fn kstest2(x: &[f64], y: &[f64]) -> DspResult<TestResult> {
    if x.len() < 2 || y.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len().min(y.len()) });
    }
    let mut a = x.to_vec();
    let mut b = y.to_vec();
    a.sort_by(|p, q| p.by_value(q));
    b.sort_by(|p, q| p.by_value(q));
    let (n1, n2) = (a.len() as f64, b.len() as f64);
    let mut all: Vec<f64> = a.iter().chain(b.iter()).copied().collect();
    all.sort_by(|p, q| p.by_value(q));
    all.dedup();
    let mut d: f64 = 0.0;
    for &v in &all {
        let fa = a.iter().filter(|p| **p <= v).count() as f64 / n1;
        let fb = b.iter().filter(|p| **p <= v).count() as f64 / n2;
        d = d.max((fa - fb).abs());
    }
    let ne = n1 * n2 / (n1 + n2);
    Ok(TestResult { statistic: d, p_value: kolmogorov_sf(d, ne), df: ne, effect_size: d, n1: x.len(), n2: y.len() })
}

/// Lilliefors test for normality (`lillietest`): KS statistic with estimated mean and standard
/// deviation; p-value from the Dallal–Wilkinson (1986) approximation.
pub fn lillietest(x: &[f64]) -> DspResult<TestResult> {
    let n = x.len();
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    let reference = Distribution::Normal { mu: mean(x), sigma: std(x, 1) };
    let ks = kstest(x, &reference)?;
    let d = ks.statistic;
    let nf = n as f64;
    // Dallal & Wilkinson: for p < 0.1; otherwise a conservative extrapolation with the modified statistic
    let p = if nf <= 100.0 {
        let kd = d;
        let nd = nf;
        (-7.01256 * kd * kd * (nd + 2.78019) + 2.99587 * kd * (nd + 2.78019).sqrt() - 0.122119 + 0.974598 / nd.sqrt() + 1.67997 / nd).exp()
    } else {
        let kd = d * (nf / 100.0).powf(0.49);
        let nd = 100.0;
        (-7.01256 * kd * kd * (nd + 2.78019) + 2.99587 * kd * (nd + 2.78019).sqrt() - 0.122119 + 0.974598 / nd.sqrt() + 1.67997 / nd).exp()
    };
    let p = if p > 0.1 {
        // beyond the validity of the approximation: fall back to the asymptotic Kolmogorov value, capped
        kolmogorov_sf(d, nf).max(0.1).min(1.0)
    } else {
        p.clamp(0.0, 1.0)
    };
    Ok(TestResult { statistic: d, p_value: p, df: nf, effect_size: d, n1: n, n2: 0 })
}

/// Jarque–Bera test for normality (`jbtest`), asymptotic chi-square(2) p-value.
pub fn jbtest(x: &[f64]) -> DspResult<TestResult> {
    let n = x.len();
    if n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    let m = mean(x);
    let m2 = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n as f64;
    let m3 = x.iter().map(|v| (v - m).powi(3)).sum::<f64>() / n as f64;
    let m4 = x.iter().map(|v| (v - m).powi(4)).sum::<f64>() / n as f64;
    let skew = m3 / m2.powf(1.5);
    let kurt = m4 / (m2 * m2);
    let jb = n as f64 / 6.0 * (skew * skew + (kurt - 3.0).powi(2) / 4.0);
    Ok(TestResult { statistic: jb, p_value: 1.0 - chi2_cdf(jb, 2.0), df: 2.0, effect_size: skew, n1: n, n2: 0 })
}

/// Anderson–Darling test for normality with estimated parameters (`adtest`), Stephens' p-value.
pub fn adtest(x: &[f64]) -> DspResult<TestResult> {
    let n = x.len();
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.by_value(b));
    let mu = mean(x);
    let sd = std(x, 1);
    let nf = n as f64;
    let mut a2 = 0.0;
    for (i, &v) in s.iter().enumerate() {
        let z = normal_cdf((v - mu) / sd).clamp(1e-300, 1.0 - 1e-16);
        let z_rev = normal_cdf((s[n - 1 - i] - mu) / sd).clamp(1e-300, 1.0 - 1e-16);
        a2 += (2.0 * i as f64 + 1.0) * (z.ln() + (1.0 - z_rev).ln());
    }
    let a2 = -nf - a2 / nf;
    let a2_star = a2 * (1.0 + 0.75 / nf + 2.25 / (nf * nf));
    // Stephens' curve turns upwards again far outside its range, where the answer is clear anyway
    let p = if a2_star >= 10.0 {
        3.7e-24
    } else if a2_star >= 0.6 {
        (1.2937 - 5.709 * a2_star + 0.0186 * a2_star * a2_star).exp()
    } else if a2_star >= 0.34 {
        (0.9177 - 4.279 * a2_star - 1.38 * a2_star * a2_star).exp()
    } else if a2_star >= 0.2 {
        1.0 - (-8.318 + 42.796 * a2_star - 59.938 * a2_star * a2_star).exp()
    } else {
        1.0 - (-13.436 + 101.14 * a2_star - 223.73 * a2_star * a2_star).exp()
    };
    Ok(TestResult { statistic: a2_star, p_value: p.clamp(0.0, 1.0), df: nf, effect_size: a2, n1: n, n2: 0 })
}

/// Chi-square goodness of fit (`chi2gof`) from observed and expected counts; `fitted_params`
/// parameters were estimated from the data (reduces the degrees of freedom).
pub fn chi2gof(observed: &[f64], expected: &[f64], fitted_params: usize) -> DspResult<TestResult> {
    let k = observed.len().min(expected.len());
    if k < 2 {
        return Err(DspError::InvalidArgument("chi2gof needs at least two bins".into()));
    }
    let stat: f64 = (0..k).filter(|i| expected[*i] > 0.0).map(|i| (observed[i] - expected[i]).powi(2) / expected[i]).sum();
    let df = (k - 1).saturating_sub(fitted_params).max(1) as f64;
    Ok(TestResult {
        statistic: stat,
        p_value: 1.0 - chi2_cdf(stat, df),
        df,
        effect_size: (stat / observed.iter().sum::<f64>().max(1.0)).sqrt(),
        n1: k,
        n2: 0,
    })
}

/// Expected bin counts for a distribution on the histogram edges (for `chi2gof` against a fit).
pub fn expected_counts(edges: &[f64], reference: &Distribution, n: usize) -> Vec<f64> {
    edges.windows(2).map(|w| n as f64 * (reference.cdf(w[1]) - reference.cdf(w[0]))).collect()
}

/// Contingency table from two label vectors (`crosstab`) with the chi-square test of
/// independence and Cramér's V. Returns (row labels, column labels, table, test).
pub fn crosstab(a: &[f64], b: &[f64]) -> DspResult<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>, TestResult)> {
    let n = a.len().min(b.len());
    if n < 2 {
        return Err(DspError::TooShort { needed: 2, got: n });
    }
    let mut rows: Vec<f64> = a[..n].to_vec();
    rows.sort_by(|x, y| x.by_value(y));
    rows.dedup();
    let mut cols: Vec<f64> = b[..n].to_vec();
    cols.sort_by(|x, y| x.by_value(y));
    cols.dedup();
    let mut table = vec![vec![0.0; cols.len()]; rows.len()];
    for i in 0..n {
        let r = rows.iter().position(|v| *v == a[i]).unwrap();
        let c = cols.iter().position(|v| *v == b[i]).unwrap();
        table[r][c] += 1.0;
    }
    let test = chi2_independence(&table)?;
    Ok((rows, cols, table, test))
}

/// Chi-square test of independence on a contingency table; effect size is Cramér's V.
pub fn chi2_independence(table: &[Vec<f64>]) -> DspResult<TestResult> {
    let r = table.len();
    let c = table.first().map(|row| row.len()).unwrap_or(0);
    if r < 2 || c < 2 {
        return Err(DspError::InvalidArgument("a contingency table needs at least 2 × 2 cells".into()));
    }
    let total: f64 = table.iter().flatten().sum();
    let row_sums: Vec<f64> = table.iter().map(|row| row.iter().sum()).collect();
    let col_sums: Vec<f64> = (0..c).map(|j| table.iter().map(|row| row[j]).sum()).collect();
    let mut stat = 0.0;
    for i in 0..r {
        for j in 0..c {
            let e = row_sums[i] * col_sums[j] / total;
            if e > 0.0 {
                stat += (table[i][j] - e).powi(2) / e;
            }
        }
    }
    let df = ((r - 1) * (c - 1)) as f64;
    let v = (stat / (total * (r.min(c) - 1) as f64)).sqrt();
    Ok(TestResult { statistic: stat, p_value: 1.0 - chi2_cdf(stat, df), df, effect_size: v, n1: total as usize, n2: 0 })
}

/// Fisher's exact test for a 2 × 2 table (`fishertest`), two-sided; effect size is the odds ratio.
pub fn fishertest(a: f64, b: f64, c: f64, d: f64) -> DspResult<TestResult> {
    let (a, b, c, d) = (a.round() as i64, b.round() as i64, c.round() as i64, d.round() as i64);
    if a < 0 || b < 0 || c < 0 || d < 0 {
        return Err(DspError::InvalidArgument("fishertest needs non-negative counts".into()));
    }
    let row1 = a + b;
    let row2 = c + d;
    let col1 = a + c;
    let n = row1 + row2;
    let prob = |x: i64| -> f64 {
        let y = col1 - x;
        if y < 0 || x > row1 || y > row2 {
            return 0.0;
        }
        (ln_binomial(row1 as f64, x as f64) + ln_binomial(row2 as f64, y as f64) - ln_binomial(n as f64, col1 as f64)).exp()
    };
    let observed = prob(a);
    let lo = (col1 - row2).max(0);
    let hi = col1.min(row1);
    let p: f64 = (lo..=hi).map(prob).filter(|p| *p <= observed * (1.0 + 1e-7)).sum();
    let odds = if b > 0 && c > 0 { (a as f64 * d as f64) / (b as f64 * c as f64) } else { f64::INFINITY };
    Ok(TestResult { statistic: a as f64, p_value: p.min(1.0), df: 1.0, effect_size: odds, n1: row1 as usize, n2: row2 as usize })
}

/// One-sample variance test (`vartest`): chi-square test that the variance equals `var0`.
pub fn vartest(x: &[f64], var0: f64) -> DspResult<TestResult> {
    let n = x.len();
    if n < 2 {
        return Err(DspError::TooShort { needed: 2, got: n });
    }
    let df = (n - 1) as f64;
    let s2 = std(x, 1).powi(2);
    let stat = df * s2 / var0;
    let cdf = chi2_cdf(stat, df);
    let p = 2.0 * cdf.min(1.0 - cdf);
    Ok(TestResult { statistic: stat, p_value: p.min(1.0), df, effect_size: s2 / var0, n1: n, n2: 0 })
}

/// Two-sample F test for equal variances (`vartest2`), two-sided.
pub fn vartest2(x: &[f64], y: &[f64]) -> DspResult<TestResult> {
    if x.len() < 2 || y.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len().min(y.len()) });
    }
    let f = std(x, 1).powi(2) / std(y, 1).powi(2);
    let (d1, d2) = ((x.len() - 1) as f64, (y.len() - 1) as f64);
    let cdf = f_cdf(f, d1, d2);
    Ok(TestResult { statistic: f, p_value: (2.0 * cdf.min(1.0 - cdf)).min(1.0), df: d1, effect_size: f, n1: x.len(), n2: y.len() })
}

/// Bartlett's test for equal variances across groups (`vartestn` default).
pub fn bartlett(groups: &[&[f64]]) -> DspResult<TestResult> {
    let k = groups.len();
    if k < 2 || groups.iter().any(|g| g.len() < 2) {
        return Err(DspError::InvalidArgument("bartlett needs at least two groups with two values each".into()));
    }
    let n: f64 = groups.iter().map(|g| g.len() as f64).sum();
    let pooled: f64 = groups.iter().map(|g| (g.len() as f64 - 1.0) * std(g, 1).powi(2)).sum::<f64>() / (n - k as f64);
    let num = (n - k as f64) * pooled.ln() - groups.iter().map(|g| (g.len() as f64 - 1.0) * std(g, 1).powi(2).ln()).sum::<f64>();
    let den = 1.0 + (groups.iter().map(|g| 1.0 / (g.len() as f64 - 1.0)).sum::<f64>() - 1.0 / (n - k as f64)) / (3.0 * (k as f64 - 1.0));
    let stat = num / den;
    let df = (k - 1) as f64;
    Ok(TestResult { statistic: stat, p_value: 1.0 - chi2_cdf(stat, df), df, effect_size: pooled, n1: n as usize, n2: k })
}

/// Levene's test (`vartestn` 'LeveneAbsolute', or Brown–Forsythe with `median_centre`).
pub fn levene(groups: &[&[f64]], median_centre: bool) -> DspResult<TestResult> {
    let k = groups.len();
    if k < 2 || groups.iter().any(|g| g.len() < 2) {
        return Err(DspError::InvalidArgument("levene needs at least two groups with two values each".into()));
    }
    let deviations: Vec<Vec<f64>> = groups
        .iter()
        .map(|g| {
            let centre = if median_centre { crate::stats::median(g) } else { mean(g) };
            g.iter().map(|v| (v - centre).abs()).collect()
        })
        .collect();
    let refs: Vec<&[f64]> = deviations.iter().map(|d| d.as_slice()).collect();
    crate::stats::anova_oneway(&refs)
}

/// Wald–Wolfowitz runs test for randomness above/below the median (`runstest`), normal approximation.
pub fn runstest(x: &[f64]) -> DspResult<TestResult> {
    let n = x.len();
    if n < 10 {
        return Err(DspError::TooShort { needed: 10, got: n });
    }
    let med = crate::stats::median(x);
    let signs: Vec<bool> = x.iter().filter(|v| **v != med).map(|v| *v > med).collect();
    let n1 = signs.iter().filter(|s| **s).count() as f64;
    let n2 = signs.len() as f64 - n1;
    let runs = 1 + signs.windows(2).filter(|w| w[0] != w[1]).count();
    let total = n1 + n2;
    let expected = 2.0 * n1 * n2 / total + 1.0;
    let var = 2.0 * n1 * n2 * (2.0 * n1 * n2 - total) / (total * total * (total - 1.0));
    let z = if var > 0.0 { (runs as f64 - expected) / var.sqrt() } else { 0.0 };
    Ok(TestResult { statistic: runs as f64, p_value: two_sided_normal(z), df: expected, effect_size: z, n1: n1 as usize, n2: n2 as usize })
}

/// z-test of the mean with known standard deviation (`ztest`), two-sided.
pub fn ztest(x: &[f64], mu: f64, sigma: f64) -> DspResult<TestResult> {
    let n = x.len();
    if n < 1 || sigma <= 0.0 {
        return Err(DspError::InvalidArgument("ztest needs data and a positive sigma".into()));
    }
    let z = (mean(x) - mu) / (sigma / (n as f64).sqrt());
    Ok(TestResult { statistic: z, p_value: two_sided_normal(z), df: n as f64, effect_size: (mean(x) - mu) / sigma, n1: n, n2: 0 })
}

/// Two-way ANOVA with replication on a balanced design (`anova2`): `data[a][b]` holds the
/// replicates of cell (level a of factor A, level b of factor B). Returns tests for A, B and A×B.
pub fn anova2(data: &[Vec<Vec<f64>>]) -> DspResult<(TestResult, TestResult, TestResult)> {
    let a = data.len();
    let b = data.first().map(|r| r.len()).unwrap_or(0);
    let reps = data.first().and_then(|r| r.first()).map(|c| c.len()).unwrap_or(0);
    if a < 2 || b < 2 || reps < 1 || data.iter().any(|r| r.len() != b || r.iter().any(|c| c.len() != reps)) {
        return Err(DspError::InvalidArgument("anova2 needs a balanced A × B table of replicate lists".into()));
    }
    let n = (a * b * reps) as f64;
    let grand = data.iter().flatten().flatten().sum::<f64>() / n;
    let cell_mean = |i: usize, j: usize| mean(&data[i][j]);
    let a_mean: Vec<f64> = (0..a).map(|i| (0..b).map(|j| cell_mean(i, j)).sum::<f64>() / b as f64).collect();
    let b_mean: Vec<f64> = (0..b).map(|j| (0..a).map(|i| cell_mean(i, j)).sum::<f64>() / a as f64).collect();
    let ss_a: f64 = a_mean.iter().map(|m| (b * reps) as f64 * (m - grand).powi(2)).sum();
    let ss_b: f64 = b_mean.iter().map(|m| (a * reps) as f64 * (m - grand).powi(2)).sum();
    let mut ss_ab = 0.0;
    let mut ss_e = 0.0;
    for i in 0..a {
        for j in 0..b {
            let cm = cell_mean(i, j);
            ss_ab += reps as f64 * (cm - a_mean[i] - b_mean[j] + grand).powi(2);
            ss_e += data[i][j].iter().map(|v| (v - cm).powi(2)).sum::<f64>();
        }
    }
    let df_a = (a - 1) as f64;
    let df_b = (b - 1) as f64;
    let df_ab = df_a * df_b;
    let df_e = (a * b * (reps - 1)) as f64;
    let ss_total = ss_a + ss_b + ss_ab + ss_e;
    let make = |ss: f64, df: f64| -> TestResult {
        if df_e <= 0.0 {
            return TestResult { statistic: f64::NAN, p_value: f64::NAN, df, effect_size: ss / ss_total, n1: n as usize, n2: 0 };
        }
        let f = (ss / df) / (ss_e / df_e);
        TestResult { statistic: f, p_value: 1.0 - f_cdf(f, df, df_e), df, effect_size: ss / ss_total, n1: n as usize, n2: df_e as usize }
    };
    Ok((make(ss_a, df_a), make(ss_b, df_b), make(ss_ab, df_ab)))
}

/// Friedman test for `k` related samples (`friedman`): `data[block]` has one value per treatment.
pub fn friedman(data: &[Vec<f64>]) -> DspResult<TestResult> {
    let n = data.len();
    let k = data.first().map(|r| r.len()).unwrap_or(0);
    if n < 2 || k < 2 || data.iter().any(|r| r.len() != k) {
        return Err(DspError::InvalidArgument("friedman needs at least two blocks with the same number of treatments".into()));
    }
    let mut rank_sums = vec![0.0; k];
    let mut tie_correction = 0.0;
    for row in data {
        let ranks = rankdata(row);
        for j in 0..k {
            rank_sums[j] += ranks[j];
        }
        let mut sorted = ranks.clone();
        sorted.sort_by(|a, b| a.total_cmp(b));
        let mut i = 0;
        while i < k {
            let mut j = i;
            while j < k && sorted[j] == sorted[i] {
                j += 1;
            }
            let t = (j - i) as f64;
            tie_correction += t * t * t - t;
            i = j;
        }
    }
    let (nf, kf) = (n as f64, k as f64);
    let stat = 12.0 / (nf * kf * (kf + 1.0)) * rank_sums.iter().map(|r| r * r).sum::<f64>() - 3.0 * nf * (kf + 1.0);
    let correction = 1.0 - tie_correction / (nf * (kf * kf * kf - kf));
    let stat = if correction > 0.0 { stat / correction } else { stat };
    let df = kf - 1.0;
    Ok(TestResult { statistic: stat, p_value: 1.0 - chi2_cdf(stat, df), df, effect_size: stat / (nf * (kf - 1.0)), n1: n, n2: k })
}

/// Gauss–Legendre nodes and weights on [-1, 1].
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    for i in 0..n.div_ceil(2) {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let mut p0 = 1.0;
            let mut p1 = x;
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let step = p1 / dp;
            x -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        nodes[i] = -x;
        nodes[n - 1 - i] = x;
        weights[i] = 2.0 / ((1.0 - x * x) * dp * dp);
        weights[n - 1 - i] = weights[i];
    }
    (nodes, weights)
}

/// CDF of the studentized range distribution with `k` groups and `df` error degrees of freedom
/// (numerical double integration, adequate to about 1e-4).
pub fn ptukey(q: f64, k: usize, df: f64) -> f64 {
    if q <= 0.0 || k < 2 {
        return 0.0;
    }
    let kf = k as f64;
    let (zn, zw) = gauss_legendre(48);
    // inner: probability that the range of k standard normals is ≤ w
    let range_cdf = |w: f64| -> f64 {
        let (lo, hi) = (-8.0f64, 8.0f64);
        let mut acc = 0.0;
        for (node, weight) in zn.iter().zip(&zw) {
            let z = 0.5 * (hi - lo) * node + 0.5 * (hi + lo);
            let phi = (-z * z / 2.0).exp() / (2.0 * PI).sqrt();
            acc += weight * phi * (normal_cdf(z + w) - normal_cdf(z)).powf(kf - 1.0);
        }
        (kf * acc * 0.5 * (hi - lo)).min(1.0)
    };
    if df > 5000.0 {
        return range_cdf(q);
    }
    // outer: integrate over s ~ chi_df / sqrt(df): density f(s) = df^(df/2) s^(df-1) exp(-df s²/2) / (Γ(df/2) 2^(df/2-1))
    let ln_c = (df / 2.0) * df.ln() - ln_gamma(df / 2.0) - (df / 2.0 - 1.0) * 2f64.ln();
    let (sn, sw) = gauss_legendre(64);
    let s_max = 1.0 + 8.0 / df.sqrt();
    let (lo, hi) = (0.0f64, s_max.min(6.0));
    let mut acc = 0.0;
    for (node, weight) in sn.iter().zip(&sw) {
        let s = 0.5 * (hi - lo) * node + 0.5 * (hi + lo);
        if s <= 0.0 {
            continue;
        }
        let dens = (ln_c + (df - 1.0) * s.ln() - df * s * s / 2.0).exp();
        acc += weight * dens * range_cdf(q * s);
    }
    (acc * 0.5 * (hi - lo)).clamp(0.0, 1.0)
}

/// Critical value of the studentized range for a two-sided family error rate `alpha`.
pub fn qtukey(alpha: f64, k: usize, df: f64) -> f64 {
    let target = 1.0 - alpha;
    let (mut lo, mut hi) = (0.0, 20.0);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if ptukey(mid, k, df) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// One pairwise comparison from `multcompare`.
#[derive(Debug, Clone, PartialEq)]
pub struct PairwiseComparison {
    pub group_a: usize,
    pub group_b: usize,
    pub difference: f64,
    pub lower: f64,
    pub upper: f64,
    pub p_value: f64,
}

/// Tukey–Kramer honest significant difference after a one-way ANOVA (`multcompare`).
pub fn tukey_hsd(groups: &[&[f64]], alpha: f64) -> DspResult<Vec<PairwiseComparison>> {
    let k = groups.len();
    if k < 2 || groups.iter().any(|g| g.len() < 2) {
        return Err(DspError::InvalidArgument("Tukey HSD needs at least two groups with two values each".into()));
    }
    let n: f64 = groups.iter().map(|g| g.len() as f64).sum();
    let df = n - k as f64;
    let mse: f64 = groups.iter().map(|g| (g.len() as f64 - 1.0) * std(g, 1).powi(2)).sum::<f64>() / df;
    let q_crit = qtukey(alpha, k, df);
    let mut out = Vec::new();
    for i in 0..k {
        for j in i + 1..k {
            let diff = mean(groups[i]) - mean(groups[j]);
            let se = (mse / 2.0 * (1.0 / groups[i].len() as f64 + 1.0 / groups[j].len() as f64)).sqrt();
            let q = diff.abs() / se;
            let p = 1.0 - ptukey(q, k, df);
            out.push(PairwiseComparison {
                group_a: i,
                group_b: j,
                difference: diff,
                lower: diff - q_crit * se,
                upper: diff + q_crit * se,
                p_value: p.clamp(0.0, 1.0),
            });
        }
    }
    Ok(out)
}

/// Effect sizes for two groups: Cohen's d (pooled), Hedges' g, Glass' Δ, Cliff's delta, and the
/// common-language effect size.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct EffectSizes {
    pub cohen_d: f64,
    pub hedges_g: f64,
    pub glass_delta: f64,
    pub cliffs_delta: f64,
    pub common_language: f64,
}

pub fn effect_sizes(x: &[f64], y: &[f64]) -> DspResult<EffectSizes> {
    if x.len() < 2 || y.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len().min(y.len()) });
    }
    let (n1, n2) = (x.len() as f64, y.len() as f64);
    let pooled = (((n1 - 1.0) * std(x, 1).powi(2) + (n2 - 1.0) * std(y, 1).powi(2)) / (n1 + n2 - 2.0)).sqrt();
    let d = (mean(x) - mean(y)) / pooled;
    let g = crate::stats::hedges_g(d, x.len(), y.len());
    let glass = (mean(x) - mean(y)) / std(y, 1);
    // how often a value of x is above or below a value of y, without looking at every pair
    let mut sorted = y.to_vec();
    sorted.sort_unstable_by(f64::total_cmp);
    let above: f64 = x.iter().map(|a| sorted.partition_point(|b| b < a) as f64).sum();
    let below: f64 = x.iter().map(|a| (sorted.len() - sorted.partition_point(|b| b <= a)) as f64).sum();
    let pairs = n1 * n2;
    Ok(EffectSizes {
        cohen_d: d,
        hedges_g: g,
        glass_delta: glass,
        cliffs_delta: (above - below) / pairs,
        common_language: (above + 0.5 * (pairs - above - below)) / pairs,
    })
}

/// η² and ω² for a one-way ANOVA from the group data.
pub fn anova_effect_sizes(groups: &[&[f64]]) -> DspResult<(f64, f64)> {
    let k = groups.len();
    if k < 2 {
        return Err(DspError::InvalidArgument("needs at least two groups".into()));
    }
    let all: Vec<f64> = groups.iter().flat_map(|g| g.iter().copied()).collect();
    let grand = mean(&all);
    let ss_between: f64 = groups.iter().map(|g| g.len() as f64 * (mean(g) - grand).powi(2)).sum();
    let ss_within: f64 = groups
        .iter()
        .map(|g| {
            let m = mean(g);
            g.iter().map(|v| (v - m).powi(2)).sum::<f64>()
        })
        .sum();
    let ss_total = ss_between + ss_within;
    let df_between = (k - 1) as f64;
    let df_within = (all.len() - k) as f64;
    let ms_within = ss_within / df_within.max(1.0);
    let eta2 = ss_between / ss_total;
    let omega2 = ((ss_between - df_between * ms_within) / (ss_total + ms_within)).max(0.0);
    Ok((eta2, omega2))
}

/// Power of a two-sided t-test (`sampsizepwr('t')`): `n` per group, effect size d (in standard
/// deviations). Uses the noncentral-t normal approximation. `paired_or_one_sample` uses d·√n.
pub fn t_test_power(n: usize, d: f64, alpha: f64, one_sample: bool) -> f64 {
    let nf = n as f64;
    let ncp = if one_sample { d.abs() * nf.sqrt() } else { d.abs() * (nf / 2.0).sqrt() };
    let df = if one_sample { nf - 1.0 } else { 2.0 * nf - 2.0 };
    let crit = t_ppf(1.0 - alpha / 2.0, df.max(1.0));
    // approximate noncentral t by a shifted t
    (1.0 - t_cdf(crit - ncp, df.max(1.0))) + t_cdf(-crit - ncp, df.max(1.0))
}

/// Sample size per group that reaches `power` for effect size d (`sampsizepwr`).
pub fn t_test_sample_size(d: f64, alpha: f64, power: f64, one_sample: bool) -> usize {
    // more people never give less power: double until it is enough, then halve the interval
    let enough = |n: usize| t_test_power(n, d, alpha, one_sample) >= power;
    let mut high = 2;
    while !enough(high) {
        if high > 1_000_000_000 {
            return high;
        }
        high *= 2;
    }
    let mut low = high / 2;
    while high - low > 1 && high > 2 {
        let middle = low + (high - low) / 2;
        if enough(middle) {
            high = middle;
        } else {
            low = middle;
        }
    }
    high
}

/// Kendall's tau-b with the normal-approximation p-value (`corr(..., 'Type', 'Kendall')`).
pub fn kendall(x: &[f64], y: &[f64]) -> DspResult<crate::stats::Correlation> {
    let n = x.len().min(y.len());
    if n < 3 {
        return Err(DspError::TooShort { needed: 3, got: n });
    }
    // Knight 1966: sorted by x, the discordant pairs are the exchanges that sorting by y needs
    let mut order: Vec<usize> = (0..n).collect();
    // -0 and 0 are the same number
    let compare = |a: f64, b: f64| a.by_value(&b);
    order.sort_by(|a, b| compare(x[*a], x[*b]).then(compare(y[*a], y[*b])));
    let mut by_x: Vec<f64> = order.iter().map(|i| y[*i]).collect();
    let discordant = exchanges(&mut by_x, &mut vec![0.0; n]);
    let sorted_x: Vec<f64> = order.iter().map(|i| x[*i]).collect();
    let both: Vec<(f64, f64)> = order.iter().map(|i| (x[*i], y[*i])).collect();
    let (ties_x, tx3, txv) = ties(&sorted_x);
    let (ties_y, ty3, tyv) = ties(&by_x);
    let (ties_both, _, _) = ties(&both);
    let nf = n as f64;
    let pairs = nf * (nf - 1.0) / 2.0;
    let surplus = pairs - ties_x - ties_y + ties_both - 2.0 * discordant;
    let tau = surplus / ((pairs - ties_x) * (pairs - ties_y)).sqrt().max(1e-300);
    // the variance of the surplus with ties (Kendall 1970)
    let m = nf * (nf - 1.0);
    let var = (m * (2.0 * nf + 5.0) - txv - tyv) / 18.0 + 2.0 * ties_x * ties_y / m + tx3 * ty3 / (9.0 * m * (nf - 2.0));
    let z = surplus / var.max(1e-300).sqrt();
    Ok(crate::stats::Correlation { r: tau.clamp(-1.0, 1.0), p_value: two_sided_normal(z), n })
}

/// Sort and count how many pairs had to change places.
fn exchanges(v: &mut [f64], spare: &mut [f64]) -> f64 {
    let n = v.len();
    if n < 2 {
        return 0.0;
    }
    let half = n / 2;
    let mut count = {
        let (a, b) = v.split_at_mut(half);
        exchanges(a, &mut spare[..half]) + exchanges(b, &mut spare[half..n])
    };
    let (mut i, mut j) = (0, half);
    for slot in spare.iter_mut().take(n) {
        if i < half && (j >= n || v[i] <= v[j]) {
            *slot = v[i];
            i += 1;
        } else {
            *slot = v[j];
            count += (half - i) as f64;
            j += 1;
        }
    }
    v.copy_from_slice(&spare[..n]);
    count
}

/// Sums over groups of `t` equal neighbours: `t(t-1)/2`, `t(t-1)(t-2)` and `t(t-1)(2t+5)`.
fn ties<T: PartialEq>(sorted: &[T]) -> (f64, f64, f64) {
    sorted
        .chunk_by(|a, b| a == b)
        .map(|group| group.len() as f64)
        .fold((0.0, 0.0, 0.0), |(a, b, c), t| (a + t * (t - 1.0) / 2.0, b + t * (t - 1.0) * (t - 2.0), c + t * (t - 1.0) * (2.0 * t + 5.0)))
}

/// Partial correlation of x and y controlling for the `controls` variables (`partialcorr`).
pub fn partialcorr(x: &[f64], y: &[f64], controls: &[Vec<f64>]) -> DspResult<crate::stats::Correlation> {
    let n = x.len().min(y.len());
    if n < controls.len() + 3 {
        return Err(DspError::TooShort { needed: controls.len() + 3, got: n });
    }
    let residual = |target: &[f64]| -> DspResult<Vec<f64>> {
        let mut columns: Vec<Vec<f64>> = vec![vec![1.0; n]];
        for c in controls {
            columns.push(c[..n].to_vec());
        }
        let design = crate::linalg::Mat::from_columns(&columns);
        let beta = crate::linalg::lstsq(&design, &target[..n])?;
        let fitted = design.mul_vec(&beta);
        Ok((0..n).map(|i| target[i] - fitted[i]).collect())
    };
    let rx = residual(x)?;
    let ry = residual(y)?;
    let c = crate::stats::pearson(&rx, &ry);
    let df = (n - controls.len() - 2) as f64;
    let t = c.r * (df / (1.0 - c.r * c.r).max(1e-300)).sqrt();
    Ok(crate::stats::Correlation { r: c.r, p_value: crate::stats::t_sf2(t, df), n })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::distributions::Rng;

    fn normal_sample(n: usize, seed: u64, mu: f64, sigma: f64) -> Vec<f64> {
        let mut rng = Rng::new(seed);
        Distribution::Normal { mu, sigma }.random(&mut rng, n)
    }

    #[test]
    fn normality_tests_accept_normal_and_reject_uniform() {
        let x = normal_sample(400, 1, 0.0, 1.0);
        assert!(lillietest(&x).unwrap().p_value > 0.05);
        assert!(jbtest(&x).unwrap().p_value > 0.05);
        assert!(adtest(&x).unwrap().p_value > 0.05);
        assert!(kstest(&x, &Distribution::Normal { mu: 0.0, sigma: 1.0 }).unwrap().p_value > 0.05);
        let mut rng = Rng::new(2);
        let u = Distribution::Uniform { a: -2.0, b: 2.0 }.random(&mut rng, 400);
        assert!(lillietest(&u).unwrap().p_value < 0.05);
        assert!(jbtest(&u).unwrap().p_value < 0.05);
        assert!(adtest(&u).unwrap().p_value < 0.05);
        assert!(kstest2(&x, &u).unwrap().p_value < 0.05);
        assert!(kstest2(&x, &normal_sample(400, 5, 0.0, 1.0)).unwrap().p_value > 0.05);
    }

    /// The usual curves for p values are fitted near the limits; far outside they must not turn back.
    #[test]
    fn a_clear_case_stays_clear_in_a_large_sample() {
        for n in [400, 4000, 40_000] {
            let mut rng = Rng::new(n as u64);
            let x = Distribution::Exponential { mu: 2.0 }.random(&mut rng, n);
            for (name, p) in
                [("adtest", adtest(&x).unwrap().p_value), ("lillietest", lillietest(&x).unwrap().p_value), ("jbtest", jbtest(&x).unwrap().p_value)]
            {
                assert!((0.0..1e-6).contains(&p), "{name} with {n}: {p}");
            }
        }
    }

    #[test]
    fn categorical_tests() {
        let t = fishertest(8.0, 2.0, 1.0, 5.0).unwrap();
        assert!((t.p_value - 0.0350).abs() < 0.002, "{}", t.p_value);
        let (_, _, table, chi) = crosstab(&[1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 1.0, 2.0], &[1.0, 1.0, 2.0, 2.0, 2.0, 1.0, 1.0, 2.0]).unwrap();
        assert_eq!(table.len(), 2);
        assert!(chi.p_value > 0.0 && chi.p_value <= 1.0);
        let g = chi2gof(&[18.0, 22.0, 20.0], &[20.0, 20.0, 20.0], 0).unwrap();
        assert!((g.statistic - 0.4).abs() < 1e-12 && g.p_value > 0.5);
        let s = signtest(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0], None, 0.0).unwrap();
        assert!((s.p_value - 2.0 / 1024.0).abs() < 1e-12);
    }

    #[test]
    fn variance_and_misc_tests() {
        let x = normal_sample(100, 3, 0.0, 1.0);
        let y = normal_sample(100, 4, 0.0, 3.0);
        assert!(vartest2(&x, &y).unwrap().p_value < 0.01);
        assert!(bartlett(&[&x, &y]).unwrap().p_value < 0.01);
        assert!(levene(&[&x, &y], true).unwrap().p_value < 0.01);
        assert!(vartest(&x, 1.0).unwrap().p_value > 0.05);
        assert!(ztest(&x, 0.0, 1.0).unwrap().p_value > 0.01);
        assert!(runstest(&x).unwrap().p_value > 0.01);
        let trend: Vec<f64> = (0..50).map(|i| i as f64).collect();
        assert!(runstest(&trend).unwrap().p_value < 0.001);
    }

    #[test]
    fn two_way_anova_and_friedman() {
        // factor A has a strong effect, B none
        let data = vec![vec![vec![1.0, 1.2, 0.9], vec![1.1, 0.8, 1.0]], vec![vec![5.0, 5.2, 4.9], vec![5.1, 4.8, 5.0]]];
        let (a, b, ab) = anova2(&data).unwrap();
        assert!(a.p_value < 1e-6 && b.p_value > 0.3 && ab.p_value > 0.3, "{a:?} {b:?} {ab:?}");
        let blocks = vec![vec![1.0, 2.0, 3.0], vec![1.5, 2.5, 3.5], vec![1.2, 2.2, 3.1], vec![0.9, 2.1, 2.9], vec![1.1, 1.9, 3.2]];
        let f = friedman(&blocks).unwrap();
        assert!((f.statistic - 10.0).abs() < 1e-9 && f.p_value < 0.01, "{f:?}");
    }

    #[test]
    fn tukey_distribution_and_hsd() {
        // known value: P(q ≤ 3.5, k = 3, df = 20) ≈ 0.95 (critical q_{0.05;3,20} = 3.578)
        let p = ptukey(3.578, 3, 20.0);
        assert!((p - 0.95).abs() < 0.01, "ptukey {p}");
        let q = qtukey(0.05, 4, 30.0);
        assert!((q - 3.845).abs() < 0.03, "qtukey {q}");
        let g1 = [1.0, 1.2, 0.8, 1.1, 0.9];
        let g2 = [1.1, 1.3, 0.9, 1.0, 1.2];
        let g3 = [3.0, 3.2, 2.8, 3.1, 2.9];
        let comps = tukey_hsd(&[&g1, &g2, &g3], 0.05).unwrap();
        assert_eq!(comps.len(), 3);
        assert!(comps[0].p_value > 0.05 && comps[1].p_value < 0.001 && comps[2].p_value < 0.001, "{comps:?}");
        assert!(comps[0].lower < 0.0 && comps[0].upper > 0.0);
    }

    #[test]
    fn effect_sizes_power_and_correlations() {
        let x = [2.0, 2.5, 3.0, 3.5, 4.0];
        let y = [1.0, 1.5, 2.0, 2.5, 3.0];
        let e = effect_sizes(&x, &y).unwrap();
        assert!((e.cohen_d - 1.2649).abs() < 1e-3 && e.cliffs_delta > 0.4 && e.common_language > 0.7, "{e:?}");
        let (eta2, omega2) = anova_effect_sizes(&[&x, &y]).unwrap();
        assert!(eta2 > omega2 && eta2 < 1.0);
        let p = t_test_power(64, 0.5, 0.05, false);
        assert!((p - 0.80).abs() < 0.03, "power {p}");
        let n = t_test_sample_size(0.5, 0.05, 0.8, false);
        assert!((60..=66).contains(&n), "n {n}");
        let xs: Vec<f64> = (0..30).map(|i| i as f64).collect();
        let ys: Vec<f64> = xs.iter().map(|v| v * 2.0 + (v * 0.7).sin()).collect();
        let k = kendall(&xs, &ys).unwrap();
        assert!(k.r > 0.9 && k.p_value < 1e-6);
        let z: Vec<f64> = xs.clone();
        let a: Vec<f64> = xs.iter().map(|v| v + 0.1 * (v * 1.3).cos()).collect();
        let b: Vec<f64> = xs.iter().map(|v| v + 0.1 * (v * 2.1).sin()).collect();
        let pc = partialcorr(&a, &b, &[z]).unwrap();
        assert!(pc.r.abs() < 0.5, "partial r {}", pc.r);
        assert!(crate::stats::pearson(&a, &b).r > 0.99);
    }

    #[test]
    fn kendall_with_ties_as_in_scipy() {
        // scipy.stats.kendalltau([12, 2, 1, 12, 2], [1, 4, 7, 1, 0])
        let c = kendall(&[12.0, 2.0, 1.0, 12.0, 2.0], &[1.0, 4.0, 7.0, 1.0, 0.0]).unwrap();
        assert!((c.r + 0.47140452079103173).abs() < 1e-12 && (c.p_value - 0.2827454599327748).abs() < 1e-9, "{c:?}");
        // counting every pair gives the same
        let mut rng = Rng::new(11);
        let x: Vec<f64> = Distribution::Normal { mu: 0.0, sigma: 3.0 }.random(&mut rng, 400).iter().map(|v| v.round()).collect();
        let y: Vec<f64> =
            x.iter().zip(Distribution::Normal { mu: 0.0, sigma: 3.0 }.random(&mut rng, 400)).map(|(a, b)| (0.5 * a + b).round()).collect();
        let (mut surplus, mut free_x, mut free_y) = (0.0, 0.0, 0.0);
        for i in 0..x.len() {
            for j in 0..i {
                let (a, b) = (x[i] - x[j], y[i] - y[j]);
                surplus += (a * b).signum() * f64::from(a * b != 0.0);
                free_x += f64::from(a != 0.0);
                free_y += f64::from(b != 0.0);
            }
        }
        assert!((kendall(&x, &y).unwrap().r - surplus / (free_x * free_y as f64).sqrt()).abs() < 1e-12);
    }

    #[test]
    fn effect_sizes_and_sample_sizes_without_long_searches() {
        let mut rng = Rng::new(5);
        let x: Vec<f64> = Distribution::Normal { mu: 0.4, sigma: 1.0 }.random(&mut rng, 150).iter().map(|v| (4.0 * v).round() / 4.0).collect();
        let y: Vec<f64> = Distribution::Normal { mu: 0.0, sigma: 1.0 }.random(&mut rng, 120).iter().map(|v| (4.0 * v).round() / 4.0).collect();
        let pairs = (x.len() * y.len()) as f64;
        let compare = |f: fn(&f64, &f64) -> bool| x.iter().map(|a| y.iter().filter(|b| f(a, b)).count() as f64).sum::<f64>();
        let e = effect_sizes(&x, &y).unwrap();
        assert!((e.cliffs_delta - (compare(|a, b| a > b) - compare(|a, b| a < b)) / pairs).abs() < 1e-12);
        assert!((e.common_language - (compare(|a, b| a > b) + 0.5 * compare(|a, b| a == b)) / pairs).abs() < 1e-12);
        for d in [2.5, 0.8, 0.5, 0.2, 0.05] {
            let n = t_test_sample_size(d, 0.05, 0.8, false);
            assert!(t_test_power(n, d, 0.05, false) >= 0.8 && (n == 2 || t_test_power(n - 1, d, 0.05, false) < 0.8), "{d}: {n}");
        }
        // about 16 / d^2 per group
        let many = t_test_sample_size(0.001, 0.05, 0.8, false) as f64;
        assert!((many / 15.7e6 - 1.0).abs() < 0.01, "{many}");
    }
}
