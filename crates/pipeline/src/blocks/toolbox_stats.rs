//! Statistics and Machine Learning Toolbox blocks: descriptive extras, normality and group
//! tests, post-hoc comparisons, distribution fitting, resampling, correlation extras,
//! regression (linear, robust, stepwise, ridge, lasso, GLM), mixed models, clustering and
//! classification with cross-validation.

use super::charts::{Chart, range_of};
use super::{in_same_unit, matrix_output, measured, measured_pairs, multi_output, number_list, scalars_output, simple, unit_in};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::ByValue;
use fiduwave_dsp::distributions::{self, Distribution};
use fiduwave_dsp::{cluster, hypothesis, multivariate, regression, stats};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalType, Unit};
use std::borrow::Cow;
use std::collections::BTreeMap;

fn values_of(v: &Value) -> Result<Vec<f64>, String> {
    match v {
        Value::Signal(c) => Ok(c.data.clone()),
        Value::Rr(r) => Ok(r.rr_ms.clone()),
        Value::Waveform { y, .. } => Ok(y.clone()),
        Value::Scalars(m) => Ok(m.values().map(|s| s.value).collect()),
        Value::Multi(chs) => Ok(chs.iter().flat_map(|c| c.data.iter().copied()).collect()),
        other => Err(format!("needs numbers (a signal, RR series, curve or channels), got {}", other.summary())),
    }
}

fn second_values(input: &RunInput, p: &Params) -> Result<Vec<f64>, String> {
    if let Some(v) = input.second {
        return values_of(v);
    }
    let name = p.str_or("other_channel", "");
    if !name.is_empty() {
        return input.recording.channel(name).map(|c| c.data.clone()).ok_or_else(|| format!("channel '{name}' not found"));
    }
    Err("choose a second input (step) or another channel".into())
}

/// Missing values would spread through every sum of a model.
fn complete(c: &Channel) -> Result<&Channel, String> {
    match c.data.iter().filter(|v| !v.is_finite()).count() {
        0 => Ok(c),
        n => Err(format!("'{}' has {}; fill or crop them first", c.name, fiduwave_help::count(n, "missing value"))),
    }
}

/// What a model explains: the signal itself, a curve of values over time, or the first column of a
/// table.
fn response<'a>(input: &'a RunInput) -> Result<Cow<'a, Channel>, String> {
    let from_curve = |name: &str, unit: &Unit, t: &[f64], y: &[f64]| {
        let step = if t.len() > 1 { (t[t.len() - 1] - t[0]) / (t.len() - 1) as f64 } else { 1.0 };
        complete(&Channel::new(name, SignalType::Unknown, unit.clone(), 1.0 / step.max(1e-9), y.to_vec())).cloned().map(Cow::Owned)
    };
    match input.value {
        Value::Multi(columns) => complete(columns.first().ok_or("the table that comes in has no columns")?).map(Cow::Borrowed),
        Value::Waveform { t_s, y, unit, name } => from_curve(name, unit, t_s, y),
        Value::Rr(r) => from_curve("intervals", &Unit::Millisecond, &r.t_s, &r.rr_ms),
        _ => complete(input.signal()?).map(Cow::Borrowed),
    }
}

/// The moments at which the values of `response` were measured.
fn moments(input: &RunInput, ch: &Channel) -> Vec<f64> {
    match input.value {
        Value::Waveform { t_s, .. } => t_s.clone(),
        Value::Rr(r) => r.t_s.clone(),
        _ => (0..ch.len()).map(|i| ch.time_of(i)).collect(),
    }
}

/// A column by its name: from the table that comes in, else a channel of the recording.
fn column<'a>(input: &'a RunInput, name: &str) -> Result<&'a Channel, String> {
    let own = match input.value {
        Value::Multi(columns) => columns.iter().find(|c| c.name == name),
        _ => None,
    };
    complete(own.or_else(|| input.recording.channel(name)).ok_or_else(|| format!("no column or channel is named '{name}'"))?)
}

/// Groups: every channel of a Multi input, otherwise the input and the second input.
fn groups_of(input: &RunInput, p: &Params) -> Result<(Vec<String>, Vec<Vec<f64>>), String> {
    let known = |unit: Unit| (unit != Unit::Au).then_some(unit);
    if let Value::Multi(chs) = input.value {
        if chs.len() >= 2 {
            let groups = chs.iter().map(|c| in_same_unit(c.data.clone(), known(c.unit), known(chs[0].unit))).collect::<Result<_, _>>()?;
            return Ok((chs.iter().map(|c| c.name.clone()).collect(), groups));
        }
    }
    let a = values_of(input.value)?;
    let own = match input.second {
        Some(v) => unit_in(v),
        None => input.recording.channel(p.str_or("other_channel", "")).and_then(|c| known(c.unit)),
    };
    let b = in_same_unit(second_values(input, p)?, own, unit_in(input.value))?;
    Ok((vec!["group A".into(), "group B".into()], vec![a, b]))
}

/// Observations × features from a Matrix (rows) or Multi (channels = features, samples = observations).
fn points_of(v: &Value) -> Result<(Vec<Vec<f64>>, Vec<String>), String> {
    match v {
        Value::Matrix(m) => {
            let names = if m.col_labels.len() == m.cols { m.col_labels.clone() } else { (0..m.cols).map(|j| format!("feature {}", j + 1)).collect() };
            Ok(((0..m.rows).map(|r| m.data[r * m.cols..(r + 1) * m.cols].to_vec()).collect(), names))
        }
        Value::Multi(chs) => {
            let n = chs.iter().map(|c| c.len()).min().unwrap_or(0);
            Ok(((0..n).map(|i| chs.iter().map(|c| c.data[i]).collect()).collect(), chs.iter().map(|c| c.name.clone()).collect()))
        }
        Value::Signal(c) => Ok((c.data.iter().map(|v| vec![*v]).collect(), vec![c.name.clone()])),
        other => Err(format!("needs a feature matrix (rows = observations) or several channels, got {}", other.summary())),
    }
}

fn test_scalars(prefix: &str, r: &stats::TestResult) -> BTreeMap<String, f64> {
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert(format!("{prefix}statistic"), r.statistic);
    m.insert(format!("{prefix}p_value"), r.p_value);
    m.insert(format!("{prefix}df"), r.df);
    m.insert(format!("{prefix}effect_size"), r.effect_size);
    m
}

// ---------------------------------------------------------------------------------------------

fn run_describe_more(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let x = measured(values_of(input.value)?);
    if x.len() < 2 {
        return Err("needs at least two values".into());
    }
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert("moment_3".into(), distributions::moment(&x, 3));
    m.insert("moment_4".into(), distributions::moment(&x, 4));
    m.insert("moment_k".into(), distributions::moment(&x, p.usize_or("moment_order", 2) as u32));
    m.insert("range".into(), stats::max(&x) - stats::min(&x));
    m.insert("geomean".into(), distributions::geomean(&x));
    m.insert("harmmean".into(), distributions::harmmean(&x));
    m.insert("trimmean".into(), distributions::trimmean(&x, p.f64_or("trim_percent", 10.0)));
    m.insert("mode".into(), distributions::mode(&x));
    let bins = match p.str_or("bin_method", "auto") {
        "manual" => p.usize_or("bins", 20).max(1),
        method => distributions::bin_count(&x, method),
    };
    let (edges, counts) = distributions::histcounts(&x, bins, p.str_or("normalization", "count"));
    m.insert("bins".into(), bins as f64);
    let table = distributions::tabulate(&x);
    let mut text = format!(
        "range {:.6}, geometric mean {:.6}, harmonic mean {:.6}, {}% trimmed mean {:.6}, mode {:.6}, {} bins ({})",
        m["range"],
        m["geomean"],
        m["harmmean"],
        p.f64_or("trim_percent", 10.0),
        m["trimmean"],
        m["mode"],
        bins,
        p.str_or("bin_method", "auto")
    );
    if table.len() <= 30 {
        text.push_str("\ntabulate (value, count, %):");
        for (v, c, pct) in &table {
            text.push_str(&format!("\n  {v:.6}  {c}  {pct:.1}%"));
        }
    } else {
        text.push_str(&format!("\n{} distinct values (tabulate omitted)", table.len()));
    }
    let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(
        Value::Waveform { t_s: centres, y: counts, unit: Unit::Au, name: format!("histcounts ({})", p.str_or("normalization", "count")) },
        facts,
    );
    for (k, v) in &m {
        out.scalars.insert(k.clone(), Scalar::new(*v, "", format!("stats.describe_more.out.{k}")));
    }
    Ok(out.with_text(text))
}

fn run_normality_more(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let x = measured(values_of(input.value)?);
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut lines = Vec::new();
    let reference = match p.str_or("reference", "fitted") {
        "given" => Distribution::Normal { mu: p.f64_or("mu", 0.0), sigma: p.f64_or("sigma", 1.0).max(1e-12) },
        _ => Distribution::Normal { mu: stats::mean(&x), sigma: stats::std(&x, 1) },
    };
    if let Ok(r) = hypothesis::kstest(&x, &reference) {
        m.extend(test_scalars("ks_", &r));
        lines.push(format!("Kolmogorov–Smirnov D = {:.4}, p = {:.4}", r.statistic, r.p_value));
    }
    if let Ok(r) = hypothesis::lillietest(&x) {
        m.extend(test_scalars("lilliefors_", &r));
        lines.push(format!("Lilliefors D = {:.4}, p = {:.4}", r.statistic, r.p_value));
    }
    if let Ok(r) = hypothesis::jbtest(&x) {
        m.extend(test_scalars("jarque_bera_", &r));
        lines.push(format!("Jarque–Bera JB = {:.4}, p = {:.4}", r.statistic, r.p_value));
    }
    if let Ok(r) = hypothesis::adtest(&x) {
        m.extend(test_scalars("anderson_darling_", &r));
        lines.push(format!("Anderson–Darling A*² = {:.4}, p = {:.4}", r.statistic, r.p_value));
    }
    let family = p.str_or("chi2_family", "normal");
    if let Ok(d) = Distribution::fit(family, &x) {
        let bins = distributions::bin_count(&x, "sturges").max(4);
        let (edges, counts) = stats::histogram(&x, bins, None);
        let expected = hypothesis::expected_counts(&edges, &d, x.len());
        let observed: Vec<f64> = counts.iter().map(|c| *c as f64).collect();
        if let Ok(r) = hypothesis::chi2gof(&observed, &expected, d.n_parameters()) {
            m.extend(test_scalars("chi2gof_", &r));
            lines.push(format!("χ² goodness of fit to a fitted {family}: χ² = {:.4} (df {}), p = {:.4}", r.statistic, r.df, r.p_value));
        }
    }
    let o = scalars_output(input, "stats.normality_more", "", &m);
    Ok(o.with_text(lines.join("\n")))
}

fn run_compare_more(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let test = p.str_or("test", "signtest");
    let (names, mut groups) = groups_of(input, p)?;
    if matches!(test, "signtest" | "friedman" | "anova2") {
        // these compare what belongs together: a row that misses one value is left out
        let rows = groups.iter().map(|g| g.len()).min().unwrap_or(0);
        let whole: Vec<usize> = (0..rows).filter(|i| groups.iter().all(|g| !g[*i].is_nan())).collect();
        groups = groups.iter().map(|g| whole.iter().map(|i| g[*i]).collect()).collect();
    } else {
        groups = groups.into_iter().map(measured).collect();
    }
    let refs: Vec<&[f64]> = groups.iter().map(|g| g.as_slice()).collect();
    let (a, b) = (&groups[0], &groups[1]);
    let r = match test {
        "signtest" => hypothesis::signtest(a, Some(b), 0.0),
        "signtest_median" => hypothesis::signtest(a, None, p.f64_or("mu", 0.0)),
        "kstest2" => hypothesis::kstest2(a, b),
        "vartest" => hypothesis::vartest(a, p.f64_or("variance", 1.0).max(1e-300)),
        "vartest2" => hypothesis::vartest2(a, b),
        "bartlett" => hypothesis::bartlett(&refs),
        "levene" => hypothesis::levene(&refs, false),
        "brown_forsythe" => hypothesis::levene(&refs, true),
        "runstest" => hypothesis::runstest(a),
        "ztest" => hypothesis::ztest(a, p.f64_or("mu", 0.0), p.f64_or("sigma", 1.0).max(1e-12)),
        "friedman" => {
            let n = groups.iter().map(|g| g.len()).min().unwrap_or(0);
            let blocks: Vec<Vec<f64>> = (0..n).map(|i| groups.iter().map(|g| g[i]).collect()).collect();
            hypothesis::friedman(&blocks)
        }
        "anova2" => {
            // channel names "A<i>-B<j>" (or "<a>_<b>") define the two factors
            let mut a_levels: Vec<String> = Vec::new();
            let mut b_levels: Vec<String> = Vec::new();
            let mut cells: BTreeMap<(String, String), Vec<f64>> = BTreeMap::new();
            for (name, g) in names.iter().zip(&groups) {
                let (la, lb) = name.split_once(['-', '_', '/', ':']).ok_or("anova2 needs channel names like 'A1-B1', 'A1-B2', … (factor A, factor B)")?;
                if !a_levels.contains(&la.to_string()) {
                    a_levels.push(la.to_string());
                }
                if !b_levels.contains(&lb.to_string()) {
                    b_levels.push(lb.to_string());
                }
                cells.insert((la.to_string(), lb.to_string()), g.clone());
            }
            let reps = cells.values().map(|v| v.len()).min().unwrap_or(0);
            let data: Vec<Vec<Vec<f64>>> = a_levels.iter().map(|la| b_levels.iter().map(|lb| cells.get(&(la.clone(), lb.clone())).map(|v| v[..reps].to_vec()).unwrap_or_default()).collect()).collect();
            let (ra, rb, rab) = hypothesis::anova2(&data).map_err(|e| e.to_string())?;
            let mut m = test_scalars("factor_a_", &ra);
            m.extend(test_scalars("factor_b_", &rb));
            m.extend(test_scalars("interaction_", &rab));
            let o = scalars_output(input, "stats.compare_more", "", &m);
            return Ok(o.with_text(format!("two-way ANOVA ({} × {} levels, {reps} replicates): factor A F = {:.3} p = {:.4}; factor B F = {:.3} p = {:.4}; interaction F = {:.3} p = {:.4}", a_levels.len(), b_levels.len(), ra.statistic, ra.p_value, rb.statistic, rb.p_value, rab.statistic, rab.p_value)));
        }
        _ => return Err(format!("unknown test '{test}'")),
    }
    .map_err(|e| e.to_string())?;
    let mut m = test_scalars("", &r);
    m.insert("n1".into(), r.n1 as f64);
    m.insert("n2".into(), r.n2 as f64);
    if let Ok(e) = hypothesis::effect_sizes(a, b) {
        m.insert("cohen_d".into(), e.cohen_d);
        m.insert("hedges_g".into(), e.hedges_g);
        m.insert("glass_delta".into(), e.glass_delta);
        m.insert("cliffs_delta".into(), e.cliffs_delta);
        m.insert("common_language".into(), e.common_language);
        m.insert("power_at_n".into(), hypothesis::t_test_power(a.len().min(b.len()), e.cohen_d, 0.05, false));
        m.insert("n_for_80_power".into(), hypothesis::t_test_sample_size(e.cohen_d.abs().max(1e-3), 0.05, 0.8, false) as f64);
    }
    if groups.len() > 2 {
        if let Ok((eta2, omega2)) = hypothesis::anova_effect_sizes(&refs) {
            m.insert("eta_squared".into(), eta2);
            m.insert("omega_squared".into(), omega2);
        }
    }
    let o = scalars_output(input, "stats.compare_more", "", &m);
    Ok(o.with_text(format!(
        "{test}: statistic = {:.4}, p = {:.4}, effect size = {:.3} (groups: {})",
        r.statistic,
        r.p_value,
        r.effect_size,
        names.join(", ")
    )))
}

fn run_posthoc(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (names, groups) = groups_of(input, p)?;
    let refs: Vec<&[f64]> = groups.iter().map(|g| g.as_slice()).collect();
    let alpha = p.f64_or("alpha", 0.05);
    let comps = hypothesis::tukey_hsd(&refs, alpha).map_err(|e| e.to_string())?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut lines = vec![format!("Tukey–Kramer HSD, family error rate {alpha}:")];
    let mut rows = Vec::new();
    for c in &comps {
        let key = format!("p_{}_vs_{}", c.group_a + 1, c.group_b + 1);
        m.insert(key, c.p_value);
        m.insert(format!("diff_{}_vs_{}", c.group_a + 1, c.group_b + 1), c.difference);
        lines.push(format!(
            "  {} − {}: {:.4} [{:.4}, {:.4}] p = {:.4}{}",
            names[c.group_a],
            names[c.group_b],
            c.difference,
            c.lower,
            c.upper,
            c.p_value,
            if c.p_value < alpha { " *" } else { "" }
        ));
        rows.push(vec![c.group_a as f64 + 1.0, c.group_b as f64 + 1.0, c.difference, c.lower, c.upper, c.p_value]);
    }
    m.insert("n_significant".into(), comps.iter().filter(|c| c.p_value < alpha).count() as f64);
    let mut table = Matrix::from_rows(MatrixKind::Table, rows);
    table.col_labels = vec!["group a".into(), "group b".into(), "difference".into(), "lower".into(), "upper".into(), "p".into()];
    let mut out = matrix_output(input, table);
    for (k, v) in &m {
        out.scalars.insert(
            k.clone(),
            Scalar::new(
                *v,
                "",
                if k == "n_significant" {
                    "stats.posthoc.out.n_significant".to_string()
                } else if k.starts_with("p_") {
                    "stats.posthoc.out.p_pair".to_string()
                } else {
                    "stats.posthoc.out.diff_pair".to_string()
                },
            ),
        );
    }
    Ok(out.with_text(lines.join("\n")))
}

fn run_distribution(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let x = measured(values_of(input.value)?);
    let family = p.str_or("family", "best");
    let fitted: Vec<(String, Distribution, f64, f64)> = if family == "best" {
        let mut v = Vec::new();
        for f in distributions::FAMILIES {
            if matches!(f, "poisson" | "binomial") {
                continue;
            }
            if let Ok(d) = Distribution::fit(f, &x) {
                let (aic, bic) = d.information_criteria(&x);
                if aic.is_finite() {
                    v.push((f.to_string(), d, aic, bic));
                }
            }
        }
        v.sort_by(|a, b| a.2.by_value(&b.2));
        v
    } else {
        let d = Distribution::fit(family, &x).map_err(|e| e.to_string())?;
        let (aic, bic) = d.information_criteria(&x);
        vec![(family.to_string(), d, aic, bic)]
    };
    let (name, d, aic, bic) = fitted.first().cloned().ok_or("no distribution could be fitted to these values")?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    for (k, v) in d.parameters() {
        m.insert(k.to_string(), v);
    }
    m.insert("log_likelihood".into(), d.log_likelihood(&x));
    m.insert("aic".into(), aic);
    m.insert("bic".into(), bic);
    m.insert("mean".into(), d.mean());
    m.insert("variance".into(), d.variance());
    let probs = number_list(p, "probabilities");
    for pr in &probs {
        m.insert(format!("icdf_{}", fiduwave_help::fmt_num(*pr).replace('.', "_")), d.icdf(*pr));
    }
    let (dens, bw) = distributions::ksdensity(&x, &[], None).map_err(|e| e.to_string())?;
    let _ = dens;
    m.insert("kernel_bandwidth".into(), bw);
    let grid = distributions::density_grid(&x, bw, p.usize_or("points", 200));
    let curve = p.str_or("curve", "pdf");
    let y: Vec<f64> = match curve {
        "cdf" => grid.iter().map(|v| d.cdf(*v)).collect(),
        "ksdensity" => distributions::ksdensity(&x, &grid, Some(p.f64_or("bandwidth", bw))).map(|(v, _)| v).unwrap_or_default(),
        "qq" => {
            let (theory, sorted) = distributions::qq_points(&x, &d);
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            let (a, b) = range_of(&sorted);
            let chart = Chart::new(&format!("Quantiles of the data against the {name} distribution"), &format!("expected ({name})"), "observed")
                .data("values", &theory, &sorted)
                .dashed("perfect fit", &[a, b], &[a, b]);
            let mut out = StepOutput::new(Value::Waveform { t_s: theory, y: sorted, unit: Unit::Au, name: format!("Q–Q against {name}") }, facts);
            chart.draw(&mut out);
            for (k, v) in &m {
                out.scalars
                    .insert(k.clone(), Scalar::new(*v, "", format!("stats.distribution.out.{}", if k.starts_with("icdf_") { "icdf" } else { k })));
            }
            return Ok(out.with_text(format!("quantile–quantile points of the data against the fitted {name} (a straight line means a good fit)")));
        }
        "random" => {
            // random draws from the fitted distribution (MATLAB random), as an index → value series
            let n = p.usize_or("points", 200).max(1);
            let mut rng = distributions::Rng::new(p.usize_or("seed", 1) as u64);
            let draws = d.random(&mut rng, n);
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            let mut out = StepOutput::new(
                Value::Waveform { t_s: (0..n).map(|i| i as f64).collect(), y: draws, unit: Unit::Au, name: format!("{n} random draws from {name}") },
                facts,
            );
            for (k, v) in &m {
                out.scalars
                    .insert(k.clone(), Scalar::new(*v, "", format!("stats.distribution.out.{}", if k.starts_with("icdf_") { "icdf" } else { k })));
            }
            return Ok(out.with_text(format!("{n} pseudo-random values drawn from the fitted {name} (seed {})", p.usize_or("seed", 1))));
        }
        _ => grid.iter().map(|v| d.pdf(*v)).collect(),
    };
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let chart = if curve == "cdf" {
        let mut sorted = x.clone();
        sorted.sort_by(f64::total_cmp);
        let share: Vec<f64> = (1..=sorted.len()).map(|k| k as f64 / sorted.len() as f64).collect();
        Chart::new(&format!("Cumulative distribution: data and {name}"), "value", "share below").data("data", &sorted, &share).line(&name, &grid, &y)
    } else {
        let shown = if curve == "ksdensity" { "kernel estimate" } else { &name };
        Chart::new(&format!("Density: data and {shown}"), "value", "density").density("data", &x).line(shown, &grid, &y)
    };
    let mut out = StepOutput::new(Value::Waveform { t_s: grid, y, unit: Unit::Au, name: format!("{curve} of {name}") }, facts);
    chart.draw(&mut out);
    for (k, v) in &m {
        out.scalars.insert(k.clone(), Scalar::new(*v, "", format!("stats.distribution.out.{}", if k.starts_with("icdf_") { "icdf" } else { k })));
    }
    let mut text = format!(
        "fitted {name}: {}; log-likelihood {:.3}, AIC {aic:.2}, BIC {bic:.2}",
        d.parameters().iter().map(|(k, v)| format!("{k} = {v:.5}")).collect::<Vec<_>>().join(", "),
        m["log_likelihood"]
    );
    if fitted.len() > 1 {
        text.push_str("\nranking by AIC: ");
        text.push_str(&fitted.iter().take(6).map(|(n, _, a, _)| format!("{n} ({a:.1})")).collect::<Vec<_>>().join(", "));
    }
    if !probs.is_empty() {
        text.push_str(&format!("\nquantiles: {}", probs.iter().map(|pr| format!("p={pr} → {:.5}", d.icdf(*pr))).collect::<Vec<_>>().join(", ")));
    }
    Ok(out.with_text(text))
}

fn statistic_fn(name: &str) -> Box<dyn Fn(&[f64]) -> f64 + Sync> {
    match name {
        "median" => Box::new(stats::median),
        "std" => Box::new(|v: &[f64]| stats::std(v, 1)),
        "rms" => Box::new(stats::rms),
        "skewness" => Box::new(stats::skewness),
        "kurtosis" => Box::new(stats::kurtosis),
        "trimmean" => Box::new(|v: &[f64]| distributions::trimmean(v, 10.0)),
        "iqr" => Box::new(stats::iqr),
        "mad" => Box::new(stats::mad),
        _ => Box::new(stats::mean),
    }
}

fn run_resample(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let x = measured(values_of(input.value)?);
    let stat_name = p.str_or("statistic", "mean");
    let f = statistic_fn(stat_name);
    let n_boot = p.usize_or("n_boot", 1000).max(10);
    let alpha = 1.0 - p.f64_or("confidence", 0.95).clamp(0.5, 0.9999);
    let (samples, (lo, hi)) = distributions::bootstrap(&x, n_boot, p.usize_or("seed", 1) as u64, alpha, &*f).map_err(|e| e.to_string())?;
    let (bias, se, _) = hypothesis_jackknife(&x, &*f)?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert("estimate".into(), f(&x));
    m.insert("bootstrap_mean".into(), stats::mean(&samples));
    m.insert("bootstrap_se".into(), stats::std(&samples, 1));
    m.insert("ci_low".into(), lo);
    m.insert("ci_high".into(), hi);
    m.insert("jackknife_bias".into(), bias);
    m.insert("jackknife_se".into(), se);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let (edges, counts) = distributions::histcounts(&samples, distributions::bin_count(&samples, "auto"), "pdf");
    let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let mut out = StepOutput::new(
        Value::Waveform { t_s: centres, y: counts, unit: Unit::Au, name: format!("bootstrap distribution of the {stat_name}") },
        facts,
    );
    for (k, v) in &m {
        out.scalars.insert(k.clone(), Scalar::new(*v, "", format!("stats.resample.out.{k}")));
    }
    Ok(out.with_text(format!("{stat_name} = {:.6}; {n_boot} bootstrap resamples: SE {:.6}, {:.0}% percentile interval [{lo:.6}, {hi:.6}]; jackknife bias {bias:.3e}, SE {se:.6}", m["estimate"], m["bootstrap_se"], 100.0 * (1.0 - alpha))))
}

fn hypothesis_jackknife(x: &[f64], f: &(dyn Fn(&[f64]) -> f64 + Sync)) -> Result<(f64, f64, Vec<f64>), String> {
    distributions::jackknife(x, f).map_err(|e| e.to_string())
}

fn run_correlation_more(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let method = p.str_or("method", "kendall");
    if method == "canoncorr" {
        let (xs, _) = points_of(input.value)?;
        let second = input.second.ok_or("canoncorr needs a second input with the other set of channels")?;
        let (ys, _) = points_of(second)?;
        let n = xs.len().min(ys.len());
        let px = xs.first().map(|r| r.len()).unwrap_or(0);
        let py = ys.first().map(|r| r.len()).unwrap_or(0);
        let x_cols: Vec<Vec<f64>> = (0..px).map(|j| (0..n).map(|i| xs[i][j]).collect()).collect();
        let y_cols: Vec<Vec<f64>> = (0..py).map(|j| (0..n).map(|i| ys[i][j]).collect()).collect();
        let (rho, _, _) = regression::canoncorr(&x_cols, &y_cols).map_err(|e| e.to_string())?;
        let mut m: BTreeMap<String, f64> = BTreeMap::new();
        for (i, r) in rho.iter().enumerate() {
            m.insert(format!("canonical_correlation_{}", i + 1), *r);
        }
        return Ok(scalars_output(input, "stats.correlation_more", "", &m)
            .with_text(format!("canonical correlations: {}", rho.iter().map(|r| format!("{r:.4}")).collect::<Vec<_>>().join(", "))));
    }
    let (a, b) = (values_of(input.value)?, second_values(input, p)?);
    let (a, b) = if method == "partialcorr" { (a, b) } else { measured_pairs(&a, &b) };
    let n = a.len().min(b.len());
    if a[..n].iter().chain(&b[..n]).any(|v| v.is_nan()) {
        return Err("values are missing; fill or crop them first, because every one has to stay beside those of the control channels".into());
    }
    let r = match method {
        "partialcorr" => {
            let names: Vec<&str> = p.str_or("control_channels", "").split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).collect();
            let controls: Vec<Vec<f64>> = names
                .iter()
                .map(|name| {
                    input
                        .recording
                        .channel(name)
                        .map(|c| c.data[..n.min(c.len())].to_vec())
                        .ok_or_else(|| format!("control channel '{name}' not found"))
                })
                .collect::<Result<_, _>>()?;
            if controls.is_empty() {
                return Err("list the control channels (comma separated) for a partial correlation".into());
            }
            hypothesis::partialcorr(&a[..n], &b[..n], &controls)
        }
        _ => hypothesis::kendall(&a[..n], &b[..n]),
    }
    .map_err(|e| e.to_string())?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert("r".into(), r.r);
    m.insert("p_value".into(), r.p_value);
    m.insert("n".into(), r.n as f64);
    Ok(scalars_output(input, "stats.correlation_more", "", &m).with_text(format!("{method}: r = {:.4}, p = {:.4}, n = {}", r.r, r.p_value, r.n)))
}

fn predictors_of(input: &RunInput, p: &Params, n: usize) -> Result<(Vec<Vec<f64>>, Vec<String>), String> {
    let ch = response(input)?;
    let spec = p.str_or("predictors", "time");
    let mut cols = Vec::new();
    let mut names = Vec::new();
    for token in spec.split(',').map(|s| s.trim()).filter(|s| !s.is_empty()) {
        if token == "time" {
            cols.push(moments(input, &ch)[..n].to_vec());
            names.push("time".to_string());
        } else if token == "second" {
            let v = second_values(input, p)?;
            if v.len() < n {
                return Err("the second input is shorter than the response".into());
            }
            cols.push(v[..n].to_vec());
            names.push("second input".into());
        } else {
            let c = column(input, token)?;
            if c.len() < n {
                return Err(format!("'{token}' is shorter than the response"));
            }
            cols.push(c.data[..n].to_vec());
            names.push(token.to_string());
        }
    }
    if cols.is_empty() {
        return Err("name at least one predictor: 'time', 'second' or channel names".into());
    }
    Ok((cols, names))
}

fn run_regression(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = response(input)?;
    let n = ch.len();
    let y = &ch.data;
    let model = p.str_or("model", "linear");
    let (cols, names) = predictors_of(input, p, n)?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut lines = Vec::new();
    let fitted: Vec<f64>;
    match model {
        "logistic" | "poisson" => {
            let fam = if model == "logistic" { regression::GlmFamily::Logistic } else { regression::GlmFamily::Poisson };
            let g = regression::glmfit(&cols, y, fam).map_err(|e| e.to_string())?;
            lines.push(format!("GLM ({model}), {} iterations, converged {}", g.iterations, g.converged));
            lines.push("  term            coef        SE        z        p".into());
            for (i, c) in g.coefficients.iter().enumerate() {
                let term = if i == 0 { "intercept".to_string() } else { names[i - 1].clone() };
                lines.push(format!("  {term:<14} {c:>10.5} {:>9.5} {:>8.3} {:>8.4}", g.standard_errors[i], g.z_values[i], g.p_values[i]));
                m.insert(format!("coef_{i}"), *c);
                m.insert(format!("p_{i}"), g.p_values[i]);
            }
            m.insert("deviance".into(), g.deviance);
            m.insert("null_deviance".into(), g.null_deviance);
            m.insert("aic".into(), g.aic);
            m.insert("log_likelihood".into(), g.log_likelihood);
            lines.push(format!("  deviance {:.4} (null {:.4}), AIC {:.2}", g.deviance, g.null_deviance, g.aic));
            fitted = g.fitted;
        }
        "ridge" | "lasso" => {
            let lambda = p.f64_or("lambda", 1.0);
            let coef = if model == "ridge" {
                regression::ridge(&cols, y, lambda).map_err(|e| e.to_string())?
            } else {
                regression::lasso(&cols, y, lambda, 2000).map_err(|e| e.to_string())?.0
            };
            lines.push(format!("{model} with λ = {lambda}"));
            for (i, c) in coef.iter().enumerate() {
                let term = if i == 0 { "intercept".to_string() } else { names[i - 1].clone() };
                lines.push(format!("  {term:<14} {c:>10.5}"));
                m.insert(format!("coef_{i}"), *c);
            }
            fitted = (0..n).map(|i| coef[0] + cols.iter().enumerate().map(|(j, c)| coef[j + 1] * c[i]).sum::<f64>()).collect();
            let sse: f64 = y.iter().zip(&fitted).map(|(a, b)| (a - b).powi(2)).sum();
            let ym = stats::mean(y);
            let sst: f64 = y.iter().map(|v| (v - ym).powi(2)).sum();
            m.insert("r_squared".into(), 1.0 - sse / sst.max(1e-300));
            m.insert("nonzero".into(), coef.iter().skip(1).filter(|c| **c != 0.0).count() as f64);
        }
        _ => {
            let lm = match model {
                "robust" => regression::robustfit(&cols, y, true, p.f64_or("tuning", 4.685)).map_err(|e| e.to_string())?.0,
                "stepwise" => {
                    let (sel, lm) =
                        regression::stepwise(&cols, y, p.f64_or("p_enter", 0.05), p.f64_or("p_remove", 0.10)).map_err(|e| e.to_string())?;
                    lines.push(format!(
                        "stepwise selection kept: {}",
                        if sel.is_empty() { "none".to_string() } else { sel.iter().map(|&i| names[i].clone()).collect::<Vec<_>>().join(", ") }
                    ));
                    lm
                }
                "polynomial" => {
                    let degree = p.usize_or("degree", 2).clamp(1, 12);
                    regression::polyfit_stats(&cols[0], y, degree).map_err(|e| e.to_string())?
                }
                _ => regression::fit_linear(&cols, y, true, None).map_err(|e| e.to_string())?,
            };
            lines.push(format!(
                "{model} regression: R² = {:.4} (adjusted {:.4}), RMSE = {:.5}, F = {:.3} (p = {:.4}), AIC {:.2}, BIC {:.2}",
                lm.r_squared, lm.adjusted_r_squared, lm.rmse, lm.f_statistic, lm.f_p_value, lm.aic, lm.bic
            ));
            lines.push("  term            coef        SE        t        p      95% CI".into());
            for (i, c) in lm.coefficients.iter().enumerate() {
                let term = if i == 0 {
                    "intercept".to_string()
                } else if model == "polynomial" {
                    format!("{}^{i}", names[0])
                } else {
                    names.get(i - 1).cloned().unwrap_or_else(|| format!("x{i}"))
                };
                lines.push(format!(
                    "  {term:<14} {c:>10.5} {:>9.5} {:>8.3} {:>8.4}   [{:.5}, {:.5}]",
                    lm.standard_errors[i], lm.t_values[i], lm.p_values[i], lm.confidence_intervals[i].0, lm.confidence_intervals[i].1
                ));
                m.insert(format!("coef_{i}"), *c);
                m.insert(format!("p_{i}"), lm.p_values[i]);
                m.insert(format!("se_{i}"), lm.standard_errors[i]);
            }
            m.insert("r_squared".into(), lm.r_squared);
            m.insert("adjusted_r_squared".into(), lm.adjusted_r_squared);
            m.insert("rmse".into(), lm.rmse);
            m.insert("f_p_value".into(), lm.f_p_value);
            m.insert("aic".into(), lm.aic);
            m.insert("bic".into(), lm.bic);
            fitted = lm.fitted;
        }
    }
    let residual: Vec<f64> = y.iter().zip(&fitted).map(|(a, b)| a - b).collect();
    let chans = vec![
        Channel::new(format!("{} fitted ({model})", ch.name), ch.signal_type, ch.unit, ch.fs, fitted),
        Channel::new(format!("{} residual", ch.name), ch.signal_type, ch.unit, ch.fs, residual),
    ];
    let (fit, left) = (chans[0].data.clone(), chans[1].data.clone());
    let mut out = multi_output(input, chans);
    if cols.len() == 1 {
        // one predictor: the values against it, with the fit on top
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|a, b| cols[0][*a].total_cmp(&cols[0][*b]));
        let sorted = |v: &[f64]| order.iter().map(|i| v[*i]).collect::<Vec<_>>();
        Chart::new(&format!("{model} regression"), &names[0], &ch.name)
            .panel(1, 2, 1)
            .data("data", &cols[0], y)
            .line("fit", &sorted(&cols[0]), &sorted(&fit))
            .draw(&mut out);
    } else {
        Chart::new(&format!("{model} regression: a perfect model puts every point on the line"), "predicted", &ch.name)
            .panel(1, 2, 1)
            .data("", &fit, y)
            .dashed(
                "equal",
                &{
                    let (a, b) = range_of(&fit);
                    [a, b]
                },
                &{
                    let (a, b) = range_of(&fit);
                    [a, b]
                },
            )
            .draw(&mut out);
    }
    Chart::new("What the model leaves over", "predicted", "residual").panel(1, 2, 2).data("", &fit, &left).across(0.0, "").draw(&mut out);
    for (k, v) in &m {
        let help = if k.starts_with("coef_") {
            "stats.regression.out.coef"
        } else if k.starts_with("p_") {
            "stats.regression.out.p"
        } else if k.starts_with("se_") {
            "stats.regression.out.se"
        } else {
            k.as_str()
        };
        out.scalars.insert(k.clone(), Scalar::new(*v, "", if help == k { format!("stats.regression.out.{k}") } else { help.to_string() }));
    }
    Ok(out.with_text(lines.join("\n")))
}

fn run_mixed_model(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = response(input)?;
    let n = ch.len();
    let (cols, names) = predictors_of(input, p, n)?;
    let group_name = p.str_or("group_channel", "");
    if group_name.is_empty() {
        return Err("set 'group_channel' to the column or channel that holds the group of every value (for example the number of the subject)".into());
    }
    let group_ch = column(input, group_name)?;
    if group_ch.len() < n {
        return Err(format!("'{group_name}' is shorter than the response"));
    }
    let groups: Vec<String> = group_ch.data.iter().take(n).map(|v| format!("{}", v.round() as i64)).collect();
    let mm = regression::mixed_random_intercept(&cols, &ch.data, &groups).map_err(|e| e.to_string())?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut lines = vec![format!(
        "linear mixed model: {} ~ {} + (1 | {group_name}), {} groups, ML with {} EM iterations",
        ch.name,
        names.join(" + "),
        mm.group_names.len(),
        mm.iterations
    )];
    lines.push("  fixed effect     estimate     SE        p".into());
    for (i, b) in mm.fixed_effects.iter().enumerate() {
        let term = if i == 0 { "intercept".to_string() } else { names[i - 1].clone() };
        lines.push(format!("  {term:<14} {b:>10.5} {:>9.5} {:>8.4}", mm.fixed_standard_errors[i], mm.fixed_p_values[i]));
        m.insert(format!("coef_{i}"), *b);
        m.insert(format!("p_{i}"), mm.fixed_p_values[i]);
    }
    m.insert("sigma_group".into(), mm.sigma_group);
    m.insert("sigma_residual".into(), mm.sigma_residual);
    m.insert("icc".into(), mm.intraclass_correlation);
    m.insert("log_likelihood".into(), mm.log_likelihood);
    lines.push(format!(
        "  random intercept SD {:.5}, residual SD {:.5}, ICC {:.3}, log-likelihood {:.3}",
        mm.sigma_group, mm.sigma_residual, mm.intraclass_correlation, mm.log_likelihood
    ));
    lines.push(format!(
        "  group intercepts: {}",
        mm.group_names.iter().zip(&mm.random_intercepts).map(|(g, b)| format!("{g}: {b:+.4}")).collect::<Vec<_>>().join(", ")
    ));
    let o = scalars_output(input, "stats.mixed_model", "", &m);
    Ok(o.with_text(lines.join("\n")))
}

fn run_cluster(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (points, names) = points_of(input.value)?;
    if points.len() < 3 {
        return Err("needs at least three observations".into());
    }
    let method = p.str_or("method", "kmeans");
    let k = p.usize_or("k", 3).max(1);
    let seed = p.usize_or("seed", 1) as u64;
    let limit = match method {
        "linkage" | "mds" => 3000,
        "kmedoids" => 5000,
        _ => 200_000,
    };
    if points.len() > limit {
        return Err(format!(
            "{method} on {} observations would take too long (limit {limit}); segment or summarise the data first (for example with 'math.segment' or a feature block)",
            points.len()
        ));
    }
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut text;
    let labels: Vec<usize> = match method {
        "kmedoids" => {
            let (labels, medoids, cost) = cluster::kmedoids(&points, k, 50, seed).map_err(|e| e.to_string())?;
            m.insert("cost".into(), cost);
            text = format!(
                "k-medoids with k = {k}: medoids at observations {:?}, total cost {cost:.4}",
                medoids.iter().map(|i| i + 1).collect::<Vec<_>>()
            );
            labels
        }
        "linkage" => {
            let link = cluster::Linkage::parse(p.str_or("linkage", "ward")).ok_or("unknown linkage")?;
            let merges = cluster::linkage(&points, link).map_err(|e| e.to_string())?;
            let coph = cluster::cophenetic_correlation(&points, &merges);
            m.insert("cophenetic_correlation".into(), coph);
            let cutoff = p.f64_or("cutoff", 0.0);
            let labels =
                if cutoff > 0.0 { cluster::cut_tree_height(&merges, points.len(), cutoff) } else { cluster::cut_tree(&merges, points.len(), k) };
            let heights: Vec<String> = merges.iter().rev().take(8).map(|mg| format!("{:.3}", mg.height)).collect();
            text = format!(
                "hierarchical clustering ({} linkage), cophenetic correlation {coph:.3}; last merge heights: {}",
                p.str_or("linkage", "ward"),
                heights.join(", ")
            );
            labels
        }
        "dbscan" => {
            let (labels, n_clusters) = cluster::dbscan(&points, p.f64_or("epsilon", 0.5), p.usize_or("min_points", 5)).map_err(|e| e.to_string())?;
            let noise = labels.iter().filter(|l| **l == usize::MAX).count();
            m.insert("noise_points".into(), noise as f64);
            text = format!(
                "DBSCAN (ε = {}, minPts = {}): {n_clusters} clusters, {noise} noise points",
                p.f64_or("epsilon", 0.5),
                p.usize_or("min_points", 5)
            );
            labels.iter().map(|l| if *l == usize::MAX { n_clusters } else { *l }).collect()
        }
        "gmm" => {
            let g = cluster::fitgmdist(&points, k, 200, seed, 1e-6).map_err(|e| e.to_string())?;
            m.insert("log_likelihood".into(), g.log_likelihood);
            m.insert("aic".into(), g.aic);
            m.insert("bic".into(), g.bic);
            text = format!(
                "Gaussian mixture with {k} components (EM, {} iterations, converged {}): weights {}, AIC {:.2}, BIC {:.2}",
                g.iterations,
                g.converged,
                g.weights.iter().map(|w| format!("{w:.3}")).collect::<Vec<_>>().join(", "),
                g.aic,
                g.bic
            );
            points.iter().map(|pt| g.cluster(pt)).collect()
        }
        "mds" => {
            let dims = p.usize_or("dimensions", 2).max(1);
            let (coords, eig) = cluster::cmdscale(&points, dims).map_err(|e| e.to_string())?;
            let mut table = Matrix::from_rows(MatrixKind::Table, coords);
            table.col_labels = (1..=dims).map(|d| format!("dimension {d}")).collect();
            let mut out = matrix_output(input, table);
            for (i, e) in eig.iter().enumerate() {
                out.scalars.insert(format!("eigenvalue_{}", i + 1), Scalar::new(*e, "", "stats.cluster.out.eigenvalue"));
            }
            return Ok(out.with_text(format!(
                "classical multidimensional scaling into {dims} dimensions; eigenvalues {}",
                eig.iter().map(|e| format!("{e:.3}")).collect::<Vec<_>>().join(", ")
            )));
        }
        "evalclusters" => {
            let lo = p.usize_or("k_min", 2);
            let hi = p.usize_or("k_max", 8).max(lo);
            let rows = cluster::evalclusters(&points, lo..=hi, seed).map_err(|e| e.to_string())?;
            let best = rows.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map(|r| r.0).unwrap_or(lo);
            let mut table = Matrix::from_rows(MatrixKind::Table, rows.iter().map(|r| vec![r.0 as f64, r.1, r.2, r.3]).collect());
            table.col_labels = vec!["k".into(), "silhouette".into(), "Calinski–Harabasz".into(), "Davies–Bouldin".into()];
            let mut out = matrix_output(input, table);
            out.scalars.insert("best_k".into(), Scalar::new(best as f64, "", "stats.cluster.out.best_k"));
            return Ok(out.with_text(format!("k-means evaluated for k = {lo}..{hi}; best mean silhouette at k = {best}")));
        }
        _ => {
            let km = fiduwave_dsp::linalg::kmeans(&points, k, 100, seed, false).map_err(|e| e.to_string())?;
            m.insert("inertia".into(), km.inertia);
            text = format!("k-means with k = {k}: inertia {:.4} after {} iterations", km.inertia, km.n_iter);
            km.labels
        }
    };
    let sil = cluster::silhouette(&points, &labels);
    let mean_sil = stats::mean(&sil);
    let (ch_index, db_index) = cluster::cluster_indices(&points, &labels);
    m.insert("mean_silhouette".into(), mean_sil);
    m.insert("calinski_harabasz".into(), ch_index);
    m.insert("davies_bouldin".into(), db_index);
    let mut unique = labels.clone();
    unique.sort();
    unique.dedup();
    m.insert("n_clusters".into(), unique.len() as f64);
    for c in &unique {
        m.insert(format!("size_cluster_{}", c + 1), labels.iter().filter(|l| *l == c).count() as f64);
    }
    text.push_str(&format!("; {} clusters, mean silhouette {mean_sil:.3}", unique.len()));
    let rows: Vec<Vec<f64>> = points
        .iter()
        .zip(&labels)
        .zip(&sil)
        .map(|((pt, l), s)| {
            let mut r = pt.clone();
            r.push(*l as f64 + 1.0);
            r.push(*s);
            r
        })
        .collect();
    let mut table = Matrix::from_rows(MatrixKind::Table, rows);
    let mut labels_cols = names.clone();
    labels_cols.push("cluster".into());
    labels_cols.push("silhouette".into());
    table.col_labels = labels_cols;
    let mut out = matrix_output(input, table);
    // the first two features, one colour per cluster
    let place = |i: usize| if points[i].len() > 1 { (points[i][0], points[i][1]) } else { (i as f64, points[i][0]) };
    let (x_name, y_name) =
        if names.len() > 1 { (names[0].as_str(), names[1].as_str()) } else { ("observation", names.first().map(|n| n.as_str()).unwrap_or("value")) };
    let mut chart = Chart::new(&format!("{} clusters", unique.len()), x_name, y_name);
    for c in unique.iter().take(12) {
        let (x, y): (Vec<f64>, Vec<f64>) = (0..points.len()).filter(|i| labels[*i] == *c).map(place).unzip();
        chart = chart.dots(&format!("cluster {}", c + 1), &x, &y);
    }
    chart.draw(&mut out);
    for (k2, v) in &m {
        let help = if k2.starts_with("size_cluster_") { "stats.cluster.out.size_cluster".to_string() } else { format!("stats.cluster.out.{k2}") };
        out.scalars.insert(k2.clone(), Scalar::new(*v, "", help));
    }
    Ok(out.with_text(text))
}

fn run_classify(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (mut points, mut names) = points_of(input.value)?;
    if points.len() < 6 {
        return Err("needs at least six observations".into());
    }
    let label_col = p.usize_or("label_column", 0);
    let d = points[0].len();
    let col = if label_col == 0 { d - 1 } else { (label_col - 1).min(d - 1) };
    if d < 2 {
        return Err("the feature matrix needs at least one feature column plus the label column".into());
    }
    let labels: Vec<usize> = points.iter().map(|r| r[col].round().max(0.0) as usize).collect();
    let different = labels.iter().collect::<std::collections::BTreeSet<_>>().len();
    if different < 2 || different > 50 {
        let name = names.get(col).cloned().unwrap_or_else(|| format!("{}", col + 1));
        return Err(format!(
            "column '{name}' holds {different} different whole number{}, so it cannot be the class: choose the column with the class numbers (0, 1, 2 ...) in 'label_column'",
            if different == 1 { "" } else { "s" }
        ));
    }
    for r in points.iter_mut() {
        r.remove(col);
    }
    names.remove(col);
    let kind = p.str_or("classifier", "lda");
    if matches!(kind, "lda" | "qda") && d > points.len() {
        return Err(format!(
            "{} features (columns) for {} observations (rows) are too many for discriminant analysis: turn the table, take fewer features (for example with principal components), or choose 'naive_bayes', 'knn', 'tree' or 'svm'",
            d - 1,
            points.len()
        ));
    }
    let parameter = match kind {
        "knn" => p.f64_or("k", 5.0),
        "tree" => p.f64_or("max_depth", 5.0),
        "svm" => p.f64_or("box_constraint", 1.0),
        _ => 0.0,
    };
    let folds = p.usize_or("folds", 5);
    let group_name = p.str_or("group_channel", "");
    let groups: Option<Vec<String>> = if group_name.is_empty() {
        None
    } else {
        let g = input.recording.channel(group_name).ok_or_else(|| format!("group channel '{group_name}' not found"))?;
        Some(g.data.iter().take(points.len()).map(|v| format!("{}", v.round() as i64)).collect())
    };
    let (acc, predicted) = cluster::cross_validate(kind, &points, &labels, groups.as_deref(), folds, parameter, p.usize_or("seed", 1) as u64)
        .map_err(|e| e.to_string())?;
    let (classes, cm) = cluster::confusion_matrix(&labels, &predicted);
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert("accuracy".into(), acc);
    m.insert("n_classes".into(), classes.len() as f64);
    let mut lines = vec![format!(
        "{kind} classifier, {folds}-fold cross-validation{}: accuracy {:.1}% on {} observations with {} features",
        if groups.is_some() { " grouped by subject (no subject in both folds)" } else { "" },
        100.0 * acc,
        points.len(),
        d - 1
    )];
    lines.push(format!(
        "confusion matrix (rows = true, columns = predicted), classes {}:",
        classes.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(", ")
    ));
    for (i, row) in cm.iter().enumerate() {
        lines.push(format!("  {:>4}: {}", classes[i], row.iter().map(|v| format!("{v:>5}")).collect::<Vec<_>>().join(" ")));
        let tp = row[i] as f64;
        let fn_ = row.iter().sum::<usize>() as f64 - tp;
        let fp = cm.iter().map(|r| r[i]).sum::<usize>() as f64 - tp;
        let sens = tp / (tp + fn_).max(1.0);
        let prec = tp / (tp + fp).max(1.0);
        m.insert(format!("sensitivity_class_{}", classes[i]), sens);
        m.insert(format!("precision_class_{}", classes[i]), prec);
        m.insert(format!("f1_class_{}", classes[i]), 2.0 * sens * prec / (sens + prec).max(1e-300));
    }
    let majority = cm.iter().map(|r| r.iter().sum::<usize>()).max().unwrap_or(0) as f64 / points.len() as f64;
    m.insert("majority_baseline".into(), majority);
    lines.push(format!("majority-class baseline accuracy {:.1}%", 100.0 * majority));
    let rows: Vec<Vec<f64>> = cm.iter().map(|r| r.iter().map(|v| *v as f64).collect()).collect();
    let mut table = Matrix::from_rows(MatrixKind::Table, rows);
    table.col_labels = classes.iter().map(|c| format!("predicted {c}")).collect();
    table.row_labels = classes.iter().map(|c| format!("true {c}")).collect();
    let mut out = matrix_output(input, table);
    for (k, v) in &m {
        let help = if k.starts_with("sensitivity_") {
            "stats.classify.out.sensitivity_class".to_string()
        } else if k.starts_with("precision_") {
            "stats.classify.out.precision_class".to_string()
        } else if k.starts_with("f1_") {
            "stats.classify.out.f1_class".to_string()
        } else {
            format!("stats.classify.out.{k}")
        };
        out.scalars.insert(k.clone(), Scalar::new(*v, "", help));
    }
    Ok(out.with_text(lines.join("\n")))
}

// ---------------------------------------------------------------------------------------------
// Factor analysis, N-way ANOVA, multivariate normal draws

fn run_factor_analysis(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (points, names) = points_of(input.value)?;
    let n_vars = names.len();
    if n_vars < 2 {
        return Err("factor analysis needs several channels or a feature matrix (variables as columns)".into());
    }
    let columns: Vec<Vec<f64>> = (0..n_vars).map(|j| points.iter().map(|row| row[j]).collect()).collect();
    let k = p.usize_or("n_factors", 2).max(1);
    let fa = multivariate::factoran(&columns, k).map_err(|e| e.to_string())?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut lines = vec![format!(
        "maximum-likelihood factor analysis, {} on {n_vars} variables, varimax rotation, {} EM iterations, log-likelihood {:.3}",
        fiduwave_help::count(k, "factor"),
        fa.iterations,
        fa.log_likelihood
    )];
    lines.push(format!("  {:<18}{}  communality  specific var", "variable", (0..k).map(|j| format!("  factor {}", j + 1)).collect::<String>()));
    for i in 0..n_vars {
        let loads: String = (0..k).map(|j| format!("{:>10.3}", fa.loadings.get(i, j))).collect();
        lines.push(format!(
            "  {:<18}{loads}  {:>11.3}  {:>12.3}",
            names[i].chars().take(18).collect::<String>(),
            fa.communalities[i],
            fa.specific_variances[i]
        ));
        for j in 0..k {
            m.insert(format!("loading_{}_{}", i + 1, j + 1), fa.loadings.get(i, j));
        }
        m.insert(format!("communality_{}", i + 1), fa.communalities[i]);
    }
    let explained: Vec<f64> = (0..k).map(|j| (0..n_vars).map(|i| fa.loadings.get(i, j).powi(2)).sum::<f64>() / n_vars as f64).collect();
    for (j, e) in explained.iter().enumerate() {
        m.insert(format!("variance_explained_{}", j + 1), *e);
    }
    m.insert("log_likelihood".into(), fa.log_likelihood);
    lines.push(format!("  variance explained per factor: {}", explained.iter().map(|e| format!("{:.1}%", 100.0 * e)).collect::<Vec<_>>().join(", ")));
    // scores as a matrix (observations × factors) for plotting and clustering
    let mut scores = Matrix {
        kind: MatrixKind::Features,
        rows: fa.scores.rows,
        cols: k,
        data: fa.scores.data.clone(),
        x: Vec::new(),
        y: Vec::new(),
        x_label: "factor".into(),
        y_label: "observation".into(),
        value_label: "factor score".into(),
        row_labels: Vec::new(),
        col_labels: (0..k).map(|j| format!("factor {}", j + 1)).collect(),
        log_scale: false,
    };
    scores.x = (0..k).map(|j| j as f64 + 1.0).collect();
    let mut out = matrix_output(input, scores);
    for (key, v) in &m {
        let help = if key.starts_with("loading_") {
            "stats.factor_analysis.out.loading".to_string()
        } else if key.starts_with("communality_") {
            "stats.factor_analysis.out.communality".to_string()
        } else if key.starts_with("variance_explained_") {
            "stats.factor_analysis.out.variance_explained".to_string()
        } else {
            format!("stats.factor_analysis.out.{key}")
        };
        out.scalars.insert(key.clone(), Scalar::new(*v, "", help));
    }
    Ok(out.with_text(lines.join("\n")))
}

fn run_anovan(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = response(input)?;
    let n = ch.len();
    let names: Vec<String> = p.str_or("factor_channels", "").split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect();
    if names.is_empty() {
        return Err("set 'factor_channels' to the names of the columns or channels (with commas between) that hold the group of every value".into());
    }
    let mut factors = Vec::new();
    for name in &names {
        let fch = column(input, name)?;
        factors.push(fch.data.iter().take(n).map(|v| v.round() as i64).collect::<Vec<i64>>());
    }
    if factors.iter().any(|f| f.len() != n) {
        return Err("every factor channel must be as long as the response signal".into());
    }
    let table = multivariate::anovan(&ch.data, &factors, &names, p.bool_or("interactions", false)).map_err(|e| e.to_string())?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    let mut lines = vec![format!(
        "N-way ANOVA of {} on {} (type III sums of squares{})",
        ch.name,
        names.join(", "),
        if p.bool_or("interactions", false) { ", with two-way interactions" } else { "" }
    )];
    lines.push(format!("  {:<24} {:>12} {:>5} {:>12} {:>9} {:>9}", "source", "sum sq", "df", "mean sq", "F", "p"));
    for (i, t) in table.terms.iter().enumerate() {
        lines.push(format!(
            "  {:<24} {:>12.4} {:>5} {:>12.4} {:>9.3} {:>9.4}",
            t.name.chars().take(24).collect::<String>(),
            t.sum_sq,
            t.df,
            t.mean_sq,
            t.f,
            t.p_value
        ));
        m.insert(format!("f_{}", i + 1), t.f);
        m.insert(format!("p_{}", i + 1), t.p_value);
        m.insert(format!("sum_sq_{}", i + 1), t.sum_sq);
    }
    lines.push(format!(
        "  {:<24} {:>12.4} {:>5} {:>12.4}",
        "error",
        table.error_sum_sq,
        table.error_df,
        table.error_sum_sq / table.error_df.max(1) as f64
    ));
    lines.push(format!("  {:<24} {:>12.4} {:>5}", "total", table.total_sum_sq, n - 1));
    lines.push(format!("  R² = {:.4}", table.r_squared));
    m.insert("r_squared".into(), table.r_squared);
    m.insert("error_df".into(), table.error_df as f64);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(Value::Scalars(BTreeMap::new()), facts);
    for (key, v) in &m {
        let help = if key.starts_with("f_") {
            "stats.anovan.out.f".to_string()
        } else if key.starts_with("p_") {
            "stats.anovan.out.p".to_string()
        } else if key.starts_with("sum_sq_") {
            "stats.anovan.out.sum_sq".to_string()
        } else {
            format!("stats.anovan.out.{key}")
        };
        out.scalars.insert(key.clone(), Scalar::new(*v, "", help));
    }
    Ok(out.with_text(lines.join("\n")))
}

fn run_mvnrnd(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let mu = number_list(p, "mean");
    let d = mu.len();
    if d == 0 {
        return Err("give the mean vector (comma-separated)".into());
    }
    let rows: Vec<Vec<f64>> = p
        .str_or("covariance", "")
        .split(';')
        .map(|r| r.split(',').filter_map(|v| v.trim().parse::<f64>().ok()).collect::<Vec<f64>>())
        .filter(|r| !r.is_empty())
        .collect();
    let cov = if rows.is_empty() {
        fiduwave_dsp::linalg::Mat::identity(d)
    } else {
        if rows.len() != d || rows.iter().any(|r| r.len() != d) {
            return Err(format!("the covariance must be a {d} × {d} matrix: rows separated by semicolons, values by commas"));
        }
        fiduwave_dsp::linalg::Mat::from_rows(&rows)
    };
    let n = p.usize_or("n", 1000).max(2);
    let fs = p.f64_or("fs", input.facts.fs.max(1.0));
    let samples = distributions::mvnrnd(&mu, &cov, n, p.usize_or("seed", 1) as u64).map_err(|e| e.to_string())?;
    let channels: Vec<Channel> = (0..d)
        .map(|j| {
            Channel::new(
                format!("mvn {}", j + 1),
                fiduwave_signal_model::SignalType::Unknown,
                Unit::Au,
                fs,
                samples.iter().map(|row| row[j]).collect(),
            )
        })
        .collect();
    let out = multi_output(input, channels);
    Ok(out.with_text(format!(
        "{n} draws from a {d}-dimensional normal distribution with mean [{}] (seed {})",
        mu.iter().map(|v| format!("{v}")).collect::<Vec<_>>().join(", "),
        p.usize_or("seed", 1)
    )))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "stats.describe_more",
            "More descriptive statistics (moments, means, mode, tabulate, histcounts)",
            Category::Statistics,
            "MATLAB moment, range, geomean, harmmean, trimmean, mode, tabulate, histcounts",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::int("moment_order", 2, &[], 1, 10),
                ParamDef::num("trim_percent", 10.0, &[20.0], 0.0, 90.0),
                ParamDef::choice("bin_method", "auto", &["sturges", "fd"], &["auto", "scott", "fd", "sturges", "sqrt", "manual"]),
                ParamDef::int("bins", 20, &[], 1, 1000),
                ParamDef::choice("normalization", "count", &[], &["count", "probability", "pdf"]),
            ],
            vec!["moment_3", "moment_4", "moment_k", "range", "geomean", "harmmean", "trimmean", "mode", "bins"],
            vec![],
            run_describe_more,
        ),
        simple(
            "stats.normality_more",
            "Normality and goodness-of-fit tests (KS, Lilliefors, Jarque–Bera, Anderson–Darling, χ²)",
            Category::Statistics,
            "MATLAB kstest, lillietest, jbtest, adtest, chi2gof",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice("reference", "fitted", &[], &["fitted", "given"]),
                ParamDef::num("mu", 0.0, &[], -1e12, 1e12).advanced(),
                ParamDef::num("sigma", 1.0, &[], 1e-12, 1e12).advanced(),
                ParamDef::choice(
                    "chi2_family",
                    "normal",
                    &["lognormal", "gamma"],
                    &["normal", "lognormal", "exponential", "gamma", "weibull", "uniform", "rayleigh", "logistic"],
                ),
            ],
            vec![
                "ks_statistic",
                "ks_p_value",
                "ks_df",
                "ks_effect_size",
                "lilliefors_statistic",
                "lilliefors_p_value",
                "lilliefors_df",
                "lilliefors_effect_size",
                "jarque_bera_statistic",
                "jarque_bera_p_value",
                "jarque_bera_df",
                "jarque_bera_effect_size",
                "anderson_darling_statistic",
                "anderson_darling_p_value",
                "anderson_darling_df",
                "anderson_darling_effect_size",
                "chi2gof_statistic",
                "chi2gof_p_value",
                "chi2gof_df",
                "chi2gof_effect_size",
            ],
            vec![],
            run_normality_more,
        ),
        simple(
            "stats.compare_more",
            "More group tests (sign, KS2, variance, Levene, runs, z, Friedman, two-way ANOVA) with effect sizes and power",
            Category::Statistics,
            "MATLAB signtest, kstest2, vartest, vartest2, vartestn (Bartlett, Levene, Brown–Forsythe), runstest, ztest, friedman, anova2, sampsizepwr, meanEffectSize",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "test",
                    "signtest",
                    &["kstest2", "vartest2"],
                    &[
                        "signtest",
                        "signtest_median",
                        "kstest2",
                        "vartest",
                        "vartest2",
                        "bartlett",
                        "levene",
                        "brown_forsythe",
                        "runstest",
                        "ztest",
                        "friedman",
                        "anova2",
                    ],
                ),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("mu", 0.0, &[], -1e12, 1e12).advanced(),
                ParamDef::num("sigma", 1.0, &[], 1e-12, 1e12).advanced(),
                ParamDef::num("variance", 1.0, &[], 1e-12, 1e12).advanced(),
            ],
            vec![
                "statistic",
                "p_value",
                "df",
                "effect_size",
                "n1",
                "n2",
                "cohen_d",
                "hedges_g",
                "glass_delta",
                "cliffs_delta",
                "common_language",
                "power_at_n",
                "n_for_80_power",
                "eta_squared",
                "omega_squared",
                "factor_a_statistic",
                "factor_a_p_value",
                "factor_a_df",
                "factor_a_effect_size",
                "factor_b_statistic",
                "factor_b_p_value",
                "factor_b_df",
                "factor_b_effect_size",
                "interaction_statistic",
                "interaction_p_value",
                "interaction_df",
                "interaction_effect_size",
            ],
            vec!["GEN-013"],
            run_compare_more,
        ),
        simple(
            "stats.posthoc",
            "Post-hoc pairwise comparisons (Tukey HSD)",
            Category::Statistics,
            "MATLAB multcompare",
            DataKind::Multi,
            DataKind::Matrix,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel"), ParamDef::num("alpha", 0.05, &[0.01], 0.0001, 0.5)],
            vec!["n_significant", "p_pair", "diff_pair"],
            vec![],
            run_posthoc,
        ),
        simple(
            "stats.distribution",
            "Fit a probability distribution (pdf, cdf, quantiles, kernel density, Q–Q)",
            Category::Statistics,
            "MATLAB fitdist, mle, pdf, cdf, icdf, ksdensity, qqplot, probplot, random",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "family",
                    "best",
                    &["normal", "lognormal", "gamma"],
                    &["best", "normal", "lognormal", "exponential", "gamma", "weibull", "beta", "poisson", "uniform", "rayleigh", "logistic"],
                ),
                ParamDef::choice("curve", "pdf", &["cdf", "ksdensity"], &["pdf", "cdf", "ksdensity", "qq", "random"]),
                ParamDef::text("probabilities", "0.025, 0.5, 0.975"),
                ParamDef::int("points", 200, &[], 10, 10000).advanced(),
                ParamDef::num("bandwidth", 0.0, &[], 0.0, 1e9).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["mu", "sigma", "a", "b", "lambda", "s", "n", "p", "log_likelihood", "aic", "bic", "mean", "variance", "icdf", "kernel_bandwidth"],
            vec![],
            run_distribution,
        ),
        simple(
            "stats.factor_analysis",
            "Factor analysis (maximum likelihood, varimax)",
            Category::Statistics,
            "MATLAB factoran, rotatefactors",
            DataKind::Any,
            DataKind::Matrix,
            vec![ParamDef::int("n_factors", 2, &[1, 3], 1, 20)],
            vec!["loading", "communality", "variance_explained", "log_likelihood"],
            vec![],
            run_factor_analysis,
        ),
        simple(
            "stats.anovan",
            "N-way ANOVA (several factors)",
            Category::Statistics,
            "MATLAB anovan",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::text("factor_channels", "group"), ParamDef::boolean("interactions", false, &[true])],
            vec!["f", "p", "sum_sq", "r_squared", "error_df"],
            vec![],
            run_anovan,
        ),
        simple(
            "generator.mvnrnd",
            "Multivariate normal random channels",
            Category::Generator,
            "MATLAB mvnrnd",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::text("mean", "0, 0"),
                ParamDef::text("covariance", "1, 0.8; 0.8, 1"),
                ParamDef::int("n", 1000, &[], 2, 10_000_000),
                ParamDef::num("fs", 100.0, &[], 0.001, 1e6).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec![],
            vec![],
            run_mvnrnd,
        ),
        simple(
            "stats.resample",
            "Bootstrap and jackknife of a statistic",
            Category::Statistics,
            "MATLAB bootstrp, bootci, jackknife",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "statistic",
                    "mean",
                    &["median", "std"],
                    &["mean", "median", "std", "rms", "skewness", "kurtosis", "trimmean", "iqr", "mad"],
                ),
                ParamDef::int("n_boot", 1000, &[2000], 10, 100000),
                ParamDef::num("confidence", 0.95, &[0.99], 0.5, 0.9999),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["estimate", "bootstrap_mean", "bootstrap_se", "ci_low", "ci_high", "jackknife_bias", "jackknife_se"],
            vec![],
            run_resample,
        ),
        simple(
            "stats.correlation_more",
            "Kendall, partial and canonical correlation",
            Category::Statistics,
            "MATLAB corr (Kendall), partialcorr, canoncorr",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice("method", "kendall", &["partialcorr"], &["kendall", "partialcorr", "canoncorr"]),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::text("control_channels", ""),
            ],
            vec!["r", "p_value", "n", "canonical_correlation_1", "canonical_correlation_2", "canonical_correlation_3"],
            vec![],
            run_correlation_more,
        ),
        simple(
            "stats.regression",
            "Regression (linear, polynomial, robust, stepwise, ridge, lasso, logistic, Poisson)",
            Category::Statistics,
            "MATLAB fitlm, regress, polyfit, robustfit, stepwiselm, ridge, lasso, glmfit",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::choice(
                    "model",
                    "linear",
                    &["robust", "polynomial"],
                    &["linear", "polynomial", "robust", "stepwise", "ridge", "lasso", "logistic", "poisson"],
                ),
                ParamDef::text("predictors", "time"),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::int("degree", 2, &[3], 1, 12),
                ParamDef::num("lambda", 1.0, &[0.1, 10.0], 0.0, 1e6),
                ParamDef::num("tuning", 4.685, &[], 1.0, 20.0).advanced(),
                ParamDef::num("p_enter", 0.05, &[], 0.0001, 0.5).advanced(),
                ParamDef::num("p_remove", 0.10, &[], 0.0001, 0.9).advanced(),
            ],
            vec![
                "coef",
                "p",
                "se",
                "r_squared",
                "adjusted_r_squared",
                "rmse",
                "f_p_value",
                "aic",
                "bic",
                "deviance",
                "null_deviance",
                "log_likelihood",
                "nonzero",
            ],
            vec![],
            run_regression,
        ),
        simple(
            "stats.mixed_model",
            "Linear mixed model with a random intercept per subject",
            Category::Statistics,
            "MATLAB fitlme",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::text("predictors", "time"),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::channel_ref("group_channel"),
            ],
            vec!["coef", "p", "sigma_group", "sigma_residual", "icc", "log_likelihood"],
            vec![],
            run_mixed_model,
        ),
        simple(
            "stats.cluster",
            "Clustering (k-means, k-medoids, hierarchical, DBSCAN, GMM, MDS, evaluation)",
            Category::Statistics,
            "MATLAB kmeans, kmedoids, linkage, cluster, dendrogram, cophenet, dbscan, fitgmdist, cmdscale, silhouette, evalclusters",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::choice(
                    "method",
                    "kmeans",
                    &["kmedoids", "linkage", "gmm"],
                    &["kmeans", "kmedoids", "linkage", "dbscan", "gmm", "mds", "evalclusters"],
                ),
                ParamDef::int("k", 3, &[2, 4], 1, 50),
                ParamDef::choice("linkage", "ward", &["average"], &["single", "complete", "average", "ward", "centroid"]),
                ParamDef::num("cutoff", 0.0, &[], 0.0, 1e12).advanced(),
                ParamDef::num("epsilon", 0.5, &[], 1e-9, 1e9),
                ParamDef::int("min_points", 5, &[], 1, 1000),
                ParamDef::int("dimensions", 2, &[], 1, 10).advanced(),
                ParamDef::int("k_min", 2, &[], 2, 50).advanced(),
                ParamDef::int("k_max", 8, &[], 2, 50).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec![
                "n_clusters",
                "size_cluster",
                "mean_silhouette",
                "calinski_harabasz",
                "davies_bouldin",
                "inertia",
                "cost",
                "cophenetic_correlation",
                "noise_points",
                "log_likelihood",
                "aic",
                "bic",
                "eigenvalue",
                "best_k",
            ],
            vec![],
            run_cluster,
        ),
        simple(
            "stats.classify",
            "Classifier with cross-validation (kNN, tree, naive Bayes, LDA/QDA, SVM)",
            Category::Statistics,
            "MATLAB fitcknn, fitctree, fitcnb, fitcdiscr, fitcsvm, classify, crossval, confusionmat",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice("classifier", "lda", &["knn", "tree", "svm"], &["lda", "qda", "knn", "tree", "naive_bayes", "svm"]),
                ParamDef::int("label_column", 0, &[], 0, 1000),
                ParamDef::int("folds", 5, &[10], 2, 100),
                ParamDef::num("k", 5.0, &[], 1.0, 100.0),
                ParamDef::num("max_depth", 5.0, &[], 1.0, 30.0),
                ParamDef::num("box_constraint", 1.0, &[], 1e-3, 1e3).advanced(),
                ParamDef::channel_ref("group_channel"),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["accuracy", "n_classes", "majority_baseline", "sensitivity_class", "precision_class", "f1_class"],
            vec!["ML-001", "ML-003"],
            run_classify,
        ),
    ]
}
