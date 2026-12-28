//! Statistics and agreement blocks: group comparisons, correlation, regression on time,
//! Bland–Altman and concordance, normality, multiple-comparison correction of a p-value list.

use super::charts::{Chart, range_of};
use super::{in_same_unit, measured, measured_pairs, number_list, scalars_output, simple, unit_in};
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{DataKind, Params, ParamsExt, Unit};
use std::collections::BTreeMap;

fn values_of(v: &Value) -> Result<Vec<f64>, String> {
    match v {
        Value::Signal(c) => Ok(c.data.clone()),
        Value::Rr(r) => Ok(r.rr_ms.clone()),
        Value::Waveform { y, .. } => Ok(y.clone()),
        Value::Scalars(m) => Ok(m.values().map(|s| s.value).collect()),
        other => Err(format!("needs numbers (a signal, RR series or curve), got {}", other.summary())),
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

/// The unit of the second values, if it is known.
fn second_unit(input: &RunInput, p: &Params) -> Option<Unit> {
    match input.second {
        Some(v) => unit_in(v),
        None => input.recording.channel(p.str_or("other_channel", "")).map(|c| c.unit).filter(|u| *u != Unit::Au),
    }
}

/// The second values in the unit of the first ones, for steps that compare them.
fn second_alike(input: &RunInput, p: &Params) -> Result<Vec<f64>, String> {
    in_same_unit(second_values(input, p)?, second_unit(input, p), unit_in(input.value))
}

/// What the values are called on a figure, and their unit.
fn named(v: &Value, otherwise: &str) -> (String, String) {
    match v {
        Value::Signal(c) => (c.name.clone(), c.unit.symbol().to_string()),
        Value::Rr(_) => ("intervals".into(), "ms".into()),
        Value::Waveform { name, unit, .. } if !name.is_empty() => (name.clone(), unit.symbol().to_string()),
        _ => (otherwise.into(), "value".into()),
    }
}

/// Names and units of the two inputs. Two steps of one channel go by the names of the steps.
fn both_named(input: &RunInput, p: &Params) -> [(String, String); 2] {
    let a = named(input.value, "first input");
    let b = match (input.second, input.recording.channel(p.str_or("other_channel", ""))) {
        (Some(v), _) => named(v, "second input"),
        (None, Some(c)) => (c.name.clone(), c.unit.symbol().to_string()),
        (None, None) => ("second input".into(), a.1.clone()),
    };
    let [first, second] = input.from;
    if a.0 == b.0 && first != second && !second.is_empty() { [(first.to_string(), a.1), (second.to_string(), b.1)] } else { [a, b] }
}

fn run_compare(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = (values_of(input.value)?, second_alike(input, p)?);
    let test = p.str_or("test", "welch");
    let (a, b) = if matches!(test, "paired" | "wilcoxon") { measured_pairs(&a, &b) } else { (measured(a), measured(b)) };
    let r = match test {
        "student" => stats::ttest_ind(&a, &b, true),
        "paired" => stats::ttest_paired(&a, &b),
        "mann_whitney" => stats::mann_whitney_u(&a, &b),
        "wilcoxon" => stats::wilcoxon(&a, &b),
        _ => stats::ttest_ind(&a, &b, false),
    }
    .map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("statistic".into(), r.statistic);
    m.insert("p_value".into(), r.p_value);
    m.insert("df".into(), r.df);
    m.insert("effect_size".into(), r.effect_size);
    m.insert("hedges_g".into(), if matches!(test, "welch" | "student") { stats::hedges_g(r.effect_size, r.n1, r.n2) } else { f64::NAN });
    m.insert("n1".into(), r.n1 as f64);
    m.insert("n2".into(), r.n2 as f64);
    m.insert("mean_a".into(), stats::mean(&a));
    m.insert("mean_b".into(), stats::mean(&b));
    m.insert("median_a".into(), stats::median(&a));
    m.insert("median_b".into(), stats::median(&b));
    let n_tests = p.usize_or("n_comparisons", 1).max(1);
    m.insert("p_bonferroni".into(), (r.p_value * n_tests as f64).min(1.0));
    let unit_a = unit_in(input.value).map_or("", |u| u.symbol());
    let mut o = scalars_output(input, "stats.compare", "", &m).with_unit(unit_a, |k| k == "mean_a" || k == "median_a");
    if second_unit(input, p).is_some() {
        o = o.with_unit(unit_a, |k| k == "mean_b" || k == "median_b");
    }
    let [(name_a, unit), (name_b, _)] = both_named(input, p);
    Chart::new(&named(input.value, "").0, "", &unit).boxes(&[(name_a, a), (name_b, b)]).draw(&mut o);
    Ok(o.with_text(format!(
        "{test}: statistic = {:.4}, p = {:.4}, effect size = {:.3} (n = {}, {})",
        r.statistic, r.p_value, r.effect_size, r.n1, r.n2
    )))
}

fn run_correlation(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = measured_pairs(&values_of(input.value)?, &second_values(input, p)?);
    let n = a.len();
    if n < 3 {
        return Err("needs at least 3 pairs".into());
    }
    let pr = stats::pearson(&a[..n], &b[..n]);
    let sp = stats::spearman(&a[..n], &b[..n]);
    let fit = stats::linregress(&b[..n], &a[..n]);
    let mut m = BTreeMap::new();
    m.insert("pearson_r".into(), pr.r);
    m.insert("pearson_p".into(), pr.p_value);
    m.insert("spearman_rho".into(), sp.r);
    m.insert("spearman_p".into(), sp.p_value);
    m.insert("r_squared".into(), pr.r * pr.r);
    m.insert("slope".into(), fit.slope);
    m.insert("intercept".into(), fit.intercept);
    m.insert("n".into(), n as f64);
    let mut o = scalars_output(input, "stats.correlation", "", &m);
    o.extra = Some(Value::Waveform { t_s: b[..n].to_vec(), y: a[..n].to_vec(), unit: Unit::Au, name: "scatter (second input on x)".into() });
    let [(name_a, unit_a), (name_b, unit_b)] = both_named(input, p);
    let (from, to) = range_of(&b[..n]);
    Chart::new(&format!("Pearson r = {:.3}", pr.r), &format!("{name_b} ({unit_b})"), &format!("{name_a} ({unit_a})"))
        .data("values", &b[..n], &a[..n])
        .line("straight line", &[from, to], &[fit.intercept + fit.slope * from, fit.intercept + fit.slope * to])
        .draw(&mut o);
    Ok(o)
}

fn run_trend(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (t, y): (Vec<f64>, Vec<f64>) = match input.value {
        Value::Signal(c) => ((0..c.len()).map(|i| c.time_of(i)).collect(), c.data.clone()),
        Value::Rr(r) => (r.t_s.clone(), r.rr_ms.clone()),
        Value::Waveform { t_s, y, .. } => (t_s.clone(), y.clone()),
        other => return Err(format!("needs a time series, got {}", other.summary())),
    };
    let (t, y) = measured_pairs(&t, &y);
    let fit = stats::linregress(&t, &y);
    let mut m = BTreeMap::new();
    m.insert("slope_per_s".into(), fit.slope);
    m.insert("slope_per_min".into(), fit.slope * 60.0);
    m.insert("intercept".into(), fit.intercept);
    m.insert("r".into(), fit.r);
    m.insert("r_squared".into(), fit.r_squared);
    m.insert("p_value".into(), fit.p_value);
    m.insert("stderr_slope".into(), fit.stderr_slope);
    m.insert("n".into(), fit.n as f64);
    let mut o = scalars_output(input, "stats.trend", "", &m);
    let (name, unit) = named(input.value, "value");
    if let (Some(from), Some(to)) = (t.first(), t.last()) {
        let line = [fit.intercept + fit.slope * from, fit.intercept + fit.slope * to];
        Chart::new("Straight line through the values", "time (s)", &format!("{name} ({unit})"))
            .data("values", &t, &y)
            .line("trend", &[*from, *to], &line)
            .draw(&mut o);
    }
    Ok(o.with_text(format!("y = {:.6} + {:.6}·t   (r = {:.3}, p = {:.4})", fit.intercept, fit.slope, fit.r, fit.p_value)))
}

fn run_bland_altman(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = measured_pairs(&values_of(input.value)?, &second_alike(input, p)?);
    let n = a.len();
    let ba = stats::bland_altman(&a[..n], &b[..n]).map_err(|e| e.to_string())?;
    let ccc = stats::concordance_ccc(&a[..n], &b[..n]);
    let pr = stats::pearson(&a[..n], &b[..n]);
    let mut m = BTreeMap::new();
    m.insert("bias".into(), ba.bias);
    m.insert("sd_of_differences".into(), ba.sd);
    m.insert("loa_lower".into(), ba.loa_low);
    m.insert("loa_upper".into(), ba.loa_high);
    m.insert("bias_ci_low".into(), ba.bias_ci.0);
    m.insert("bias_ci_high".into(), ba.bias_ci.1);
    m.insert("proportional_bias_slope".into(), ba.proportional_slope);
    m.insert("proportional_bias_p".into(), ba.proportional_p);
    m.insert("concordance_ccc".into(), ccc);
    m.insert("pearson_r".into(), pr.r);
    m.insert("n".into(), n as f64);
    let mut o = scalars_output(input, "stats.bland_altman", "", &m);
    o.extra =
        Some(Value::Waveform {
            t_s: ba.means.clone(), y: ba.differences.clone(), unit: Unit::Au, name: "Bland–Altman (difference vs mean)".into()
        });
    let [(name_a, unit), (name_b, _)] = both_named(input, p);
    Chart::new("Bland-Altman: do the two agree?", &format!("mean of both ({unit})"), &format!("{name_a} minus {name_b} ({unit})"))
        .dots("", &ba.means, &ba.differences)
        .across(ba.bias, "bias")
        .across(ba.loa_low, "lower limit")
        .across(ba.loa_high, "upper limit")
        .draw(&mut o);
    Ok(o.with_text(format!(
        "bias {:.4} (95% CI {:.4} to {:.4}); limits of agreement {:.4} to {:.4}; CCC {:.3}",
        ba.bias, ba.bias_ci.0, ba.bias_ci.1, ba.loa_low, ba.loa_high, ccc
    )))
}

fn run_normality(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let a = measured(values_of(input.value)?);
    let r = stats::normaltest(&a).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("k2_statistic".into(), r.statistic);
    m.insert("p_value".into(), r.p_value);
    m.insert("skewness".into(), stats::skewness(&a));
    m.insert("kurtosis_excess".into(), stats::kurtosis(&a));
    m.insert("n".into(), a.len() as f64);
    m.insert("outliers_iqr".into(), stats::outliers_iqr(&a, 1.5).len() as f64);
    let mut o = scalars_output(input, "stats.normality", "", &m);
    let (mean, sd) = (stats::mean(&a), stats::std(&a, 1));
    if sd > 0.0 {
        let (name, unit) = named(input.value, "value");
        let (from, to) = range_of(&a);
        let grid: Vec<f64> = (0..=200).map(|k| from + (to - from) * k as f64 / 200.0).collect();
        let normal: Vec<f64> = grid.iter().map(|v| (-0.5 * ((v - mean) / sd).powi(2)).exp() / (sd * (2.0 * std::f64::consts::PI).sqrt())).collect();
        Chart::new("Values and the normal curve", &format!("{name} ({unit})"), "density")
            .panel(1, 2, 1)
            .density("values", &a)
            .line("normal", &grid, &normal)
            .draw(&mut o);
        let mut sorted = a.clone();
        sorted.sort_by(f64::total_cmp);
        let expected: Vec<f64> = (0..sorted.len()).map(|k| mean + sd * stats::normal_ppf((k as f64 + 0.5) / sorted.len() as f64)).collect();
        let (lo, hi) = range_of(&expected);
        Chart::new("On the line means normal", "expected", "observed")
            .panel(1, 2, 2)
            .data("values", &expected, &sorted)
            .dashed("normal", &[lo, hi], &[lo, hi])
            .draw(&mut o);
    }
    Ok(o)
}

fn run_correct_pvalues(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let mut pvals = number_list(p, "p_values");
    if pvals.is_empty() {
        pvals = measured(values_of(input.value)?);
    }
    let method = stats::Correction::parse(p.str_or("method", "holm")).ok_or("unknown correction method")?;
    let adj = stats::adjust_p(&pvals, method);
    let alpha = p.f64_or("alpha", 0.05);
    let mut m = BTreeMap::new();
    for (i, (raw, a)) in pvals.iter().zip(&adj).enumerate() {
        m.insert(format!("p{}_raw", i + 1), *raw);
        m.insert(format!("p{}_adjusted", i + 1), *a);
    }
    m.insert("n_significant_raw".into(), pvals.iter().filter(|v| **v < alpha).count() as f64);
    m.insert("n_significant_adjusted".into(), adj.iter().filter(|v| **v < alpha).count() as f64);
    m.insert("n_tests".into(), pvals.len() as f64);
    Ok(scalars_output(input, "stats.correct_pvalues", "", &m))
}

fn run_anova(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    // groups: the input split into equal consecutive groups, or a Multi value one group per channel
    let groups: Vec<Vec<f64>> = match input.value {
        Value::Multi(v) => v.iter().map(|c| measured(c.data.clone())).collect(),
        other => {
            let vals = values_of(other)?;
            let k = p.usize_or("n_groups", 3).max(2);
            let len = vals.len() / k;
            (0..k).map(|g| measured(vals[g * len..(g + 1) * len].to_vec())).collect()
        }
    };
    let refs: Vec<&[f64]> = groups.iter().map(|g| g.as_slice()).collect();
    let (a, k) = (stats::anova_oneway(&refs).map_err(|e| e.to_string())?, stats::kruskal(&refs).map_err(|e| e.to_string())?);
    let mut m = BTreeMap::new();
    m.insert("f_statistic".into(), a.statistic);
    m.insert("anova_p".into(), a.p_value);
    m.insert("eta_squared".into(), a.effect_size);
    m.insert("kruskal_h".into(), k.statistic);
    m.insert("kruskal_p".into(), k.p_value);
    m.insert("n_groups".into(), groups.len() as f64);
    for (i, g) in groups.iter().enumerate() {
        m.insert(format!("group{}_mean", i + 1), stats::mean(g));
    }
    let mut o = scalars_output(input, "stats.anova", "", &m);
    let (title, unit, names): (&str, String, Vec<String>) = match input.value {
        Value::Multi(v) => {
            ("Channels", v.first().map(|c| c.unit.symbol().to_string()).unwrap_or_default(), v.iter().map(|c| c.name.clone()).collect())
        }
        other => ("Equal parts of the recording, in order", named(other, "value").1, (1..=groups.len()).map(|k| format!("part {k}")).collect()),
    };
    if groups.len() <= 30 {
        Chart::new(title, "", &unit).boxes(&names.into_iter().zip(groups).collect::<Vec<_>>()).draw(&mut o);
    }
    Ok(o)
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "stats.compare",
            "Compare two sets (t / rank tests)",
            Category::Statistics,
            "Student 1908; Welch 1947; Mann & Whitney 1947; Wilcoxon 1945",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice("test", "welch", &["mann_whitney"], &["welch", "student", "paired", "mann_whitney", "wilcoxon"]),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::int("n_comparisons", 1, &[], 1, 100000),
            ],
            vec!["statistic", "p_value", "df", "effect_size", "hedges_g", "n1", "n2", "mean_a", "mean_b", "median_a", "median_b", "p_bonferroni"],
            vec!["GEN-013"],
            run_compare,
        ),
        simple(
            "stats.correlation",
            "Correlation (Pearson & Spearman)",
            Category::Statistics,
            "Pearson 1895; Spearman 1904",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel")],
            vec!["pearson_r", "pearson_p", "spearman_rho", "spearman_p", "r_squared", "slope", "intercept", "n"],
            vec![],
            run_correlation,
        ),
        simple(
            "stats.trend",
            "Trend over time (linear regression)",
            Category::Statistics,
            "none",
            DataKind::Any,
            DataKind::Scalars,
            vec![],
            vec!["slope_per_s", "slope_per_min", "intercept", "r", "r_squared", "p_value", "stderr_slope", "n"],
            vec![],
            run_trend,
        ),
        simple(
            "stats.bland_altman",
            "Bland–Altman & concordance",
            Category::Statistics,
            "Bland & Altman 1986; Lin 1989",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel")],
            vec![
                "bias",
                "sd_of_differences",
                "loa_lower",
                "loa_upper",
                "bias_ci_low",
                "bias_ci_high",
                "proportional_bias_slope",
                "proportional_bias_p",
                "concordance_ccc",
                "pearson_r",
                "n",
            ],
            vec![],
            run_bland_altman,
        ),
        simple(
            "stats.normality",
            "Normality check",
            Category::Statistics,
            "D'Agostino & Pearson 1973",
            DataKind::Any,
            DataKind::Scalars,
            vec![],
            vec!["k2_statistic", "p_value", "skewness", "kurtosis_excess", "n", "outliers_iqr"],
            vec![],
            run_normality,
        ),
        simple(
            "stats.correct_pvalues",
            "Multiple-comparison correction",
            Category::Statistics,
            "Bonferroni; Holm 1979; Benjamini & Hochberg 1995",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::text("p_values", "0.01, 0.04, 0.03, 0.2"),
                ParamDef::choice("method", "holm", &["fdr", "bonferroni"], &["bonferroni", "holm", "fdr"]),
                ParamDef::num("alpha", 0.05, &[], 0.0001, 0.5),
            ],
            vec!["p_raw", "p_adjusted", "n_significant_raw", "n_significant_adjusted", "n_tests"],
            vec!["GEN-013"],
            run_correct_pvalues,
        ),
        simple(
            "stats.anova",
            "One-way ANOVA & Kruskal–Wallis",
            Category::Statistics,
            "Fisher 1925; Kruskal & Wallis 1952",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::int("n_groups", 3, &[], 2, 100)],
            vec!["f_statistic", "anova_p", "eta_squared", "kruskal_h", "kruskal_p", "n_groups", "group_mean"],
            vec!["GEN-013"],
            run_anova,
        ),
    ]
}
