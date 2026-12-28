//! Trustworthy machine learning helpers (G1–G6, G10, G13, G14) with the leakage rules built in.
//!
//! * `split_by_subject` / `grouped_folds` never put one subject in both sets (ML-001).
//! * `Standardizer::fit` only sees training rows and `cross_validate` enforces it (ML-002).
//! * `Metrics` warns when accuracy alone would be misleading (ML-003).
//! * `ModelCard::check_data` warns about device / sampling-rate shift (ML-004).

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dataset {
    /// rows × features
    pub x: Vec<Vec<f64>>,
    /// 0/1 labels
    pub y: Vec<u8>,
    /// subject id per row
    pub subject: Vec<String>,
}

impl Dataset {
    pub fn n(&self) -> usize {
        self.y.len()
    }

    pub fn subjects(&self) -> Vec<String> {
        let mut s: Vec<String> = self.subject.clone();
        s.sort();
        s.dedup();
        s
    }

    pub fn rows(&self, idx: &[usize]) -> Dataset {
        Dataset {
            x: idx.iter().map(|&i| self.x[i].clone()).collect(),
            y: idx.iter().map(|&i| self.y[i]).collect(),
            subject: idx.iter().map(|&i| self.subject[i].clone()).collect(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Split {
    pub train: Vec<usize>,
    pub test: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LeakageFinding {
    pub rule_id: String,
    pub message: String,
}

/// ML-001: subjects present in both halves.
pub fn check_leakage(data: &Dataset, split: &Split) -> Option<LeakageFinding> {
    let train: std::collections::BTreeSet<&str> = split.train.iter().map(|&i| data.subject[i].as_str()).collect();
    let shared: Vec<&str> = split
        .test
        .iter()
        .map(|&i| data.subject[i].as_str())
        .filter(|s| train.contains(s))
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    if shared.is_empty() {
        None
    } else {
        Some(LeakageFinding { rule_id: "ML-001".into(), message: format!("in both the training and the test set: {}", shared.join(", ")) })
    }
}

/// Deterministic subject-wise hold-out split: every `k`-th subject (after sorting) goes to the test set.
pub fn split_by_subject(data: &Dataset, test_fraction: f64, seed: u64) -> Split {
    let subjects = data.subjects();
    let mut order: Vec<(u64, String)> = subjects.iter().map(|s| (hash(s, seed), s.clone())).collect();
    order.sort();
    let n_test = ((subjects.len() as f64 * test_fraction).round() as usize).clamp(1, subjects.len().saturating_sub(1).max(1));
    let test_subjects: std::collections::BTreeSet<String> = order.iter().take(n_test).map(|(_, s)| s.clone()).collect();
    let mut train = Vec::new();
    let mut test = Vec::new();
    for (i, s) in data.subject.iter().enumerate() {
        if test_subjects.contains(s) { test.push(i) } else { train.push(i) }
    }
    Split { train, test }
}

/// Grouped k-fold by subject (ML-001 by construction).
pub fn grouped_folds(data: &Dataset, k: usize, seed: u64) -> Vec<Split> {
    let subjects = data.subjects();
    let mut order: Vec<(u64, String)> = subjects.iter().map(|s| (hash(s, seed), s.clone())).collect();
    order.sort();
    let k = k.clamp(2, subjects.len().max(2));
    (0..k)
        .map(|fold| {
            let test_subjects: std::collections::BTreeSet<&str> =
                order.iter().enumerate().filter(|(i, _)| i % k == fold).map(|(_, (_, s))| s.as_str()).collect();
            let mut train = Vec::new();
            let mut test = Vec::new();
            for (i, s) in data.subject.iter().enumerate() {
                if test_subjects.contains(s.as_str()) { test.push(i) } else { train.push(i) }
            }
            Split { train, test }
        })
        .collect()
}

fn hash(s: &str, seed: u64) -> u64 {
    let mut h = 1469598103934665603u64 ^ seed.wrapping_mul(0x9E3779B97F4A7C15);
    for b in s.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(1099511628211);
    }
    h
}

/// Feature standardisation fitted on training rows only (ML-002).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Standardizer {
    pub mean: Vec<f64>,
    pub sd: Vec<f64>,
}

impl Standardizer {
    pub fn fit(data: &Dataset, rows: &[usize]) -> Standardizer {
        let d = data.x.first().map(|r| r.len()).unwrap_or(0);
        let mut mean = vec![0.0; d];
        let mut sd = vec![0.0; d];
        let n = rows.len().max(1) as f64;
        for &i in rows {
            for j in 0..d {
                mean[j] += data.x[i][j];
            }
        }
        for m in mean.iter_mut() {
            *m /= n;
        }
        for &i in rows {
            for j in 0..d {
                sd[j] += (data.x[i][j] - mean[j]).powi(2);
            }
        }
        for s in sd.iter_mut() {
            *s = (*s / n).sqrt().max(1e-12);
        }
        Standardizer { mean, sd }
    }

    pub fn transform(&self, row: &[f64]) -> Vec<f64> {
        row.iter().enumerate().map(|(j, v)| (v - self.mean[j]) / self.sd[j]).collect()
    }
}

/// Logistic regression by gradient descent with L2 regularisation: the "simple baseline first" model (G10).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Logistic {
    pub weights: Vec<f64>,
    pub bias: f64,
    pub scaler: Standardizer,
}

fn sigmoid(z: f64) -> f64 {
    1.0 / (1.0 + (-z).exp())
}

impl Logistic {
    pub fn train(data: &Dataset, rows: &[usize], epochs: usize, lr: f64, l2: f64) -> Logistic {
        let scaler = Standardizer::fit(data, rows);
        let d = scaler.mean.len();
        let mut w = vec![0.0; d];
        let mut b = 0.0;
        let xs: Vec<Vec<f64>> = rows.iter().map(|&i| scaler.transform(&data.x[i])).collect();
        let ys: Vec<f64> = rows.iter().map(|&i| data.y[i] as f64).collect();
        let n = xs.len().max(1) as f64;
        for _ in 0..epochs {
            let mut gw = vec![0.0; d];
            let mut gb = 0.0;
            for (x, y) in xs.iter().zip(&ys) {
                let p = sigmoid(x.iter().zip(&w).map(|(a, b)| a * b).sum::<f64>() + b);
                let err = p - y;
                for j in 0..d {
                    gw[j] += err * x[j];
                }
                gb += err;
            }
            for j in 0..d {
                w[j] -= lr * (gw[j] / n + l2 * w[j]);
            }
            b -= lr * gb / n;
        }
        Logistic { weights: w, bias: b, scaler }
    }

    pub fn predict_proba(&self, row: &[f64]) -> f64 {
        let x = self.scaler.transform(row);
        sigmoid(x.iter().zip(&self.weights).map(|(a, b)| a * b).sum::<f64>() + self.bias)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Metrics {
    pub n: usize,
    pub accuracy: f64,
    pub balanced_accuracy: f64,
    pub sensitivity: f64,
    pub specificity: f64,
    pub precision: f64,
    pub f1: f64,
    pub auroc: f64,
    pub minority_share: f64,
    /// Expected calibration error over 10 bins (G5).
    pub ece: f64,
    pub reliability: Vec<(f64, f64, usize)>,
    pub warnings: Vec<LeakageFinding>,
}

/// Classification metrics with calibration (G5) and the imbalance warning (ML-003).
pub fn metrics(y: &[u8], p: &[f64], threshold: f64) -> Metrics {
    let n = y.len();
    let (mut tp, mut tn, mut fp, mut fn_) = (0usize, 0usize, 0usize, 0usize);
    for (yi, pi) in y.iter().zip(p) {
        let pred = *pi >= threshold;
        match (*yi == 1, pred) {
            (true, true) => tp += 1,
            (false, false) => tn += 1,
            (false, true) => fp += 1,
            (true, false) => fn_ += 1,
        }
    }
    let f = |a: usize, b: usize| if a + b > 0 { a as f64 / (a + b) as f64 } else { 0.0 };
    let se = f(tp, fn_);
    let sp = f(tn, fp);
    let prec = f(tp, fp);
    let f1 = if se + prec > 0.0 { 2.0 * se * prec / (se + prec) } else { 0.0 };
    let pos = y.iter().filter(|v| **v == 1).count();
    let minority = (pos.min(n - pos)) as f64 / n.max(1) as f64;
    // AUROC by rank statistic
    let mut pairs = 0.0;
    let mut wins = 0.0;
    for (i, yi) in y.iter().enumerate() {
        if *yi != 1 {
            continue;
        }
        for (j, yj) in y.iter().enumerate() {
            if *yj != 0 {
                continue;
            }
            pairs += 1.0;
            if p[i] > p[j] {
                wins += 1.0;
            } else if p[i] == p[j] {
                wins += 0.5;
            }
        }
    }
    let auroc = if pairs > 0.0 { wins / pairs } else { f64::NAN };
    // calibration
    let mut bins: Vec<(f64, f64, usize)> = Vec::new();
    let mut ece = 0.0;
    for b in 0..10 {
        let lo = b as f64 / 10.0;
        let hi = (b + 1) as f64 / 10.0;
        let idx: Vec<usize> = (0..n).filter(|&i| p[i] >= lo && (p[i] < hi || (b == 9 && p[i] <= hi))).collect();
        if idx.is_empty() {
            continue;
        }
        let conf = idx.iter().map(|&i| p[i]).sum::<f64>() / idx.len() as f64;
        let acc = idx.iter().filter(|&&i| y[i] == 1).count() as f64 / idx.len() as f64;
        ece += (idx.len() as f64 / n as f64) * (conf - acc).abs();
        bins.push((conf, acc, idx.len()));
    }
    let mut warnings = Vec::new();
    if minority < 0.3 {
        warnings.push(LeakageFinding {
            rule_id: "ML-003".into(),
            message: format!(
                "the minority class is only {:.0}% of the data: report balanced accuracy, sensitivity/specificity and AUROC, not accuracy alone",
                100.0 * minority
            ),
        });
    }
    Metrics {
        n,
        accuracy: f(tp + tn, fp + fn_),
        balanced_accuracy: 0.5 * (se + sp),
        sensitivity: se,
        specificity: sp,
        precision: prec,
        f1,
        auroc,
        minority_share: minority,
        ece,
        reliability: bins,
        warnings,
    }
}

/// Abstention (G6): predictions whose confidence `max(p, 1-p)` is below `min_confidence` are returned as `None`.
pub fn abstain(p: &[f64], min_confidence: f64) -> Vec<Option<u8>> {
    p.iter().map(|&v| if v.max(1.0 - v) >= min_confidence { Some(u8::from(v >= 0.5)) } else { None }).collect()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CvResult {
    pub folds: usize,
    pub metrics_per_fold: Vec<Metrics>,
    pub pooled: Metrics,
    pub leakage: Vec<LeakageFinding>,
}

/// Grouped cross-validation of the logistic baseline, with scaling fitted inside each fold (ML-002).
pub fn cross_validate(data: &Dataset, k: usize, seed: u64, epochs: usize) -> CvResult {
    let folds = grouped_folds(data, k, seed);
    let mut per_fold = Vec::new();
    let mut leakage = Vec::new();
    let mut all_y = Vec::new();
    let mut all_p = Vec::new();
    for s in &folds {
        if let Some(l) = check_leakage(data, s) {
            leakage.push(l);
        }
        let model = Logistic::train(data, &s.train, epochs, 0.1, 1e-3);
        let y: Vec<u8> = s.test.iter().map(|&i| data.y[i]).collect();
        let p: Vec<f64> = s.test.iter().map(|&i| model.predict_proba(&data.x[i])).collect();
        per_fold.push(metrics(&y, &p, 0.5));
        all_y.extend(y);
        all_p.extend(p);
    }
    let pooled = metrics(&all_y, &all_p, 0.5);
    CvResult { folds: folds.len(), metrics_per_fold: per_fold, pooled, leakage }
}

/// Identity test (G4): train one-vs-rest subject classifiers on random (non-grouped) splits and
/// report how well the features identify the person. High accuracy = identity leakage risk.
pub fn identity_test(data: &Dataset, epochs: usize) -> f64 {
    let subjects = data.subjects();
    if subjects.len() < 2 {
        return f64::NAN;
    }
    let n = data.n();
    let train: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
    let test: Vec<usize> = (0..n).filter(|i| i % 2 == 1).collect();
    let mut models = Vec::new();
    for s in &subjects {
        let mut d = data.clone();
        d.y = data.subject.iter().map(|x| u8::from(x == s)).collect();
        models.push(Logistic::train(&d, &train, epochs, 0.1, 1e-3));
    }
    let mut correct = 0;
    for &i in &test {
        let scores: Vec<f64> = models.iter().map(|m| m.predict_proba(&data.x[i])).collect();
        let best = scores.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map(|(k, _)| k).unwrap();
        if subjects[best] == data.subject[i] {
            correct += 1;
        }
    }
    correct as f64 / test.len().max(1) as f64
}

/// Model card (G14) with the shift check (ML-004).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct ModelCard {
    pub purpose: String,
    pub training_data: String,
    pub device: Option<String>,
    pub sampling_rate_hz: Option<f64>,
    pub performance: BTreeMap<String, f64>,
    pub known_failures: Vec<String>,
    pub validated_subjects: usize,
}

impl ModelCard {
    pub fn check_data(&self, device: Option<&str>, fs: Option<f64>) -> Vec<LeakageFinding> {
        let mut out = Vec::new();
        if let (Some(a), Some(b)) = (&self.device, device) {
            if !a.eq_ignore_ascii_case(b) {
                out.push(LeakageFinding {
                    rule_id: "ML-004".into(),
                    message: format!("the model was validated on '{a}' but this data comes from '{b}': revalidate before trusting it"),
                });
            }
        }
        if let (Some(a), Some(b)) = (self.sampling_rate_hz, fs) {
            if (a - b).abs() > 1e-6 {
                out.push(LeakageFinding {
                    rule_id: "ML-004".into(),
                    message: format!("the model was validated at {a} Hz but this data is sampled at {b} Hz: revalidate before trusting it"),
                });
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy() -> Dataset {
        // 8 subjects, 10 rows each; class depends on feature 0; features 1-2 encode the subject (identity leak)
        let mut x = Vec::new();
        let mut y = Vec::new();
        let mut subject = Vec::new();
        let mut seed = 7u64;
        for s in 0..8 {
            for r in 0..10 {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let noise = ((seed >> 11) as f64 / (1u64 << 53) as f64) - 0.5;
                let label = u8::from(r < 5);
                let angle = 2.0 * std::f64::consts::PI * s as f64 / 8.0;
                x.push(vec![label as f64 * 2.0 + noise, 3.0 * angle.cos() + 0.1 * noise, 3.0 * angle.sin() - 0.1 * noise]);
                y.push(label);
                subject.push(format!("S{s}"));
            }
        }
        Dataset { x, y, subject }
    }

    #[test]
    fn subject_split_has_no_leakage_and_random_split_is_caught() {
        let d = toy();
        let s = split_by_subject(&d, 0.25, 1);
        assert!(check_leakage(&d, &s).is_none());
        let bad = Split { train: (0..60).collect(), test: (55..80).collect() };
        assert_eq!(check_leakage(&d, &bad).unwrap().rule_id, "ML-001");
    }

    #[test]
    fn cross_validation_learns_the_separable_feature() {
        let d = toy();
        let cv = cross_validate(&d, 4, 3, 300);
        assert!(cv.leakage.is_empty());
        assert!(cv.pooled.balanced_accuracy > 0.9, "{:?}", cv.pooled);
        assert!(cv.pooled.ece < 0.3);
        let id = identity_test(&d, 300);
        assert!(id > 0.5, "identity accuracy {id}");
    }

    #[test]
    fn imbalance_warning_and_abstention() {
        let y: Vec<u8> = (0..100).map(|i| u8::from(i < 5)).collect();
        let p: Vec<f64> = (0..100).map(|i| if i < 5 { 0.9 } else { 0.1 }).collect();
        let m = metrics(&y, &p, 0.5);
        assert_eq!(m.warnings[0].rule_id, "ML-003");
        assert_eq!(abstain(&[0.95, 0.55, 0.05], 0.8), vec![Some(1), None, Some(0)]);
    }
}
