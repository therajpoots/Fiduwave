//! Clustering and classification (MATLAB `kmedoids`, `linkage`/`cluster`/`dendrogram`, `dbscan`,
//! `fitgmdist`, `mdscale` classical, `silhouette`, `evalclusters`, `fitcknn`, `fitctree`,
//! `fitcnb`, `fitcdiscr` LDA/QDA, `fitcsvm`, `classify`, `confusionmat`, cross-validation).
//!
//! Points are rows (`Vec<f64>` per observation), labels are `usize`.

use crate::ByValue;
use crate::distributions::Rng;
use crate::linalg::Mat;
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

pub fn euclidean(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt()
}

fn check_points(points: &[Vec<f64>]) -> DspResult<usize> {
    let d = points.first().map(|p| p.len()).unwrap_or(0);
    if points.len() < 2 || d == 0 || points.iter().any(|p| p.len() != d) {
        return Err(DspError::InvalidArgument("needs at least two points with the same dimension".into()));
    }
    Ok(d)
}

/// Partitioning around medoids (`kmedoids`): returns labels, medoid indices and the total cost.
pub fn kmedoids(points: &[Vec<f64>], k: usize, max_iter: usize, seed: u64) -> DspResult<(Vec<usize>, Vec<usize>, f64)> {
    check_points(points)?;
    let n = points.len();
    if k == 0 || k > n {
        return Err(DspError::InvalidArgument("k must be between 1 and the number of points".into()));
    }
    let dist: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| euclidean(&points[i], &points[j])).collect()).collect();
    let mut rng = Rng::new(seed);
    let mut medoids: Vec<usize> = Vec::new();
    // k-means++-style seeding on the distance matrix
    medoids.push(rng.below(n));
    while medoids.len() < k {
        let weights: Vec<f64> = (0..n).map(|i| medoids.iter().map(|&m| dist[i][m]).fold(f64::INFINITY, f64::min).powi(2)).collect();
        let total: f64 = weights.iter().sum();
        let mut r = rng.uniform() * total;
        let mut chosen = n - 1;
        for (i, w) in weights.iter().enumerate() {
            if r < *w {
                chosen = i;
                break;
            }
            r -= w;
        }
        if !medoids.contains(&chosen) {
            medoids.push(chosen);
        } else {
            medoids.push((0..n).find(|i| !medoids.contains(i)).unwrap_or(0));
        }
    }
    let cost_of = |meds: &[usize]| -> f64 { (0..n).map(|i| meds.iter().map(|&m| dist[i][m]).fold(f64::INFINITY, f64::min)).sum() };
    let mut cost = cost_of(&medoids);
    for _ in 0..max_iter.max(1) {
        let mut improved = false;
        for mi in 0..k {
            for candidate in 0..n {
                if medoids.contains(&candidate) {
                    continue;
                }
                let mut trial = medoids.clone();
                trial[mi] = candidate;
                let c = cost_of(&trial);
                if c < cost - 1e-12 {
                    medoids = trial;
                    cost = c;
                    improved = true;
                }
            }
        }
        if !improved {
            break;
        }
    }
    let labels: Vec<usize> = (0..n).map(|i| (0..k).min_by(|a, b| dist[i][medoids[*a]].total_cmp(&dist[i][medoids[*b]])).unwrap()).collect();
    Ok((labels, medoids, cost))
}

/// Linkage method for hierarchical clustering.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Linkage {
    Single,
    Complete,
    Average,
    Ward,
    Centroid,
}

impl Linkage {
    pub fn parse(s: &str) -> Option<Linkage> {
        match s.trim().to_ascii_lowercase().as_str() {
            "single" => Some(Linkage::Single),
            "complete" => Some(Linkage::Complete),
            "average" | "upgma" => Some(Linkage::Average),
            "ward" => Some(Linkage::Ward),
            "centroid" => Some(Linkage::Centroid),
            _ => None,
        }
    }
}

/// One merge of the dendrogram: clusters `a` and `b` (ids: 0..n are points, n.. are earlier
/// merges) joined at `height`, producing a cluster of `size` points.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Merge {
    pub a: usize,
    pub b: usize,
    pub height: f64,
    pub size: usize,
}

/// Agglomerative clustering with Lance–Williams updates (`linkage`).
pub fn linkage(points: &[Vec<f64>], method: Linkage) -> DspResult<Vec<Merge>> {
    check_points(points)?;
    let n = points.len();
    let mut dist: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let d = euclidean(&points[i], &points[j]);
                    if matches!(method, Linkage::Ward | Linkage::Centroid) { d * d } else { d }
                })
                .collect()
        })
        .collect();
    let mut active: Vec<usize> = (0..n).collect(); // active cluster slots (index into dist)
    let mut ids: Vec<usize> = (0..n).collect(); // dendrogram id of each slot
    let mut sizes: Vec<f64> = vec![1.0; n];
    let mut merges = Vec::with_capacity(n - 1);
    let mut next_id = n;
    while active.len() > 1 {
        let mut best = (0usize, 1usize, f64::INFINITY);
        for (ai, &a) in active.iter().enumerate() {
            for &b in active.iter().skip(ai + 1) {
                if dist[a][b] < best.2 {
                    best = (a, b, dist[a][b]);
                }
            }
        }
        let (a, b, d) = best;
        let (na, nb) = (sizes[a], sizes[b]);
        let height = if matches!(method, Linkage::Ward | Linkage::Centroid) { d.max(0.0).sqrt() } else { d };
        merges.push(Merge { a: ids[a], b: ids[b], height, size: (na + nb) as usize });
        for &c in &active {
            if c == a || c == b {
                continue;
            }
            let nc = sizes[c];
            let new = match method {
                Linkage::Single => dist[a][c].min(dist[b][c]),
                Linkage::Complete => dist[a][c].max(dist[b][c]),
                Linkage::Average => (na * dist[a][c] + nb * dist[b][c]) / (na + nb),
                Linkage::Ward => ((na + nc) * dist[a][c] + (nb + nc) * dist[b][c] - nc * dist[a][b]) / (na + nb + nc),
                Linkage::Centroid => (na * dist[a][c] + nb * dist[b][c]) / (na + nb) - na * nb * dist[a][b] / (na + nb).powi(2),
            };
            dist[a][c] = new;
            dist[c][a] = new;
        }
        sizes[a] = na + nb;
        ids[a] = next_id;
        next_id += 1;
        active.retain(|&c| c != b);
    }
    Ok(merges)
}

/// Cut a dendrogram into `k` clusters (`cluster(Z, 'maxclust', k)`): labels 0..k.
pub fn cut_tree(merges: &[Merge], n: usize, k: usize) -> Vec<usize> {
    let k = k.max(1).min(n);
    // replay merges until k clusters remain
    let mut parent: Vec<usize> = (0..(2 * n)).collect();
    fn find(parent: &mut [usize], x: usize) -> usize {
        let mut r = x;
        while parent[r] != r {
            r = parent[r];
        }
        let mut c = x;
        while parent[c] != r {
            let next = parent[c];
            parent[c] = r;
            c = next;
        }
        r
    }
    let to_apply = n.saturating_sub(k);
    for (i, m) in merges.iter().take(to_apply).enumerate() {
        let ra = find(&mut parent, m.a);
        let rb = find(&mut parent, m.b);
        let new_id = n + i;
        parent[ra] = new_id;
        parent[rb] = new_id;
    }
    let roots: Vec<usize> = (0..n).map(|i| find(&mut parent, i)).collect();
    let mut unique: Vec<usize> = roots.clone();
    unique.sort();
    unique.dedup();
    roots.iter().map(|r| unique.iter().position(|u| u == r).unwrap()).collect()
}

/// Cut a dendrogram at a height (`cluster(Z, 'cutoff', h, 'Criterion', 'distance')`).
pub fn cut_tree_height(merges: &[Merge], n: usize, height: f64) -> Vec<usize> {
    let keep = merges.iter().filter(|m| m.height <= height).count();
    cut_tree(merges, n, n - keep)
}

/// Leaf order for a dendrogram plot (depth-first, left to right).
pub fn dendrogram_order(merges: &[Merge], n: usize) -> Vec<usize> {
    fn walk(id: usize, n: usize, merges: &[Merge], out: &mut Vec<usize>) {
        if id < n {
            out.push(id);
        } else {
            let m = merges[id - n];
            walk(m.a, n, merges, out);
            walk(m.b, n, merges, out);
        }
    }
    let mut out = Vec::with_capacity(n);
    if let Some(last) = merges.last() {
        let _ = last;
        walk(n + merges.len() - 1, n, merges, &mut out);
    } else {
        out.extend(0..n);
    }
    out
}

/// Cophenetic correlation: how well the dendrogram heights preserve the original distances.
pub fn cophenetic_correlation(points: &[Vec<f64>], merges: &[Merge]) -> f64 {
    let n = points.len();
    let mut members: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    let mut coph = vec![vec![0.0; n]; n];
    for m in merges {
        let ma = members[m.a].clone();
        let mb = members[m.b].clone();
        for &i in &ma {
            for &j in &mb {
                coph[i][j] = m.height;
                coph[j][i] = m.height;
            }
        }
        let mut joined = ma;
        joined.extend(mb);
        members.push(joined);
    }
    let mut x = Vec::new();
    let mut y = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            x.push(euclidean(&points[i], &points[j]));
            y.push(coph[i][j]);
        }
    }
    crate::stats::pearson(&x, &y).r
}

/// Density-based clustering (`dbscan`): labels (noise = `usize::MAX`) and the number of clusters.
pub fn dbscan(points: &[Vec<f64>], eps: f64, min_pts: usize) -> DspResult<(Vec<usize>, usize)> {
    check_points(points)?;
    let n = points.len();
    const UNVISITED: usize = usize::MAX - 1;
    const NOISE: usize = usize::MAX;
    let mut labels = vec![UNVISITED; n];
    let neighbours = |i: usize| -> Vec<usize> { (0..n).filter(|&j| euclidean(&points[i], &points[j]) <= eps).collect() };
    let mut cluster = 0;
    for i in 0..n {
        if labels[i] != UNVISITED {
            continue;
        }
        let nb = neighbours(i);
        if nb.len() < min_pts {
            labels[i] = NOISE;
            continue;
        }
        labels[i] = cluster;
        let mut queue = nb;
        let mut q = 0;
        while q < queue.len() {
            let j = queue[q];
            q += 1;
            if labels[j] == NOISE {
                labels[j] = cluster;
            }
            if labels[j] != UNVISITED {
                continue;
            }
            labels[j] = cluster;
            let nbj = neighbours(j);
            if nbj.len() >= min_pts {
                for &k in &nbj {
                    if labels[k] == UNVISITED || labels[k] == NOISE {
                        queue.push(k);
                    }
                }
            }
        }
        cluster += 1;
    }
    Ok((labels, cluster))
}

/// Gaussian mixture model fitted by expectation–maximisation (`fitgmdist`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Gmm {
    pub weights: Vec<f64>,
    pub means: Vec<Vec<f64>>,
    /// Full covariance matrices, one per component.
    pub covariances: Vec<Mat>,
    pub log_likelihood: f64,
    pub aic: f64,
    pub bic: f64,
    pub iterations: usize,
    pub converged: bool,
}

impl Gmm {
    /// Component responsibilities (posterior probabilities) of a point.
    pub fn posterior(&self, x: &[f64]) -> Vec<f64> {
        let dens: Vec<f64> =
            (0..self.weights.len()).map(|k| self.weights[k] * gaussian_pdf(x, &self.means[k], &self.covariances[k]).unwrap_or(0.0)).collect();
        let total: f64 = dens.iter().sum();
        if total > 0.0 { dens.iter().map(|d| d / total).collect() } else { vec![1.0 / self.weights.len() as f64; self.weights.len()] }
    }
    pub fn cluster(&self, x: &[f64]) -> usize {
        let p = self.posterior(x);
        (0..p.len()).max_by(|a, b| p[*a].total_cmp(&p[*b])).unwrap_or(0)
    }
    pub fn pdf(&self, x: &[f64]) -> f64 {
        (0..self.weights.len()).map(|k| self.weights[k] * gaussian_pdf(x, &self.means[k], &self.covariances[k]).unwrap_or(0.0)).sum()
    }
}

fn gaussian_pdf(x: &[f64], mean: &[f64], cov: &Mat) -> DspResult<f64> {
    let d = x.len();
    let diff: Vec<f64> = (0..d).map(|i| x[i] - mean[i]).collect();
    let det = crate::matrix::det(cov)?;
    if det <= 0.0 {
        return Ok(0.0);
    }
    let inv = crate::linalg::inverse(cov)?;
    let q: f64 = (0..d).map(|i| (0..d).map(|j| diff[i] * inv.get(i, j) * diff[j]).sum::<f64>()).sum();
    Ok((-0.5 * q).exp() / ((2.0 * PI).powf(d as f64 / 2.0) * det.sqrt()))
}

pub fn fitgmdist(points: &[Vec<f64>], k: usize, max_iter: usize, seed: u64, regularisation: f64) -> DspResult<Gmm> {
    let d = check_points(points)?;
    let n = points.len();
    if k == 0 || k > n {
        return Err(DspError::InvalidArgument("k must be between 1 and the number of points".into()));
    }
    // initialise from k-means
    let km = crate::linalg::kmeans(points, k, 20, seed, false)?;
    let mut means: Vec<Vec<f64>> = km.centroids.clone();
    let mut weights = vec![1.0 / k as f64; k];
    let global_var: Vec<f64> = (0..d)
        .map(|j| {
            let m = points.iter().map(|p| p[j]).sum::<f64>() / n as f64;
            points.iter().map(|p| (p[j] - m).powi(2)).sum::<f64>() / n as f64
        })
        .collect();
    let mut covs: Vec<Mat> = (0..k)
        .map(|_| {
            let mut c = Mat::zeros(d, d);
            for j in 0..d {
                c.set(j, j, global_var[j].max(1e-6));
            }
            c
        })
        .collect();
    let mut resp = vec![vec![0.0; k]; n];
    let mut loglik = f64::NEG_INFINITY;
    let mut converged = false;
    let mut iterations = 0;
    for it in 0..max_iter.max(1) {
        iterations = it + 1;
        // E-step
        let mut new_ll = 0.0;
        for i in 0..n {
            let mut total = 0.0;
            for c in 0..k {
                resp[i][c] = weights[c] * gaussian_pdf(&points[i], &means[c], &covs[c])?;
                total += resp[i][c];
            }
            if total > 0.0 {
                for c in 0..k {
                    resp[i][c] /= total;
                }
            }
            new_ll += total.max(1e-300).ln();
        }
        // M-step
        for c in 0..k {
            let nk: f64 = (0..n).map(|i| resp[i][c]).sum::<f64>().max(1e-12);
            weights[c] = nk / n as f64;
            for j in 0..d {
                means[c][j] = (0..n).map(|i| resp[i][c] * points[i][j]).sum::<f64>() / nk;
            }
            let mut cov = Mat::zeros(d, d);
            for i in 0..n {
                for a in 0..d {
                    for b in 0..d {
                        let v = cov.get(a, b) + resp[i][c] * (points[i][a] - means[c][a]) * (points[i][b] - means[c][b]);
                        cov.set(a, b, v);
                    }
                }
            }
            cov.scale(1.0 / nk);
            for j in 0..d {
                let v = cov.get(j, j) + regularisation.max(1e-9);
                cov.set(j, j, v);
            }
            covs[c] = cov;
        }
        if (new_ll - loglik).abs() < 1e-8 * (1.0 + new_ll.abs()) {
            loglik = new_ll;
            converged = true;
            break;
        }
        loglik = new_ll;
    }
    let n_params = (k - 1) as f64 + k as f64 * (d as f64 + d as f64 * (d as f64 + 1.0) / 2.0);
    Ok(Gmm {
        weights,
        means,
        covariances: covs,
        log_likelihood: loglik,
        aic: 2.0 * n_params - 2.0 * loglik,
        bic: n_params * (n as f64).ln() - 2.0 * loglik,
        iterations,
        converged,
    })
}

/// Classical multidimensional scaling (`cmdscale`/`mdscale` metric): coordinates in `dims`
/// dimensions from the pairwise Euclidean distances, with the eigenvalues.
pub fn cmdscale(points: &[Vec<f64>], dims: usize) -> DspResult<(Vec<Vec<f64>>, Vec<f64>)> {
    check_points(points)?;
    let n = points.len();
    let dist: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| euclidean(&points[i], &points[j])).collect()).collect();
    cmdscale_from_distances(&dist, dims)
}

pub fn cmdscale_from_distances(dist: &[Vec<f64>], dims: usize) -> DspResult<(Vec<Vec<f64>>, Vec<f64>)> {
    let n = dist.len();
    if n < 2 {
        return Err(DspError::TooShort { needed: 2, got: n });
    }
    let dims = dims.max(1).min(n - 1);
    let mut b = Mat::zeros(n, n);
    let d2: Vec<Vec<f64>> = dist.iter().map(|r| r.iter().map(|v| v * v).collect()).collect();
    let row_mean: Vec<f64> = d2.iter().map(|r| r.iter().sum::<f64>() / n as f64).collect();
    let grand = row_mean.iter().sum::<f64>() / n as f64;
    for i in 0..n {
        for j in 0..n {
            b.set(i, j, -0.5 * (d2[i][j] - row_mean[i] - row_mean[j] + grand));
        }
    }
    let (values, vectors) = crate::linalg::symmetric_eigen(&b)?;
    let coords: Vec<Vec<f64>> = (0..n).map(|i| (0..dims).map(|k| vectors.get(i, k) * values[k].max(0.0).sqrt()).collect()).collect();
    Ok((coords, values[..dims].to_vec()))
}

/// Silhouette value of every point (`silhouette`).
pub fn silhouette(points: &[Vec<f64>], labels: &[usize]) -> Vec<f64> {
    let n = points.len();
    let mut clusters: Vec<usize> = labels.to_vec();
    clusters.sort_unstable();
    clusters.dedup();
    let place = |c: usize| clusters.binary_search(&c).unwrap();
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); clusters.len()];
    for (i, l) in labels.iter().enumerate() {
        members[place(*l)].push(i);
    }
    let one_dimension = points.iter().all(|p| p.len() == 1);
    // on a line the sum of all distances follows from sorted values and their running sums
    let lines: Vec<(Vec<f64>, Vec<f64>)> = members
        .iter()
        .map(|m| {
            let mut values: Vec<f64> = if one_dimension { m.iter().map(|i| points[*i][0]).collect() } else { Vec::new() };
            values.sort_unstable_by(f64::total_cmp);
            let mut sums = vec![0.0];
            for v in &values {
                sums.push(sums[sums.len() - 1] + v);
            }
            (values, sums)
        })
        .collect();
    // in more dimensions a large cluster is represented by evenly chosen members
    let chosen: Vec<Vec<usize>> = members
        .iter()
        .map(|m| if n <= SILHOUETTE_EXACT { m.clone() } else { m.iter().step_by(m.len().div_ceil(SILHOUETTE_MEMBERS)).copied().collect() })
        .collect();
    let mean_distance = |i: usize, c: usize| -> Option<f64> {
        let own = members[c].len() - usize::from(place(labels[i]) == c);
        if own == 0 {
            return None;
        }
        if one_dimension {
            let v = points[i][0];
            let (values, sums) = &lines[c];
            let below = values.partition_point(|x| *x < v);
            let all = sums[values.len()];
            let total = v * below as f64 - sums[below] + (all - sums[below]) - v * (values.len() - below) as f64;
            return Some(total / own as f64);
        }
        let others = chosen[c].iter().filter(|j| **j != i);
        let (sum, count) = others.fold((0.0, 0.0), |(s, k), j| (s + euclidean(&points[i], &points[*j]), k + 1.0));
        (count > 0.0).then(|| sum / count)
    };
    (0..n)
        .map(|i| {
            let own = place(labels[i]);
            let best_b = (0..clusters.len()).filter(|c| *c != own).filter_map(|c| mean_distance(i, c)).fold(f64::INFINITY, f64::min);
            match mean_distance(i, own) {
                Some(a) if best_b.is_finite() && best_b.max(a) > 0.0 => (best_b - a) / best_b.max(a),
                _ => 0.0,
            }
        })
        .collect()
}

/// Up to this many points every distance is computed; above it, clusters of points with several
/// features are represented by this many members each.
pub const SILHOUETTE_EXACT: usize = 4000;
pub const SILHOUETTE_MEMBERS: usize = 500;

/// Calinski–Harabasz and Davies–Bouldin indices of a clustering (`evalclusters`).
pub fn cluster_indices(points: &[Vec<f64>], labels: &[usize]) -> (f64, f64) {
    let n = points.len();
    let d = points.first().map(|p| p.len()).unwrap_or(0);
    let mut clusters: Vec<usize> = labels.to_vec();
    clusters.sort();
    clusters.dedup();
    let k = clusters.len();
    if k < 2 || n <= k {
        return (f64::NAN, f64::NAN);
    }
    let grand: Vec<f64> = (0..d).map(|j| points.iter().map(|p| p[j]).sum::<f64>() / n as f64).collect();
    let mut centroids = Vec::new();
    let mut scatter = Vec::new();
    let mut sizes = Vec::new();
    for &c in &clusters {
        let members: Vec<&Vec<f64>> = (0..n).filter(|&i| labels[i] == c).map(|i| &points[i]).collect();
        let m = members.len() as f64;
        let centre: Vec<f64> = (0..d).map(|j| members.iter().map(|p| p[j]).sum::<f64>() / m).collect();
        let s = members.iter().map(|p| euclidean(p, &centre)).sum::<f64>() / m;
        centroids.push(centre);
        scatter.push(s);
        sizes.push(m);
    }
    let ssb: f64 = (0..k).map(|c| sizes[c] * euclidean(&centroids[c], &grand).powi(2)).sum();
    let ssw: f64 = (0..n)
        .map(|i| {
            let c = clusters.iter().position(|v| *v == labels[i]).unwrap();
            euclidean(&points[i], &centroids[c]).powi(2)
        })
        .sum();
    let ch = (ssb / (k - 1) as f64) / (ssw / (n - k) as f64).max(1e-300);
    let db = (0..k)
        .map(|i| {
            (0..k).filter(|&j| j != i).map(|j| (scatter[i] + scatter[j]) / euclidean(&centroids[i], &centroids[j]).max(1e-300)).fold(0.0, f64::max)
        })
        .sum::<f64>()
        / k as f64;
    (ch, db)
}

/// Evaluate k-means clusterings for a range of k (`evalclusters`): rows of (k, mean silhouette, CH, DB).
pub fn evalclusters(points: &[Vec<f64>], k_range: std::ops::RangeInclusive<usize>, seed: u64) -> DspResult<Vec<(usize, f64, f64, f64)>> {
    let mut out = Vec::new();
    for k in k_range {
        if k < 2 || k >= points.len() {
            continue;
        }
        let km = crate::linalg::kmeans(points, k, 50, seed, false)?;
        let sil = silhouette(points, &km.labels);
        let mean_sil = sil.iter().sum::<f64>() / sil.len().max(1) as f64;
        let (ch, db) = cluster_indices(points, &km.labels);
        out.push((k, mean_sil, ch, db));
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// Classifiers

/// A trained classifier (`fitc*`), predicting an integer class.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Classifier {
    Knn {
        k: usize,
        points: Vec<Vec<f64>>,
        labels: Vec<usize>,
    },
    NaiveBayes {
        classes: Vec<usize>,
        priors: Vec<f64>,
        means: Vec<Vec<f64>>,
        variances: Vec<Vec<f64>>,
    },
    /// The score of a class is `weights * x + offset`.
    Lda {
        classes: Vec<usize>,
        weights: Vec<Vec<f64>>,
        offsets: Vec<f64>,
    },
    Qda {
        classes: Vec<usize>,
        priors: Vec<f64>,
        means: Vec<Vec<f64>>,
        inv_covs: Vec<Mat>,
        log_dets: Vec<f64>,
    },
    Tree {
        nodes: Vec<TreeNode>,
    },
    LinearSvm {
        weights: Vec<f64>,
        bias: f64,
        classes: [usize; 2],
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TreeNode {
    /// Feature and threshold of the split; `None` for a leaf.
    pub split: Option<(usize, f64)>,
    pub left: usize,
    pub right: usize,
    pub class: usize,
    pub n: usize,
}

fn classes_of(labels: &[usize]) -> Vec<usize> {
    let mut c = labels.to_vec();
    c.sort();
    c.dedup();
    c
}

fn majority(labels: &[usize]) -> usize {
    let classes = classes_of(labels);
    classes.iter().copied().max_by_key(|c| labels.iter().filter(|l| *l == c).count()).unwrap_or(0)
}

pub fn fit_knn(points: &[Vec<f64>], labels: &[usize], k: usize) -> DspResult<Classifier> {
    check_points(points)?;
    Ok(Classifier::Knn { k: k.max(1), points: points.to_vec(), labels: labels.to_vec() })
}

pub fn fit_naive_bayes(points: &[Vec<f64>], labels: &[usize]) -> DspResult<Classifier> {
    let d = check_points(points)?;
    let classes = classes_of(labels);
    let mut priors = Vec::new();
    let mut means = Vec::new();
    let mut variances = Vec::new();
    // no variance is taken smaller than this share of the largest one, as scikit-learn does
    let whole: Vec<f64> = (0..d).map(|j| crate::stats::variance(&points.iter().map(|p| p[j]).collect::<Vec<_>>(), 0)).collect();
    let least = (1e-9 * whole.iter().copied().fold(0.0, f64::max)).max(1e-300);
    for &c in &classes {
        let members: Vec<&Vec<f64>> = points.iter().zip(labels).filter(|(_, l)| **l == c).map(|(p, _)| p).collect();
        let m = members.len() as f64;
        priors.push(m / points.len() as f64);
        let mean: Vec<f64> = (0..d).map(|j| members.iter().map(|p| p[j]).sum::<f64>() / m).collect();
        let var: Vec<f64> = (0..d).map(|j| (members.iter().map(|p| (p[j] - mean[j]).powi(2)).sum::<f64>() / m.max(1.0)).max(least)).collect();
        means.push(mean);
        variances.push(var);
    }
    Ok(Classifier::NaiveBayes { classes, priors, means, variances })
}

/// Classes, their shares, their means, the covariance of each (if `each`) and the one of all together.
fn class_statistics(points: &[Vec<f64>], labels: &[usize], each: bool) -> DspResult<(Vec<usize>, Vec<f64>, Vec<Vec<f64>>, Vec<Mat>, Mat)> {
    let d = check_points(points)?;
    let classes = classes_of(labels);
    let mut priors = Vec::new();
    let mut means = Vec::new();
    let mut covs = Vec::new();
    let mut pooled = Mat::zeros(d, d);
    for &c in &classes {
        let members: Vec<&Vec<f64>> = points.iter().zip(labels).filter(|(_, l)| **l == c).map(|(p, _)| p).collect();
        let m = members.len() as f64;
        priors.push(m / points.len() as f64);
        let mean: Vec<f64> = (0..d).map(|j| members.iter().map(|p| p[j]).sum::<f64>() / m).collect();
        let mut cov = Mat::zeros(if each { d } else { 0 }, if each { d } else { 0 });
        let into = if each { &mut cov } else { &mut pooled };
        let mut off = vec![0.0; d];
        for p in &members {
            for (o, (v, m)) in off.iter_mut().zip(p.iter().zip(&mean)) {
                *o = v - m;
            }
            for (row, a) in into.data.chunks_exact_mut(d).zip(&off) {
                for (v, b) in row.iter_mut().zip(&off) {
                    *v += a * b;
                }
            }
        }
        if each {
            for i in 0..d * d {
                pooled.data[i] += cov.data[i];
            }
            cov.scale(1.0 / (m - 1.0).max(1.0));
            lift_diagonal(&mut cov);
            covs.push(cov);
        }
        means.push(mean);
    }
    pooled.scale(1.0 / (points.len() - classes.len()).max(1) as f64);
    lift_diagonal(&mut pooled);
    Ok((classes, priors, means, covs, pooled))
}

/// A trace of the usual variance on the diagonal lets a covariance be inverted when a feature never
/// changes. It is a share, so features in volts are treated as those in microvolts are.
fn lift_diagonal(cov: &mut Mat) {
    let d = cov.rows;
    let usual = (0..d).map(|j| cov.get(j, j)).sum::<f64>() / d.max(1) as f64;
    for j in 0..d {
        cov.set(j, j, cov.get(j, j) + (1e-9 * usual).max(1e-300));
    }
}

/// Linear discriminant analysis (`fitcdiscr`, `classify`).
pub fn fit_lda(points: &[Vec<f64>], labels: &[usize]) -> DspResult<Classifier> {
    let (classes, priors, means, _, pooled) = class_statistics(points, labels, false)?;
    let inv_cov = crate::linalg::inverse(&pooled)?;
    let weights: Vec<Vec<f64>> = means.iter().map(|m| inv_cov.mul_vec(m)).collect();
    let offsets =
        weights.iter().zip(&means).zip(&priors).map(|((w, m), p)| p.ln() - 0.5 * m.iter().zip(w).map(|(a, b)| a * b).sum::<f64>()).collect();
    Ok(Classifier::Lda { classes, weights, offsets })
}

/// Quadratic discriminant analysis (`fitcdiscr('DiscrimType','quadratic')`).
pub fn fit_qda(points: &[Vec<f64>], labels: &[usize]) -> DspResult<Classifier> {
    let (classes, priors, means, covs, _) = class_statistics(points, labels, true)?;
    let mut inv_covs = Vec::new();
    let mut log_dets = Vec::new();
    for c in &covs {
        inv_covs.push(crate::linalg::inverse(c)?);
        log_dets.push(crate::matrix::det(c)?.max(1e-300).ln());
    }
    Ok(Classifier::Qda { classes, priors, means, inv_covs, log_dets })
}

/// CART decision tree with the Gini impurity (`fitctree`).
pub fn fit_tree(points: &[Vec<f64>], labels: &[usize], max_depth: usize, min_leaf: usize) -> DspResult<Classifier> {
    let d = check_points(points)?;
    let mut nodes: Vec<TreeNode> = Vec::new();
    fn gini(labels: &[usize], idx: &[usize]) -> f64 {
        let classes = classes_of(&idx.iter().map(|&i| labels[i]).collect::<Vec<_>>());
        let n = idx.len() as f64;
        1.0 - classes.iter().map(|c| (idx.iter().filter(|&&i| labels[i] == *c).count() as f64 / n).powi(2)).sum::<f64>()
    }
    fn build(
        points: &[Vec<f64>],
        labels: &[usize],
        idx: Vec<usize>,
        depth: usize,
        max_depth: usize,
        min_leaf: usize,
        d: usize,
        nodes: &mut Vec<TreeNode>,
    ) -> usize {
        let node_labels: Vec<usize> = idx.iter().map(|&i| labels[i]).collect();
        let class = majority(&node_labels);
        let id = nodes.len();
        nodes.push(TreeNode { split: None, left: 0, right: 0, class, n: idx.len() });
        let impurity = gini(labels, &idx);
        if depth >= max_depth || idx.len() < 2 * min_leaf || impurity == 0.0 {
            return id;
        }
        let mut best: Option<(usize, f64, f64)> = None;
        let classes = classes_of(&node_labels);
        let place_of: Vec<usize> = node_labels.iter().map(|l| classes.binary_search(l).unwrap()).collect();
        let mut all = vec![0.0; classes.len()];
        for c in &place_of {
            all[*c] += 1.0;
        }
        let n = idx.len() as f64;
        for feature in 0..d {
            // one walk through the sorted values: each step takes one point from the right to the left,
            // and the sums of the squared counts, which is all that Gini needs, follow
            let mut sorted: Vec<(f64, usize)> = idx.iter().zip(&place_of).map(|(&i, c)| (points[i][feature], *c)).collect();
            sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
            let (mut on_left, mut on_right) = (vec![0.0; classes.len()], all.clone());
            let (mut left_squares, mut right_squares) = (0.0, all.iter().map(|c| c * c).sum::<f64>());
            for (k, pair) in sorted.windows(2).enumerate() {
                let c = pair[0].1;
                left_squares += 2.0 * on_left[c] + 1.0;
                right_squares -= 2.0 * on_right[c] - 1.0;
                on_left[c] += 1.0;
                on_right[c] -= 1.0;
                let (n_left, n_right) = (k as f64 + 1.0, n - k as f64 - 1.0);
                if pair[0].0 == pair[1].0 || n_left < min_leaf as f64 || n_right < min_leaf as f64 {
                    continue;
                }
                let score = (n - left_squares / n_left - right_squares / n_right) / n;
                if best.map(|(_, _, s)| score < s - 1e-12).unwrap_or(true) {
                    best = Some((feature, 0.5 * (pair[0].0 + pair[1].0), score));
                }
            }
        }
        if let Some((feature, threshold, score)) = best {
            if score < impurity - 1e-12 {
                let left: Vec<usize> = idx.iter().copied().filter(|&i| points[i][feature] <= threshold).collect();
                let right: Vec<usize> = idx.iter().copied().filter(|&i| points[i][feature] > threshold).collect();
                let l = build(points, labels, left, depth + 1, max_depth, min_leaf, d, nodes);
                let r = build(points, labels, right, depth + 1, max_depth, min_leaf, d, nodes);
                nodes[id].split = Some((feature, threshold));
                nodes[id].left = l;
                nodes[id].right = r;
            }
        }
        id
    }
    build(points, labels, (0..points.len()).collect(), 0, max_depth.max(1), min_leaf.max(1), d, &mut nodes);
    Ok(Classifier::Tree { nodes })
}

/// Linear support vector machine trained by Pegasos stochastic sub-gradient descent (`fitcsvm`
/// with a linear kernel). Two classes only; `c` is the box constraint.
pub fn fit_linear_svm(points: &[Vec<f64>], labels: &[usize], c: f64, epochs: usize, seed: u64) -> DspResult<Classifier> {
    let d = check_points(points)?;
    let classes = classes_of(labels);
    if classes.len() != 2 {
        return Err(DspError::InvalidArgument("the SVM needs exactly two classes".into()));
    }
    let n = points.len();
    let y: Vec<f64> = labels.iter().map(|l| if *l == classes[1] { 1.0 } else { -1.0 }).collect();
    let lambda = 1.0 / (c.max(1e-6) * n as f64);
    let mut w = vec![0.0; d];
    let mut b = 0.0;
    let mut rng = Rng::new(seed);
    let mut t = 0.0;
    for _ in 0..epochs.max(1) {
        for _ in 0..n {
            t += 1.0;
            let i = rng.below(n);
            let eta = 1.0 / (lambda * t);
            let margin = y[i] * (w.iter().zip(&points[i]).map(|(a, x)| a * x).sum::<f64>() + b);
            for j in 0..d {
                w[j] *= 1.0 - eta * lambda;
            }
            if margin < 1.0 {
                for j in 0..d {
                    w[j] += eta * y[i] * points[i][j];
                }
                b += eta * y[i];
            }
        }
    }
    Ok(Classifier::LinearSvm { weights: w, bias: b, classes: [classes[0], classes[1]] })
}

impl Classifier {
    pub fn predict(&self, x: &[f64]) -> usize {
        match self {
            Classifier::Knn { k, points, labels } => {
                let mut dist: Vec<(f64, usize)> = points.iter().map(|p| euclidean(p, x)).zip(0..).collect();
                let nearer = |a: &(f64, usize), b: &(f64, usize)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
                if *k < dist.len() {
                    dist.select_nth_unstable_by(*k, nearer);
                    dist.truncate(*k);
                }
                dist.sort_by(nearer);
                let nearest: Vec<usize> = dist.iter().map(|(_, i)| labels[*i]).collect();
                majority(&nearest)
            }
            Classifier::NaiveBayes { classes, priors, means, variances } => {
                let scores: Vec<f64> = (0..classes.len())
                    .map(|c| {
                        priors[c].ln()
                            + (0..x.len())
                                .map(|j| -0.5 * ((x[j] - means[c][j]).powi(2) / variances[c][j] + (2.0 * PI * variances[c][j]).ln()))
                                .sum::<f64>()
                    })
                    .collect();
                classes[argmax(&scores)]
            }
            Classifier::Lda { classes, weights, offsets } => {
                let scores: Vec<f64> = weights.iter().zip(offsets).map(|(w, o)| w.iter().zip(x).map(|(a, b)| a * b).sum::<f64>() + o).collect();
                classes[argmax(&scores)]
            }
            Classifier::Qda { classes, priors, means, inv_covs, log_dets } => {
                let scores: Vec<f64> = (0..classes.len())
                    .map(|c| {
                        let d = x.len();
                        let diff: Vec<f64> = (0..d).map(|j| x[j] - means[c][j]).collect();
                        let md = inv_covs[c].mul_vec(&diff);
                        let q: f64 = (0..d).map(|j| diff[j] * md[j]).sum();
                        -0.5 * q - 0.5 * log_dets[c] + priors[c].ln()
                    })
                    .collect();
                classes[argmax(&scores)]
            }
            Classifier::Tree { nodes } => {
                let mut id = 0;
                loop {
                    let node = &nodes[id];
                    match node.split {
                        Some((f, t)) => id = if x[f] <= t { node.left } else { node.right },
                        None => return node.class,
                    }
                }
            }
            Classifier::LinearSvm { weights, bias, classes } => {
                let s: f64 = weights.iter().zip(x).map(|(w, v)| w * v).sum::<f64>() + bias;
                if s >= 0.0 { classes[1] } else { classes[0] }
            }
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Classifier::Knn { .. } => "knn",
            Classifier::NaiveBayes { .. } => "naive_bayes",
            Classifier::Lda { .. } => "lda",
            Classifier::Qda { .. } => "qda",
            Classifier::Tree { .. } => "tree",
            Classifier::LinearSvm { .. } => "linear_svm",
        }
    }
}

fn argmax(v: &[f64]) -> usize {
    (0..v.len()).max_by(|a, b| v[*a].by_value(&v[*b])).unwrap_or(0)
}

/// Train a classifier by name: "knn", "naive_bayes", "lda", "qda", "tree", "svm".
pub fn fit_classifier(kind: &str, points: &[Vec<f64>], labels: &[usize], parameter: f64, seed: u64) -> DspResult<Classifier> {
    match kind.trim().to_ascii_lowercase().as_str() {
        "knn" => fit_knn(points, labels, parameter.max(1.0) as usize),
        "naive_bayes" | "nb" | "bayes" => fit_naive_bayes(points, labels),
        "lda" | "linear" | "discriminant" => fit_lda(points, labels),
        "qda" | "quadratic" => fit_qda(points, labels),
        "tree" | "cart" => fit_tree(points, labels, parameter.max(1.0) as usize, 1),
        "svm" | "linear_svm" => fit_linear_svm(points, labels, parameter.max(1e-3), 50, seed),
        other => Err(DspError::InvalidArgument(format!("unknown classifier '{other}'"))),
    }
}

/// Confusion matrix (rows = true class, columns = predicted) over the sorted class list.
pub fn confusion_matrix(truth: &[usize], predicted: &[usize]) -> (Vec<usize>, Vec<Vec<usize>>) {
    let mut classes: Vec<usize> = truth.iter().chain(predicted.iter()).copied().collect();
    classes.sort();
    classes.dedup();
    let mut m = vec![vec![0usize; classes.len()]; classes.len()];
    for (t, p) in truth.iter().zip(predicted) {
        let i = classes.iter().position(|c| c == t).unwrap();
        let j = classes.iter().position(|c| c == p).unwrap();
        m[i][j] += 1;
    }
    (classes, m)
}

/// k-fold cross-validated accuracy with optional grouping (rows of the same group never split).
pub fn cross_validate(
    kind: &str,
    points: &[Vec<f64>],
    labels: &[usize],
    groups: Option<&[String]>,
    folds: usize,
    parameter: f64,
    seed: u64,
) -> DspResult<(f64, Vec<usize>)> {
    let n = points.len();
    let folds = folds.max(2).min(n);
    let fold_of: Vec<usize> = match groups {
        Some(g) => {
            let mut names: Vec<String> = g.to_vec();
            names.sort();
            names.dedup();
            let mut rng = Rng::new(seed);
            let mut assignment: Vec<usize> = (0..names.len()).map(|i| i % folds).collect();
            for i in (1..assignment.len()).rev() {
                let j = rng.below(i + 1);
                assignment.swap(i, j);
            }
            g.iter().map(|s| assignment[names.iter().position(|t| t == s).unwrap()]).collect()
        }
        None => {
            let mut rng = Rng::new(seed);
            let mut order: Vec<usize> = (0..n).collect();
            for i in (1..n).rev() {
                let j = rng.below(i + 1);
                order.swap(i, j);
            }
            let mut f = vec![0; n];
            for (rank, &i) in order.iter().enumerate() {
                f[i] = rank % folds;
            }
            f
        }
    };
    let mut predicted = vec![0usize; n];
    for fold in 0..folds {
        let train: Vec<usize> = (0..n).filter(|&i| fold_of[i] != fold).collect();
        let test: Vec<usize> = (0..n).filter(|&i| fold_of[i] == fold).collect();
        if train.is_empty() || test.is_empty() {
            continue;
        }
        let tp: Vec<Vec<f64>> = train.iter().map(|&i| points[i].clone()).collect();
        let tl: Vec<usize> = train.iter().map(|&i| labels[i]).collect();
        let model = fit_classifier(kind, &tp, &tl, parameter, seed)?;
        for &i in &test {
            predicted[i] = model.predict(&points[i]);
        }
    }
    let correct = predicted.iter().zip(labels).filter(|(p, l)| p == l).count();
    Ok((correct as f64 / n as f64, predicted))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blobs(seed: u64) -> (Vec<Vec<f64>>, Vec<usize>) {
        let mut rng = Rng::new(seed);
        let mut pts = Vec::new();
        let mut labels = Vec::new();
        let centres = [(0.0, 0.0), (6.0, 0.0), (0.0, 6.0)];
        for (c, (cx, cy)) in centres.iter().enumerate() {
            for _ in 0..30 {
                pts.push(vec![cx + rng.normal() * 0.7, cy + rng.normal() * 0.7]);
                labels.push(c);
            }
        }
        (pts, labels)
    }

    fn agreement(a: &[usize], b: &[usize]) -> f64 {
        // best label permutation match for three clusters
        let perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
        perms.iter().map(|p| a.iter().zip(b).filter(|(x, y)| p[**x] == **y).count() as f64 / a.len() as f64).fold(0.0, f64::max)
    }

    #[test]
    fn clustering_methods_recover_blobs() {
        let (pts, labels) = blobs(1);
        let (km_labels, medoids, _) = kmedoids(&pts, 3, 20, 2).unwrap();
        assert_eq!(medoids.len(), 3);
        assert!(agreement(&km_labels, &labels) > 0.95);
        for method in [Linkage::Single, Linkage::Complete, Linkage::Average, Linkage::Ward] {
            let merges = linkage(&pts, method).unwrap();
            assert_eq!(merges.len(), pts.len() - 1);
            let cut = cut_tree(&merges, pts.len(), 3);
            assert!(agreement(&cut, &labels) > 0.95, "{method:?}");
        }
        let merges = linkage(&pts, Linkage::Average).unwrap();
        assert!(cophenetic_correlation(&pts, &merges) > 0.7);
        assert_eq!(dendrogram_order(&merges, pts.len()).len(), pts.len());
        let (db_labels, n_clusters) = dbscan(&pts, 1.2, 4).unwrap();
        assert_eq!(n_clusters, 3, "{db_labels:?}");
        let gmm = fitgmdist(&pts, 3, 100, 3, 1e-6).unwrap();
        let gmm_labels: Vec<usize> = pts.iter().map(|p| gmm.cluster(p)).collect();
        assert!(agreement(&gmm_labels, &labels) > 0.95);
        assert!(gmm.weights.iter().all(|w| (w - 1.0 / 3.0).abs() < 0.1));
        let (coords, eig) = cmdscale(&pts, 2).unwrap();
        assert_eq!(coords.len(), pts.len());
        assert!(eig[0] > eig[1] && eig[1] > 0.0);
        // distances preserved by the embedding
        let d_orig = euclidean(&pts[0], &pts[40]);
        let d_mds = euclidean(&coords[0], &coords[40]);
        assert!((d_orig - d_mds).abs() < 1e-6);
        let sil = silhouette(&pts, &labels);
        assert!(sil.iter().sum::<f64>() / sil.len() as f64 > 0.7);
        let (ch, db) = cluster_indices(&pts, &labels);
        assert!(ch > 100.0 && db < 0.5);
        let evals = evalclusters(&pts, 2..=4, 1).unwrap();
        let best = evals.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
        assert_eq!(best.0, 3);
    }

    #[test]
    fn classifiers_separate_blobs() {
        let (pts, labels) = blobs(4);
        for kind in ["knn", "naive_bayes", "lda", "qda", "tree"] {
            let (acc, _) = cross_validate(kind, &pts, &labels, None, 5, 3.0, 1).unwrap();
            assert!(acc > 0.95, "{kind} accuracy {acc}");
        }
        let two: Vec<usize> = labels.iter().map(|l| if *l == 0 { 0 } else { 1 }).collect();
        let (acc, pred) = cross_validate("svm", &pts, &two, None, 5, 1.0, 1).unwrap();
        assert!(acc > 0.95, "svm accuracy {acc}");
        let (classes, cm) = confusion_matrix(&two, &pred);
        assert_eq!(classes, vec![0, 1]);
        assert_eq!(cm[0][0] + cm[0][1], 30);
        let groups: Vec<String> = (0..pts.len()).map(|i| format!("g{}", i % 9)).collect();
        let (acc_g, _) = cross_validate("lda", &pts, &labels, Some(&groups), 3, 0.0, 2).unwrap();
        assert!(acc_g > 0.9);
    }

    /// The definition of the silhouette, one pair after the other.
    fn silhouette_by_pairs(points: &[Vec<f64>], labels: &[usize]) -> Vec<f64> {
        let far = |i: usize, c: usize| {
            let d: Vec<f64> = (0..points.len()).filter(|j| labels[*j] == c && *j != i).map(|j| euclidean(&points[i], &points[j])).collect();
            (!d.is_empty()).then(|| d.iter().sum::<f64>() / d.len() as f64)
        };
        (0..points.len())
            .map(|i| {
                let b = (0..4).filter(|c| *c != labels[i]).filter_map(|c| far(i, c)).fold(f64::INFINITY, f64::min);
                far(i, labels[i]).map_or(0.0, |a| (b - a) / b.max(a))
            })
            .collect()
    }

    #[test]
    fn fast_silhouettes_follow_the_definition() {
        let mut seed = 7u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for dims in [1, 3] {
            let labels: Vec<usize> = (0..300).map(|i| if i == 0 { 3 } else { i % 3 }).collect();
            let points: Vec<Vec<f64>> = labels.iter().map(|l| (0..dims).map(|_| (5.0 * (*l as f64 + rnd())).round() / 4.0).collect()).collect();
            for (fast, slow) in silhouette(&points, &labels).iter().zip(silhouette_by_pairs(&points, &labels)) {
                assert!((fast - slow).abs() < 1e-9, "{fast} {slow}");
            }
        }
        // a large cloud is measured against some of its members: the mean hardly changes
        let labels: Vec<usize> = (0..2 * SILHOUETTE_EXACT).map(|i| i % 2).collect();
        let points: Vec<Vec<f64>> = labels.iter().map(|l| vec![*l as f64 + rnd(), rnd()]).collect();
        let whole = silhouette(&points, &labels);
        let part = silhouette_by_pairs(&points[..2000], &labels[..2000]);
        assert!((crate::stats::mean(&whole) - crate::stats::mean(&part)).abs() < 0.02);
    }
}
