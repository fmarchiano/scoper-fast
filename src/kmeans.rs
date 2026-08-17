use ndarray::{Array1, Array2};
use rand::seq::SliceRandom;
use rand::SeedableRng;
use rand_pcg::Pcg64;

pub fn kmeans(
    data: &Array2<f64>,
    k: usize,
    iter_max: usize,
    nstart: usize,
    seed: u64,
) -> Vec<usize> {
    let n = data.nrows();
    assert!(k >= 1 && k <= n, "k must be between 1 and n");

    let mut rng = Pcg64::seed_from_u64(seed);
    let mut best_assignments: Option<Vec<usize>> = None;
    let mut best_wcss = f64::INFINITY;
    let indices: Vec<usize> = (0..n).collect();

    for _ in 0..nstart {
        let mut chosen = indices.clone();
        chosen.shuffle(&mut rng);
        chosen.truncate(k);

        let mut centers: Vec<Array1<f64>> =
            chosen.iter().map(|&i| data.row(i).to_owned()).collect();

        let mut assignments = vec![0usize; n];

        for _ in 0..iter_max {
            let mut changed = false;

            // Assignment step
            for i in 0..n {
                let point = data.row(i);
                let mut best_c = 0;
                let mut best_d = f64::INFINITY;
                for (c, center) in centers.iter().enumerate() {
                    let d = squared_dist(&point, center);
                    if d < best_d {
                        best_d = d;
                        best_c = c;
                    }
                }
                if assignments[i] != best_c {
                    assignments[i] = best_c;
                    changed = true;
                }
            }

            // Update step
            let mut counts = vec![0usize; k];
            let ndim = data.ncols();
            let mut sums = vec![Array1::<f64>::zeros(ndim); k];

            for i in 0..n {
                let c = assignments[i];
                counts[c] += 1;
                sums[c] += &data.row(i);
            }

            for c in 0..k {
                if counts[c] > 0 {
                    centers[c] = &sums[c] / counts[c] as f64;
                } else {
                    // Re-initialize empty cluster: pick point farthest from its center
                    let mut worst_i = 0;
                    let mut worst_d = -1.0;
                    for i in 0..n {
                        let d = squared_dist(&data.row(i), &centers[assignments[i]]);
                        if d > worst_d {
                            worst_d = d;
                            worst_i = i;
                        }
                    }
                    centers[c] = data.row(worst_i).to_owned();
                    assignments[worst_i] = c;
                }
            }

            if !changed {
                break;
            }
        }

        let wcss = compute_wcss(data, &assignments, &centers);
        if wcss < best_wcss {
            best_wcss = wcss;
            best_assignments = Some(assignments);
        }
    }

    // Convert to 1-indexed
    best_assignments
        .unwrap()
        .into_iter()
        .map(|c| c + 1)
        .collect()
}

fn squared_dist(a: &ndarray::ArrayView1<f64>, b: &Array1<f64>) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(&x, &y)| (x - y) * (x - y))
        .sum()
}

fn compute_wcss(data: &Array2<f64>, assignments: &[usize], centers: &[Array1<f64>]) -> f64 {
    let mut wcss = 0.0;
    for i in 0..data.nrows() {
        wcss += squared_dist(&data.row(i), &centers[assignments[i]]);
    }
    wcss
}

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::array;

    fn two_blobs() -> Array2<f64> {
        // Two well-separated clusters: around (0,0) and (10,10)
        array![
            [0.0, 0.0],
            [0.1, 0.1],
            [0.2, -0.1],
            [-0.1, 0.2],
            [10.0, 10.0],
            [10.1, 9.9],
            [9.9, 10.1],
            [10.2, 10.2],
        ]
    }

    #[test]
    fn test_two_clusters() {
        let data = two_blobs();
        let assignments = kmeans(&data, 2, 100, 10, 42);

        // All points in the first blob should share a cluster
        assert_eq!(assignments[0], assignments[1]);
        assert_eq!(assignments[0], assignments[2]);
        assert_eq!(assignments[0], assignments[3]);

        // All points in the second blob should share a cluster
        assert_eq!(assignments[4], assignments[5]);
        assert_eq!(assignments[4], assignments[6]);
        assert_eq!(assignments[4], assignments[7]);

        // The two blobs should be in different clusters
        assert_ne!(assignments[0], assignments[4]);
    }

    #[test]
    fn test_k1_all_same() {
        let data = two_blobs();
        let assignments = kmeans(&data, 1, 100, 5, 42);
        assert!(assignments.iter().all(|&c| c == 1));
    }

    #[test]
    fn test_k_equals_n_all_different() {
        let data = two_blobs();
        let n = data.nrows();
        let assignments = kmeans(&data, n, 100, 5, 42);
        let mut unique: Vec<usize> = assignments.clone();
        unique.sort();
        unique.dedup();
        assert_eq!(unique.len(), n);
    }

    #[test]
    fn test_wcss_decreases_with_restarts() {
        let data = two_blobs();

        // With 1 restart we might get unlucky; with many restarts we should
        // converge to the global optimum. We test that the WCSS from many
        // restarts is <= WCSS from 1 restart (over several seeds to avoid
        // the rare case where 1 restart happens to be optimal).
        let mut fewer_better = 0;
        for seed in 0..20u64 {
            let a1 = kmeans(&data, 2, 100, 1, seed);
            let a10 = kmeans(&data, 2, 100, 10, seed);

            let wcss = |assignments: &[usize], data: &Array2<f64>| -> f64 {
                // Recompute centers and WCSS
                let k = *assignments.iter().max().unwrap();
                let ndim = data.ncols();
                let mut centers = vec![Array1::<f64>::zeros(ndim); k];
                let mut counts = vec![0usize; k];
                for (i, &c) in assignments.iter().enumerate() {
                    let c0 = c - 1;
                    counts[c0] += 1;
                    centers[c0] += &data.row(i);
                }
                for c in 0..k {
                    if counts[c] > 0 {
                        centers[c] /= counts[c] as f64;
                    }
                }
                let mut w = 0.0;
                for (i, &c) in assignments.iter().enumerate() {
                    w += squared_dist(&data.row(i), &centers[c - 1]);
                }
                w
            };

            let w1 = wcss(&a1, &data);
            let w10 = wcss(&a10, &data);
            if w10 <= w1 {
                fewer_better += 1;
            }
        }
        // More restarts should be at least as good in the vast majority of cases
        assert!(fewer_better >= 18, "more restarts should generally yield <= WCSS");
    }

    #[test]
    fn test_assignments_are_1_indexed() {
        let data = two_blobs();
        let assignments = kmeans(&data, 3, 100, 5, 42);
        assert!(assignments.iter().all(|&c| c >= 1));
    }
}
