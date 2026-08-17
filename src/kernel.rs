use ndarray::Array2;
use crate::kde;

pub fn infer(vec: &[f64]) -> f64 {
    let mut sorted: Vec<f64> = vec.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = sorted.len();

    let mut d: Option<f64> = None;

    // Upper level search: KDE-based gap detection
    if n > 2 {
        if let Some(gap) = kde::find_gap_smooth(&sorted) {
            let max_below = sorted
                .iter()
                .copied()
                .filter(|&x| x <= gap)
                .fold(f64::NEG_INFINITY, f64::max);
            if max_below == f64::NEG_INFINITY {
                d = Some(gap);
            } else if max_below == 0.0 {
                d = Some(gap);
            } else {
                d = Some(max_below);
            }
        }
    }

    // Lower level search: diff-based heuristic
    if d.is_none() {
        let diff_vec: Vec<f64> = sorted.windows(2).map(|w| w[1] - w[0]).collect();
        let positive_diffs: Vec<f64> = diff_vec.iter().copied().filter(|&x| x > 0.0).collect();

        let unique_positive: Vec<f64> = {
            let mut u = positive_diffs.clone();
            u.sort_by(|a, b| a.partial_cmp(b).unwrap());
            u.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
            u
        };
        if unique_positive.len() == 1 {
            d = Some((sorted.iter().sum::<f64>() / sorted.len() as f64).ceil());
        } else {
            let max_idx = diff_vec
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
                .unwrap()
                .0;
            if sorted[max_idx] == 0.0 {
                let first_positive = sorted.iter().copied().find(|&x| x > 0.0);
                d = Some(match first_positive {
                    Some(fp) => (sorted[max_idx] + fp) / 2.0,
                    None => 0.0,
                });
            } else {
                d = Some(sorted[max_idx]);
            }
        }
    }

    d.unwrap_or(1.0)
}

pub fn kernel_matrix(dist: &Array2<f64>) -> Array2<f64> {
    let n = dist.nrows();
    let mut epsilon = vec![0.0_f64; n];
    for i in 0..n {
        let row: Vec<f64> = dist.row(i).to_vec();
        epsilon[i] = infer(&row);
    }

    let mut krnl = Array2::<f64>::ones((n, n));
    for i in 0..n {
        for j in (i + 1)..n {
            let d = dist[[i, j]];
            let ep = epsilon[i] * epsilon[j];
            let val = if ep == 0.0 {
                if d == 0.0 { 1.0 } else { 0.0 }
            } else {
                (-d * d / ep).exp()
            };
            let val = if val.is_nan() { 1.0 } else { val };
            krnl[[i, j]] = val;
            krnl[[j, i]] = val;
        }
    }
    krnl
}

pub fn make_affinity(dist: &Array2<f64>, kernel: &Array2<f64>, threshold: f64) -> Array2<f64> {
    let mut aff = kernel.clone();
    let n = dist.nrows();
    for i in 0..n {
        for j in 0..n {
            if dist[[i, j]] > threshold {
                aff[[i, j]] = 0.0;
            }
        }
    }
    aff
}

pub fn make_affinity_auto(dist: &Array2<f64>, kernel: &Array2<f64>) -> (Array2<f64>, f64) {
    let n = dist.nrows();
    let mut max_nn_dist = 0.0_f64;
    for i in 0..n {
        let mut min_pos = f64::INFINITY;
        for j in 0..n {
            if i != j && dist[[i, j]] > 0.0 && dist[[i, j]] < min_pos {
                min_pos = dist[[i, j]];
            }
        }
        if min_pos.is_finite() && min_pos > max_nn_dist {
            max_nn_dist = min_pos;
        }
    }
    (make_affinity(dist, kernel, max_nn_dist), max_nn_dist)
}

pub fn laplacian_matrix(affinity: &Array2<f64>) -> Array2<f64> {
    let n = affinity.nrows();
    let mut lap = Array2::<f64>::zeros((n, n));
    for i in 0..n {
        let degree: f64 = affinity.row(i).sum();
        for j in 0..n {
            if i == j {
                lap[[i, i]] = degree - affinity[[i, i]];
            } else {
                lap[[i, j]] = -affinity[[i, j]];
            }
        }
    }
    lap
}

pub fn is_diagonal(mat: &Array2<f64>) -> bool {
    let n = mat.nrows();
    for i in 0..n {
        for j in 0..n {
            if i != j && mat[[i, j]] != 0.0 {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::array;

    #[test]
    fn test_infer_simple() {
        let vec = vec![0.0, 1.0, 2.0, 3.0, 10.0, 11.0, 12.0];
        let eps = infer(&vec);
        assert!(eps > 0.0, "epsilon should be positive");
    }

    #[test]
    fn test_kernel_matrix_identical() {
        let dist = array![[0.0, 0.0], [0.0, 0.0]];
        let k = kernel_matrix(&dist);
        assert_eq!(k[[0, 0]], 1.0);
        assert_eq!(k[[0, 1]], 1.0);
        assert_eq!(k[[1, 0]], 1.0);
    }

    #[test]
    fn test_laplacian() {
        // Simple affinity: fully connected with weight 1
        let aff = array![[1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let lap = laplacian_matrix(&aff);
        // Row sums of Laplacian should be 0
        for i in 0..3 {
            let row_sum: f64 = lap.row(i).sum();
            assert!(row_sum.abs() < 1e-10, "Row {} sum = {}", i, row_sum);
        }
    }

    #[test]
    fn test_make_affinity() {
        let dist = array![[0.0, 2.0, 5.0], [2.0, 0.0, 3.0], [5.0, 3.0, 0.0]];
        let kernel = array![[1.0, 0.8, 0.1], [0.8, 1.0, 0.5], [0.1, 0.5, 1.0]];
        let aff = make_affinity(&dist, &kernel, 3.0);
        assert_eq!(aff[[0, 1]], 0.8); // dist 2 <= 3
        assert_eq!(aff[[0, 2]], 0.0); // dist 5 > 3
        assert_eq!(aff[[1, 2]], 0.5); // dist 3 <= 3
    }
}
