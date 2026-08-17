use ndarray::Array2;
use crate::kde;

#[link(name = "openblas")]
extern "C" {
    fn dsyevd_(
        jobz: *const u8,
        uplo: *const u8,
        n: *const i32,
        a: *mut f64,
        lda: *const i32,
        w: *mut f64,
        work: *mut f64,
        lwork: *const i32,
        iwork: *mut i32,
        liwork: *const i32,
        info: *mut i32,
    );
}

fn eigh(mat: &Array2<f64>) -> Option<(Vec<f64>, Array2<f64>)> {
    let n = mat.nrows() as i32;
    // LAPACK expects column-major; ndarray default is row-major.
    // For a symmetric matrix, transpose == itself, so we can just copy.
    let mut a: Vec<f64> = vec![0.0; (n * n) as usize];
    for i in 0..n as usize {
        for j in 0..n as usize {
            a[j * n as usize + i] = mat[[i, j]]; // column-major
        }
    }
    let mut w = vec![0.0_f64; n as usize];

    // Workspace query
    let mut work_query = [0.0_f64; 1];
    let mut iwork_query = [0_i32; 1];
    let mut info = 0_i32;
    let lwork_query = -1_i32;
    let liwork_query = -1_i32;

    unsafe {
        dsyevd_(
            b"V".as_ptr(), b"U".as_ptr(),
            &n, a.as_mut_ptr(), &n, w.as_mut_ptr(),
            work_query.as_mut_ptr(), &lwork_query,
            iwork_query.as_mut_ptr(), &liwork_query,
            &mut info,
        );
    }
    if info != 0 { return None; }

    let lwork = work_query[0] as i32;
    let liwork = iwork_query[0];
    let mut work = vec![0.0_f64; lwork as usize];
    let mut iwork = vec![0_i32; liwork as usize];

    unsafe {
        dsyevd_(
            b"V".as_ptr(), b"U".as_ptr(),
            &n, a.as_mut_ptr(), &n, w.as_mut_ptr(),
            work.as_mut_ptr(), &lwork,
            iwork.as_mut_ptr(), &liwork,
            &mut info,
        );
    }
    if info != 0 { return None; }

    // Convert column-major eigenvectors back to row-major Array2
    let n_usize = n as usize;
    let mut eigvecs = Array2::<f64>::zeros((n_usize, n_usize));
    for i in 0..n_usize {
        for j in 0..n_usize {
            eigvecs[[i, j]] = a[j * n_usize + i];
        }
    }

    Some((w, eigvecs))
}

pub fn range_a_to_b(x: &[f64], a: f64, b: f64) -> Vec<f64> {
    let min = x.iter().cloned().fold(f64::INFINITY, f64::min);
    let max = x.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let range = max - min;
    if range == 0.0 {
        return vec![a; x.len()];
    }
    x.iter().map(|&v| (b - a) * (v - min) / range + a).collect()
}

pub struct EigenResult {
    pub k: usize,
    pub eigenvectors_k: Array2<f64>,
    pub eigenvalues_scaled: Vec<f64>,
}

pub fn eigendecompose_and_determine_k(laplacian: &Array2<f64>) -> Option<EigenResult> {
    let n = laplacian.nrows();

    let (eigenvalues, eigenvectors) = eigh(laplacian)?;

    let eigen_vals: Vec<f64> = eigenvalues;

    // Rescale to [0, 1]
    let eigen_vals_scaled = range_a_to_b(&eigen_vals, 0.0, 1.0);

    // Check if all zero
    if eigen_vals_scaled.iter().all(|&v| v == 0.0) {
        return None;
    }

    // k upper bound via density peak
    let k_up = if eigen_vals_scaled.len() >= 2 {
        let (grid, y) = kde::density(&eigen_vals_scaled, 512, None, None);
        let peak_idx = y
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .map(|(i, _)| i)
            .unwrap();
        let peak_x = grid[peak_idx];
        let count_below = eigen_vals_scaled.iter().filter(|&&v| v < peak_x).count();
        let k_up = count_below + 1;
        if k_up <= 2 { n } else { k_up }
    } else {
        n
    };

    // k determination via eigengap on log-eigenvalues
    let log_diffs: Vec<f64> = (1..k_up)
        .map(|i| {
            let curr = eigen_vals_scaled[i];
            let prev = eigen_vals_scaled[i - 1];
            if curr <= 0.0 || prev <= 0.0 {
                f64::NAN
            } else {
                curr.log10() - prev.log10()
            }
        })
        .collect();

    let nas = log_diffs
        .iter()
        .take_while(|v| v.is_nan() || v.is_infinite())
        .count();

    let k = if nas == log_diffs.len() {
        nas + 1
    } else {
        let max_idx = log_diffs[nas..]
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap_or(std::cmp::Ordering::Equal))
            .map(|(i, _)| i)
            .unwrap_or(0);
        nas + max_idx + 1
    };

    let k = k.min(n);

    if k >= n {
        return None;
    }

    // Pick k smallest eigenvectors (first k columns since dsyevd returns ascending)
    let eigvecs_k = eigenvectors.slice(ndarray::s![.., ..k]).to_owned();

    Some(EigenResult {
        k,
        eigenvectors_k: eigvecs_k,
        eigenvalues_scaled: eigen_vals_scaled,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_range_a_to_b() {
        let x = vec![1.0, 2.0, 3.0, 4.0, 5.0];
        let scaled = range_a_to_b(&x, 0.0, 1.0);
        assert!((scaled[0] - 0.0).abs() < 1e-10);
        assert!((scaled[4] - 1.0).abs() < 1e-10);
        assert!((scaled[2] - 0.5).abs() < 1e-10);
    }

    #[test]
    fn test_range_constant() {
        let x = vec![3.0, 3.0, 3.0];
        let scaled = range_a_to_b(&x, 0.0, 1.0);
        assert!(scaled.iter().all(|&v| v == 0.0));
    }

    #[test]
    fn test_eigh_identity() {
        let mat = Array2::<f64>::eye(3);
        let (vals, _vecs) = eigh(&mat).unwrap();
        for v in &vals {
            assert!((*v - 1.0).abs() < 1e-10);
        }
    }

    #[test]
    fn test_eigh_simple_symmetric() {
        let mat = ndarray::array![[2.0, 1.0], [1.0, 2.0]];
        let (vals, _vecs) = eigh(&mat).unwrap();
        // Eigenvalues of [[2,1],[1,2]] are 1 and 3
        assert!((vals[0] - 1.0).abs() < 1e-10);
        assert!((vals[1] - 3.0).abs() < 1e-10);
    }
}
