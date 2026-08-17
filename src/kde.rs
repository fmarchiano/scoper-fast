use std::f64::consts::PI;
use rustfft::{FftPlanner, num_complex::Complex};

/// Silverman's rule-of-thumb bandwidth, matching R's `bw.nrd0`.
pub fn bw_nrd0(x: &[f64]) -> f64 {
    let n = x.len();
    assert!(n >= 2, "bw_nrd0 requires at least 2 data points");

    let mut sorted = x.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let mean = sorted.iter().sum::<f64>() / n as f64;
    let var = sorted.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / (n - 1) as f64;
    let hi = var.sqrt();

    let q1 = quantile_type7(&sorted, 0.25);
    let q3 = quantile_type7(&sorted, 0.75);
    let iqr = q3 - q1;

    let mut lo = hi.min(iqr / 1.34);
    if lo == 0.0 {
        lo = hi;
    }
    if lo == 0.0 {
        lo = sorted[0].abs();
    }
    if lo == 0.0 {
        lo = 1.0;
    }

    0.9 * lo * (n as f64).powf(-0.2)
}

/// Type-7 quantile (R's default).
fn quantile_type7(sorted: &[f64], p: f64) -> f64 {
    let n = sorted.len();
    let index = 1.0 + (n - 1) as f64 * p;
    let j = index.floor() as usize;
    let h = index - j as f64;
    if j >= n {
        return sorted[n - 1];
    }
    sorted[j - 1] + h * (sorted[j] - sorted[j - 1])
}

/// Linear binning: distribute data points onto an equally-spaced grid.
/// Each point contributes to its two nearest bins proportionally.
/// Returns a vector of n_grid bin counts (weights).
fn linear_binning(x: &[f64], n_grid: usize, from: f64, to: f64) -> Vec<f64> {
    let mut bins = vec![0.0_f64; n_grid];
    let delta = (to - from) / (n_grid - 1) as f64;

    for &xi in x {
        let pos = (xi - from) / delta;
        let lo = pos.floor() as isize;
        let hi = lo + 1;
        let frac = pos - lo as f64;

        if lo >= 0 && (lo as usize) < n_grid {
            bins[lo as usize] += 1.0 - frac;
        }
        if hi >= 0 && (hi as usize) < n_grid {
            bins[hi as usize] += frac;
        }
    }

    bins
}

/// Gaussian kernel density estimation matching R's `density()` using
/// FFT-based binned convolution (linear binning + FFT).
///
/// Returns `(grid_x, density_y)` with `n_grid` equally-spaced evaluation points.
/// When `from`/`to` are `None`, uses `min(x) - 3*bw` and `max(x) + 3*bw` (R's default).
pub fn density(
    x: &[f64],
    n_grid: usize,
    from: Option<f64>,
    to: Option<f64>,
) -> (Vec<f64>, Vec<f64>) {
    let n = x.len();
    assert!(n >= 2, "density requires at least 2 data points");
    assert!(n_grid >= 2, "n_grid must be at least 2");

    let bw = bw_nrd0(x);

    let x_min = x.iter().cloned().fold(f64::INFINITY, f64::min);
    let x_max = x.iter().cloned().fold(f64::NEG_INFINITY, f64::max);

    let from = from.unwrap_or(x_min - 3.0 * bw);
    let to = to.unwrap_or(x_max + 3.0 * bw);

    let grid_delta = (to - from) / (n_grid - 1) as f64;
    let grid: Vec<f64> = (0..n_grid).map(|j| from + j as f64 * grid_delta).collect();

    // Step 1: Linear binning
    let bins = linear_binning(x, n_grid, from, to);

    // Step 2: Build Gaussian kernel on the same grid spacing
    // R evaluates the kernel at distances 0, ±delta, ±2*delta, ..., ±(n_grid-1)*delta
    // and wraps them for circular convolution
    let m = 2 * n_grid; // zero-padded length for linear (non-circular) convolution
    let mut kappa = vec![Complex::new(0.0, 0.0); m];
    for j in 0..n_grid {
        let u = j as f64 * grid_delta / bw;
        let val = (-0.5 * u * u).exp() / (bw * (2.0 * PI).sqrt());
        kappa[j] = Complex::new(val, 0.0);
        if j > 0 {
            kappa[m - j] = Complex::new(val, 0.0); // symmetric wrap
        }
    }

    // Step 3: Zero-pad bins
    let mut bins_padded = vec![Complex::new(0.0, 0.0); m];
    for j in 0..n_grid {
        bins_padded[j] = Complex::new(bins[j], 0.0);
    }

    // Step 4: FFT convolution
    let mut planner = FftPlanner::new();
    let fft = planner.plan_fft_forward(m);
    let ifft = planner.plan_fft_inverse(m);

    fft.process(&mut bins_padded);
    fft.process(&mut kappa);

    // Multiply in frequency domain
    let mut product: Vec<Complex<f64>> = bins_padded
        .iter()
        .zip(kappa.iter())
        .map(|(a, b)| a * b)
        .collect();

    // Inverse FFT
    ifft.process(&mut product);

    // Step 5: Extract result and normalize
    // rustfft doesn't normalize, so divide by m
    // Also normalize by n (number of data points) to get a proper density
    let scale = 1.0 / (m as f64 * n as f64);
    let density: Vec<f64> = product[..n_grid]
        .iter()
        .map(|c| (c.re * scale).max(0.0))
        .collect();

    // Normalize so density integrates to 1
    let integral: f64 = grid_delta
        * (0.5 * density[0]
            + density[1..density.len() - 1].iter().sum::<f64>()
            + 0.5 * density[density.len() - 1]);
    let density = if integral > 0.0 {
        density.iter().map(|&d| d / integral).collect()
    } else {
        density
    };

    (grid, density)
}

fn sign(v: f64) -> f64 {
    if v > 0.0 {
        1.0
    } else if v < 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// Find the deepest valley (local minimum with the lowest density) in the
/// density curve of `vec`. Returns the x-coordinate of that minimum, or
/// `None` if no local minimum exists.
pub fn find_gap_smooth(vec: &[f64]) -> Option<f64> {
    if vec.len() < 2 {
        return None;
    }

    let (grid, y) = density(vec, 512, None, None);

    // diff(y)
    let dy: Vec<f64> = y.windows(2).map(|w| w[1] - w[0]).collect();

    // sign(diff(y))
    let sdy: Vec<f64> = dy.iter().map(|&v| sign(v)).collect();

    // diff(sign(diff(y)))
    let dsdy: Vec<f64> = sdy.windows(2).map(|w| w[1] - w[0]).collect();

    // Local minima: where diff(sign(diff(y))) >= +1 AND sign changes
    // from non-positive to non-negative (catches both -1→+1 and -1→0→+1)
    // dsdy[i] corresponds to y[i+1]
    let mut best_idx: Option<usize> = None;
    let mut best_val = f64::INFINITY;

    for (i, &v) in dsdy.iter().enumerate() {
        if v >= 1.0 - 1e-12 && sdy[i] <= 0.0 && sdy[i + 1] >= 0.0 {
            let y_idx = i + 1;
            if y[y_idx] < best_val {
                best_val = y[y_idx];
                best_idx = Some(y_idx);
            }
        }
    }

    best_idx.map(|idx| grid[idx])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bw_nrd0_simple() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let bw = bw_nrd0(&x);
        assert!(
            (bw - 0.9738).abs() < 0.01,
            "bw_nrd0([1..5]) = {bw}, expected ~0.9738"
        );
    }

    #[test]
    fn test_bw_nrd0_constant() {
        let x = [5.0, 5.0, 5.0, 5.0];
        let bw = bw_nrd0(&x);
        let expected = 0.9 * 5.0 * 4.0_f64.powf(-0.2);
        assert!(
            (bw - expected).abs() < 1e-10,
            "bw_nrd0 constant: {bw} vs {expected}"
        );
    }

    #[test]
    fn test_linear_binning_single_point() {
        let bins = linear_binning(&[5.0], 5, 0.0, 10.0);
        // delta = 2.5, pos = 5.0/2.5 = 2.0 → lo=2, frac=0 → all weight on bin 2
        assert!((bins[2] - 1.0).abs() < 1e-10);
        assert!((bins.iter().sum::<f64>() - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_linear_binning_midpoint() {
        let bins = linear_binning(&[5.0], 11, 0.0, 10.0);
        // delta = 1.0, pos = 5.0 → lo=5, frac=0 → all weight on bin 5
        assert!((bins[5] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_linear_binning_between() {
        let bins = linear_binning(&[0.75], 5, 0.0, 4.0);
        // delta = 1.0, pos = 0.75 → lo=0, frac=0.75 → bin[0]=0.25, bin[1]=0.75
        assert!((bins[0] - 0.25).abs() < 1e-10);
        assert!((bins[1] - 0.75).abs() < 1e-10);
    }

    #[test]
    fn test_linear_binning_conserves_weight() {
        let x = [1.0, 2.3, 3.7, 4.0, 5.5, 6.1, 7.8, 9.0];
        let bins = linear_binning(&x, 512, -1.0, 11.0);
        let total: f64 = bins.iter().sum();
        assert!(
            (total - x.len() as f64).abs() < 1e-10,
            "total weight {total} != {}", x.len()
        );
    }

    #[test]
    fn test_density_integrates_to_one() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let (grid, y) = density(&x, 512, None, None);

        let dx = grid[1] - grid[0];
        let integral: f64 =
            dx * (0.5 * y[0] + y[1..y.len() - 1].iter().sum::<f64>() + 0.5 * y[y.len() - 1]);

        assert!(
            (integral - 1.0).abs() < 0.01,
            "density integral = {integral}, expected ~1.0"
        );
    }

    #[test]
    fn test_density_non_negative() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let (_, y) = density(&x, 512, None, None);
        assert!(y.iter().all(|&v| v >= 0.0));
    }

    #[test]
    fn test_density_peak_near_mean() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let (grid, y) = density(&x, 512, None, None);
        let peak_idx = y.iter().enumerate().max_by(|a, b| a.1.partial_cmp(b.1).unwrap()).unwrap().0;
        let peak_x = grid[peak_idx];
        // Peak should be near the mean (3.0)
        assert!((peak_x - 3.0).abs() < 1.0, "peak at {peak_x}, expected near 3.0");
    }

    #[test]
    fn test_find_gap_smooth_bimodal() {
        let x = [1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 10.0, 10.0, 10.0, 11.0, 11.0, 11.0];
        let gap = find_gap_smooth(&x);
        assert!(gap.is_some(), "bimodal data should have a gap");
        let g = gap.unwrap();
        assert!(
            (3.0..=9.0).contains(&g),
            "gap = {g}, expected between 3 and 9"
        );
    }

    #[test]
    fn test_find_gap_smooth_unimodal() {
        let x = [1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0];
        let gap = find_gap_smooth(&x);
        assert!(gap.is_none(), "unimodal data should not have a gap, got {gap:?}");
    }

    #[test]
    fn test_quantile_type7() {
        let sorted = vec![1.0, 2.0, 3.0, 4.0, 5.0];
        assert!((quantile_type7(&sorted, 0.0) - 1.0).abs() < 1e-12);
        assert!((quantile_type7(&sorted, 0.5) - 3.0).abs() < 1e-12);
        assert!((quantile_type7(&sorted, 1.0) - 5.0).abs() < 1e-12);
        assert!((quantile_type7(&sorted, 0.25) - 2.0).abs() < 1e-12);
        assert!((quantile_type7(&sorted, 0.75) - 4.0).abs() < 1e-12);
    }
}
