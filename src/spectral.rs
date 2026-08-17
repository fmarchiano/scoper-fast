use ndarray::Array2;
use std::collections::HashMap;

use crate::distance;
use crate::eigen;
use crate::hclust;
use crate::kernel;
use crate::kmeans;

pub struct CloneResult {
    pub cluster_ids: Vec<usize>,
    pub n_clusters: usize,
    pub eff_threshold: f64,
}

pub fn spectral_clones_novj(
    junctions: &[String],
    threshold: Option<f64>,
    base_sim: f64,
    iter_max: usize,
    nstart: usize,
    seed: u64,
    clustering: &str,
) -> CloneResult {
    let n = junctions.len();
    if n == 0 {
        return CloneResult { cluster_ids: vec![], n_clusters: 0, eff_threshold: 0.0 };
    }

    let junc_length = junctions[0].len();

    // Find unique junctions
    let mut seen: HashMap<&str, usize> = HashMap::new();
    let mut unique_juncs: Vec<&str> = Vec::new();
    let mut original_to_unique: Vec<usize> = Vec::with_capacity(n);

    for junc in junctions {
        let uid = if let Some(&id) = seen.get(junc.as_str()) {
            id
        } else {
            let id = unique_juncs.len();
            seen.insert(junc.as_str(), id);
            unique_juncs.push(junc.as_str());
            id
        };
        original_to_unique.push(uid);
    }

    let n_unq = unique_juncs.len();

    if n_unq == 1 {
        return CloneResult {
            cluster_ids: vec![1; n],
            n_clusters: 1,
            eff_threshold: 0.0,
        };
    }

    // Compute distance matrix
    let dist_mtx = distance::hamming_distance_matrix(&unique_juncs);

    // Run clustering pipeline
    let (unique_clusters, eff_threshold) = pass_to_clustering_lev2(
        &dist_mtx, junc_length, threshold, base_sim, iter_max, nstart, seed, clustering,
    );

    // Map back to all sequences
    let cluster_ids: Vec<usize> = original_to_unique
        .iter()
        .map(|&uid| unique_clusters[uid])
        .collect();
    let n_clusters = *cluster_ids.iter().max().unwrap_or(&0);

    CloneResult { cluster_ids, n_clusters, eff_threshold }
}

fn pass_to_clustering_lev2(
    mtx: &Array2<f64>,
    junc_length: usize,
    threshold: Option<f64>,
    base_sim: f64,
    iter_max: usize,
    nstart: usize,
    seed: u64,
    clustering: &str,
) -> (Vec<usize>, f64) {
    let n = mtx.nrows();
    let bs = (1.0 - base_sim) * junc_length as f64;

    if n == 1 {
        return (vec![1], 0.0);
    }

    // Check if all off-diagonal distances are the same
    let mut off_diag_vals: Vec<f64> = Vec::new();
    for i in 0..n {
        for j in 0..n {
            if i != j {
                let d = mtx[[i, j]];
                if off_diag_vals.is_empty() || (d - off_diag_vals[0]).abs() > 1e-12 {
                    if off_diag_vals.is_empty() {
                        off_diag_vals.push(d);
                    } else {
                        off_diag_vals.push(d);
                        break;
                    }
                }
            }
        }
        if off_diag_vals.len() > 1 {
            break;
        }
    }

    if off_diag_vals.len() == 1 {
        if off_diag_vals[0] > bs {
            return ((1..=n).collect(), 0.0);
        } else {
            return (vec![1; n], 0.0);
        }
    }

    // Check if max distance <= bs
    let max_dist = mtx.iter().cloned().fold(0.0_f64, f64::max);
    if max_dist <= bs {
        return (vec![1; n], 0.0);
    }

    pass_to_clustering_lev3(mtx, junc_length, threshold, iter_max, nstart, seed, clustering)
}

fn pass_to_clustering_lev3(
    mtx: &Array2<f64>,
    junc_length: usize,
    threshold: Option<f64>,
    iter_max: usize,
    nstart: usize,
    seed: u64,
    clustering: &str,
) -> (Vec<usize>, f64) {
    let n = mtx.nrows();
    assert!(n >= 3, "spectral clustering needs at least 3 unique data points");

    // Kernel matrix
    let krnl_mtx = kernel::kernel_matrix(mtx);

    // Affinity matrix
    let (aff_mtx, eff_thd) = if let Some(thd) = threshold {
        let t = thd * junc_length as f64;
        (kernel::make_affinity(mtx, &krnl_mtx, t), t)
    } else {
        kernel::make_affinity_auto(mtx, &krnl_mtx)
    };

    // Check if affinity is diagonal (all singletons)
    if kernel::is_diagonal(&aff_mtx) {
        return ((1..=n).collect(), eff_thd);
    }

    // Laplacian
    let lap = kernel::laplacian_matrix(&aff_mtx);

    // Eigendecomposition + k determination
    let eigen_result = match eigen::eigendecompose_and_determine_k(&lap) {
        Some(r) => r,
        None => return ((1..=n).collect(), eff_thd),
    };

    let k = eigen_result.k;

    if k >= n {
        return ((1..=n).collect(), eff_thd);
    }

    // Round eigenvectors to 6 decimal places (matching R)
    let mut eigvecs = eigen_result.eigenvectors_k;
    eigvecs.mapv_inplace(|v| (v * 1e6).round() / 1e6);

    let cluster_ids = match clustering {
        "ward" => hclust::hclust_ward(&eigvecs, k),
        _ => kmeans::kmeans(&eigvecs, k, iter_max, nstart, seed),
    };

    // Validate clusters against affinity matrix
    (pass_to_clustering_lev4(&aff_mtx, &cluster_ids), eff_thd)
}

fn pass_to_clustering_lev4(aff_mtx: &Array2<f64>, cluster_ids: &[usize]) -> Vec<usize> {
    let n = aff_mtx.nrows();
    let mut new_ids = vec![0_usize; n];
    let mut next_clone = 0;

    let unique_clusters: Vec<usize> = {
        let mut v: Vec<usize> = cluster_ids.to_vec();
        v.sort();
        v.dedup();
        v
    };

    for &cid in &unique_clusters {
        let members: Vec<usize> = (0..n).filter(|&i| cluster_ids[i] == cid).collect();

        if members.len() == 1 {
            next_clone += 1;
            new_ids[members[0]] = next_clone;
            continue;
        }

        // Find connected components within this cluster using union-find
        let m = members.len();
        let mut parent: Vec<usize> = (0..m).collect();

        fn find(parent: &mut Vec<usize>, x: usize) -> usize {
            if parent[x] != x {
                parent[x] = find(parent, parent[x]);
            }
            parent[x]
        }

        fn union(parent: &mut Vec<usize>, x: usize, y: usize) {
            let rx = find(parent, x);
            let ry = find(parent, y);
            if rx != ry {
                parent[rx] = ry;
            }
        }

        for i in 0..m {
            for j in (i + 1)..m {
                if aff_mtx[[members[i], members[j]]] != 0.0 {
                    union(&mut parent, i, j);
                }
            }
        }

        // Group by connected component
        let mut components: HashMap<usize, Vec<usize>> = HashMap::new();
        for i in 0..m {
            let root = find(&mut parent, i);
            components.entry(root).or_default().push(members[i]);
        }

        for comp_members in components.values() {
            next_clone += 1;
            for &idx in comp_members {
                new_ids[idx] = next_clone;
            }
        }
    }

    new_ids
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_single_sequence() {
        let result = spectral_clones_novj(
            &["ATCGATCG".to_string()],
            None, 0.95, 1000, 100, 12345, "kmeans",
        );
        assert_eq!(result.cluster_ids, vec![1]);
        assert_eq!(result.n_clusters, 1);
    }

    #[test]
    fn test_identical_sequences() {
        let junctions = vec!["ATCGATCG".to_string(); 5];
        let result = spectral_clones_novj(&junctions, None, 0.95, 1000, 100, 12345, "kmeans");
        assert_eq!(result.cluster_ids, vec![1; 5]);
        assert_eq!(result.n_clusters, 1);
    }

    #[test]
    fn test_two_distinct_sequences() {
        let junctions = vec!["AAAAAAAA".to_string(), "TTTTTTTT".to_string()];
        let result = spectral_clones_novj(&junctions, None, 0.95, 1000, 100, 12345, "kmeans");
        // Two very different sequences with base_sim=0.95 → (1-0.95)*8 = 0.4
        // Distance = 8 > 0.4 → both are singletons or in separate clones
        assert_eq!(result.cluster_ids.len(), 2);
    }

    #[test]
    fn test_lev2_equal_distances_singletons() {
        // All off-diagonal distances = 4, junc_length = 4, base_sim = 0.95 → bs = 0.2
        // 4 > 0.2 → singletons
        let mtx = ndarray::array![
            [0.0, 4.0, 4.0],
            [4.0, 0.0, 4.0],
            [4.0, 4.0, 0.0]
        ];
        let (result, _) = pass_to_clustering_lev2(&mtx, 4, None, 0.95, 1000, 100, 12345, "kmeans");
        assert_eq!(result, vec![1, 2, 3]);
    }

    #[test]
    fn test_lev2_equal_distances_one_clone() {
        // All off-diagonal distances = 0.1, junc_length = 100, base_sim = 0.95 → bs = 5
        // 0.1 < 5 → one clone
        let mtx = ndarray::array![
            [0.0, 0.1, 0.1],
            [0.1, 0.0, 0.1],
            [0.1, 0.1, 0.0]
        ];
        let (result, _) = pass_to_clustering_lev2(&mtx, 100, None, 0.95, 1000, 100, 12345, "kmeans");
        assert_eq!(result, vec![1, 1, 1]);
    }

    #[test]
    fn test_lev4_splits_disconnected() {
        // Two clusters from k-means, but cluster 1 has disconnected members
        let aff = ndarray::array![
            [1.0, 0.5, 0.0, 0.0],
            [0.5, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.5],
            [0.0, 0.0, 0.5, 1.0]
        ];
        // Suppose k-means put all in cluster 1
        let cluster_ids = vec![1, 1, 1, 1];
        let result = pass_to_clustering_lev4(&aff, &cluster_ids);
        // Should split into 2 components: {0,1} and {2,3}
        assert_eq!(result[0], result[1]);
        assert_eq!(result[2], result[3]);
        assert_ne!(result[0], result[2]);
    }
}
