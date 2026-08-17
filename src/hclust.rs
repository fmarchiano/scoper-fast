use ndarray::Array2;

pub fn hclust_ward(data: &Array2<f64>, k: usize) -> Vec<usize> {
    let n = data.nrows();
    assert!(k >= 1 && k <= n);

    if k == n {
        return (1..=n).collect();
    }
    if k == 1 {
        return vec![1; n];
    }

    // Compute condensed pairwise Euclidean distance matrix
    let n_pairs = n * (n - 1) / 2;
    let mut condensed = Vec::with_capacity(n_pairs);
    for i in 0..n {
        for j in (i + 1)..n {
            let mut sum_sq = 0.0;
            for col in 0..data.ncols() {
                let d = data[[i, col]] - data[[j, col]];
                sum_sq += d * d;
            }
            condensed.push(sum_sq.sqrt());
        }
    }

    let dend = kodama::linkage(&mut condensed, n, kodama::Method::Ward);

    // Cut dendrogram at k clusters by stopping after n-k merges
    let mut labels: Vec<usize> = (0..n).collect();
    let n_merges = n - k;

    let mut next_label = n;
    let mut label_map: Vec<usize> = (0..n).collect();

    for step in &dend.steps()[..n_merges] {
        let l1 = label_map[step.cluster1];
        let l2 = label_map[step.cluster2];
        // Merge: all with l1 or l2 get next_label
        for lbl in labels.iter_mut() {
            if *lbl == l1 || *lbl == l2 {
                *lbl = next_label;
            }
        }
        label_map.push(next_label);
        next_label += 1;
    }

    // Renumber to 1..k
    let mut unique_labels: Vec<usize> = labels.clone();
    unique_labels.sort();
    unique_labels.dedup();

    let mut remap = std::collections::HashMap::new();
    for (i, &lbl) in unique_labels.iter().enumerate() {
        remap.insert(lbl, i + 1);
    }

    labels.iter().map(|lbl| remap[lbl]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::array;

    #[test]
    fn test_two_clusters() {
        // Two tight groups far apart
        let data = array![
            [0.0, 0.0],
            [0.1, 0.0],
            [10.0, 0.0],
            [10.1, 0.0],
        ];
        let labels = hclust_ward(&data, 2);
        assert_eq!(labels[0], labels[1]);
        assert_eq!(labels[2], labels[3]);
        assert_ne!(labels[0], labels[2]);
    }

    #[test]
    fn test_k_equals_n() {
        let data = array![[0.0], [1.0], [2.0]];
        let labels = hclust_ward(&data, 3);
        assert_eq!(labels, vec![1, 2, 3]);
    }

    #[test]
    fn test_k_equals_one() {
        let data = array![[0.0], [1.0], [2.0]];
        let labels = hclust_ward(&data, 1);
        assert_eq!(labels, vec![1, 1, 1]);
    }
}
