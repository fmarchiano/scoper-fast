use ndarray::Array2;

const A: u8 = 0;
const C: u8 = 1;
const G: u8 = 2;
const T: u8 = 3;
const N: u8 = 4;
const QMARK: u8 = 5;

fn encode(base: u8) -> u8 {
    match base {
        b'A' | b'a' => A,
        b'C' | b'c' => C,
        b'G' | b'g' => G,
        b'T' | b't' => T,
        b'N' | b'n' => N,
        b'?' => QMARK,
        other => panic!("unexpected base: {}", other as char),
    }
}

fn bump_within(mat: &mut Array2<f64>, bucket: &[usize]) {
    for (ai, &i) in bucket.iter().enumerate() {
        for &j in &bucket[ai..] {
            mat[[i, j]] += 1.0;
            if i != j {
                mat[[j, i]] += 1.0;
            }
        }
    }
}

fn bump_pairs(mat: &mut Array2<f64>, a: &[usize], b: &[usize]) {
    for &i in a {
        for &j in b {
            mat[[i, j]] += 1.0;
            mat[[j, i]] += 1.0;
        }
    }
}

pub fn hamming_distance_matrix(sequences: &[&str]) -> Array2<f64> {
    let n = sequences.len();
    if n == 0 {
        return Array2::zeros((0, 0));
    }

    let seq_len = sequences[0].len();
    for (i, s) in sequences.iter().enumerate() {
        assert!(
            s.len() == seq_len,
            "sequence {} has length {} but expected {}",
            i,
            s.len(),
            seq_len
        );
    }

    let encoded: Vec<Vec<u8>> = sequences
        .iter()
        .map(|s| s.bytes().map(encode).collect())
        .collect();

    let mut matches = Array2::<f64>::zeros((n, n));

    let mut buckets: [Vec<usize>; 6] = Default::default();

    for pos in 0..seq_len {
        for b in &mut buckets {
            b.clear();
        }

        for (i, seq) in encoded.iter().enumerate() {
            buckets[seq[pos] as usize].push(i);
        }

        // Same-base matches for A, C, G, T
        for code in [A, C, G, T] {
            bump_within(&mut matches, &buckets[code as usize]);
        }

        // N matches any known base and other Ns
        let n_bucket = &buckets[N as usize];
        if !n_bucket.is_empty() {
            let n_bucket_owned: Vec<usize> = n_bucket.clone();
            for code in [A, C, G, T] {
                bump_pairs(&mut matches, &n_bucket_owned, &buckets[code as usize]);
            }
            bump_within(&mut matches, &n_bucket_owned);
        }

        // ? matches only itself
        bump_within(&mut matches, &buckets[QMARK as usize]);
    }

    // distance = seq_len - matches, diagonal = 0
    let mut dist = Array2::<f64>::zeros((n, n));
    let len_f = seq_len as f64;
    for i in 0..n {
        for j in 0..n {
            if i != j {
                dist[[i, j]] = len_f - matches[[i, j]];
            }
        }
    }

    dist
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identical_sequences() {
        let seqs = vec!["ACGT", "ACGT", "ACGT"];
        let d = hamming_distance_matrix(&seqs);
        for i in 0..3 {
            for j in 0..3 {
                assert_eq!(d[[i, j]], 0.0, "d[{},{}] should be 0", i, j);
            }
        }
    }

    #[test]
    fn one_mismatch() {
        let seqs = vec!["ACGT", "ACGA"];
        let d = hamming_distance_matrix(&seqs);
        assert_eq!(d[[0, 0]], 0.0);
        assert_eq!(d[[1, 1]], 0.0);
        assert_eq!(d[[0, 1]], 1.0);
        assert_eq!(d[[1, 0]], 1.0);
    }

    #[test]
    fn n_matches_any_base() {
        let seqs = vec!["ACGT", "NCGT", "ACNT"];
        let d = hamming_distance_matrix(&seqs);
        // N at pos 0: N matches A, so d[0][1] unaffected at that pos
        assert_eq!(d[[0, 1]], 0.0, "N should match A");
        // N at pos 2: N matches G, so d[0][2] unaffected
        assert_eq!(d[[0, 2]], 0.0, "N should match G");
        // seq1 has N at pos 0, seq2 has N at pos 2: N-C mismatch at pos 0 for seq1-seq2?
        // seq1: N C G T  seq2: A C N T
        // pos0: N vs A -> match (N matches any base)
        // pos1: C vs C -> match
        // pos2: G vs N -> match (N matches any base)
        // pos3: T vs T -> match
        assert_eq!(d[[1, 2]], 0.0, "N should match any base bidirectionally");
    }

    #[test]
    fn n_matches_n() {
        let seqs = vec!["NNNN", "NNNN"];
        let d = hamming_distance_matrix(&seqs);
        assert_eq!(d[[0, 1]], 0.0);
    }

    #[test]
    fn qmark_matches_only_itself() {
        let seqs = vec!["ACGT", "?CGT"];
        let d = hamming_distance_matrix(&seqs);
        // ? vs A at pos 0 -> no match
        assert_eq!(d[[0, 1]], 1.0, "? should not match A");
    }

    #[test]
    fn qmark_vs_n() {
        let seqs = vec!["?CGT", "NCGT"];
        let d = hamming_distance_matrix(&seqs);
        // ? vs N at pos 0 -> no match
        assert_eq!(d[[0, 1]], 1.0, "? should not match N");
    }

    #[test]
    fn qmark_vs_qmark() {
        let seqs = vec!["?CGT", "?CGT"];
        let d = hamming_distance_matrix(&seqs);
        assert_eq!(d[[0, 1]], 0.0, "? should match ?");
    }
}
