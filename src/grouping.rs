use std::collections::HashMap;

pub fn extract_gene(allele: &str) -> &str {
    match allele.find('*') {
        Some(pos) => &allele[..pos],
        None => allele,
    }
}

pub fn parse_call(call: &str, first: bool) -> Vec<&str> {
    if first {
        let first_allele = call.split(',').next().unwrap_or(call);
        vec![extract_gene(first_allele)]
    } else {
        call.split(',')
            .map(|a| extract_gene(a.trim()))
            .collect::<Vec<_>>()
            .into_iter()
            .collect()
    }
}

pub fn locus_from_v_call(v_call: &str) -> &'static str {
    let gene = parse_call(v_call, true)[0];
    if gene.starts_with("IGHV") || gene.starts_with("IGH") {
        "IGH"
    } else if gene.starts_with("IGKV") || gene.starts_with("IGK") {
        "IGK"
    } else if gene.starts_with("IGLV") || gene.starts_with("IGL") {
        "IGL"
    } else if gene.starts_with("TRAV") || gene.starts_with("TRA") {
        "TRA"
    } else if gene.starts_with("TRBV") || gene.starts_with("TRB") {
        "TRB"
    } else if gene.starts_with("TRDV") || gene.starts_with("TRD") {
        "TRD"
    } else if gene.starts_with("TRGV") || gene.starts_with("TRG") {
        "TRG"
    } else {
        "UNK"
    }
}

pub fn is_heavy_chain(locus: &str) -> bool {
    matches!(locus, "IGH" | "TRB" | "TRD")
}

struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<usize>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        UnionFind {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }

    fn find(&mut self, x: usize) -> usize {
        if self.parent[x] != x {
            self.parent[x] = self.find(self.parent[x]);
        }
        self.parent[x]
    }

    fn union(&mut self, x: usize, y: usize) {
        let rx = self.find(x);
        let ry = self.find(y);
        if rx == ry {
            return;
        }
        if self.rank[rx] < self.rank[ry] {
            self.parent[rx] = ry;
        } else if self.rank[rx] > self.rank[ry] {
            self.parent[ry] = rx;
        } else {
            self.parent[ry] = rx;
            self.rank[rx] += 1;
        }
    }
}

pub struct VjlGroup {
    pub group_id: usize,
    pub row_indices: Vec<usize>,
    pub v_genes: Vec<String>,
    pub j_genes: Vec<String>,
    pub junction_length: usize,
}

pub fn count_non_atcg(junction: &str) -> usize {
    junction
        .chars()
        .filter(|c| !matches!(c, 'A' | 'T' | 'C' | 'G'))
        .count()
}

pub fn assign_vjl_groups(
    headers: &[String],
    rows: &[Vec<String>],
    v_call_col: &str,
    j_call_col: &str,
    junction_col: &str,
    locus_col: &str,
    first: bool,
    max_n: usize,
    mod3: bool,
) -> (Vec<VjlGroup>, Vec<usize>) {
    let v_idx = headers.iter().position(|h| h == v_call_col);
    let j_idx = headers.iter().position(|h| h == j_call_col);
    let junc_idx = headers.iter().position(|h| h == junction_col);
    let locus_idx = headers.iter().position(|h| h == locus_col);

    let v_idx = v_idx.expect("v_call column not found");
    let j_idx = j_idx.expect("j_call column not found");
    let junc_idx = junc_idx.expect("junction column not found");

    let mut eligible_rows: Vec<usize> = Vec::new();

    for (i, row) in rows.iter().enumerate() {
        let locus = if let Some(li) = locus_idx {
            row[li].as_str()
        } else {
            locus_from_v_call(&row[v_idx])
        };

        if !is_heavy_chain(locus) {
            continue;
        }

        let junction = &row[junc_idx];
        if junction.is_empty() {
            continue;
        }

        if count_non_atcg(junction) > max_n {
            continue;
        }

        if mod3 && junction.len() % 3 != 0 {
            continue;
        }

        eligible_rows.push(i);
    }

    // Build VJ groups using union-find on (v_gene, j_gene) pairs
    // Each sequence generates (v_gene, j_gene) combinations from its calls
    // All pairs from the same sequence are unioned together
    let mut pair_to_id: HashMap<(String, String), usize> = HashMap::new();
    let mut seq_pairs: Vec<Vec<usize>> = Vec::new(); // per eligible row, list of pair IDs
    let mut next_id: usize = 0;

    for &row_i in &eligible_rows {
        let row = &rows[row_i];
        let v_genes = parse_call(&row[v_idx], first);
        let j_genes = parse_call(&row[j_idx], first);

        let mut pair_ids = Vec::new();
        for v in &v_genes {
            for j in &j_genes {
                let key = (v.to_string(), j.to_string());
                let id = *pair_to_id.entry(key).or_insert_with(|| {
                    let id = next_id;
                    next_id += 1;
                    id
                });
                pair_ids.push(id);
            }
        }
        seq_pairs.push(pair_ids);
    }

    let mut uf = UnionFind::new(next_id);

    for pair_ids in &seq_pairs {
        if pair_ids.len() > 1 {
            for i in 1..pair_ids.len() {
                uf.union(pair_ids[0], pair_ids[i]);
            }
        }
    }

    // Assign VJ group to each eligible row
    let mut vj_group_per_row: Vec<usize> = Vec::with_capacity(eligible_rows.len());
    for pair_ids in &seq_pairs {
        let root = uf.find(pair_ids[0]);
        vj_group_per_row.push(root);
    }

    // Sub-partition by junction length → VJL groups
    let mut vjl_key_to_rows: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (i, &row_i) in eligible_rows.iter().enumerate() {
        let vj = vj_group_per_row[i];
        let junc_len = rows[row_i][junc_idx].len();
        vjl_key_to_rows
            .entry((vj, junc_len))
            .or_default()
            .push(row_i);
    }

    // Collect V/J gene info per group and build VjlGroups
    let mut groups: Vec<VjlGroup> = Vec::new();
    let mut keys: Vec<(usize, usize)> = vjl_key_to_rows.keys().cloned().collect();
    keys.sort();

    // Build reverse map from pair_id root → gene names
    let mut root_to_v_genes: HashMap<usize, Vec<String>> = HashMap::new();
    let mut root_to_j_genes: HashMap<usize, Vec<String>> = HashMap::new();
    for ((v, j), &id) in &pair_to_id {
        let root = uf.find(id);
        root_to_v_genes
            .entry(root)
            .or_default()
            .push(v.clone());
        root_to_j_genes
            .entry(root)
            .or_default()
            .push(j.clone());
    }
    for v in root_to_v_genes.values_mut() {
        v.sort();
        v.dedup();
    }
    for j in root_to_j_genes.values_mut() {
        j.sort();
        j.dedup();
    }

    let mut row_to_group: Vec<usize> = vec![usize::MAX; rows.len()];

    for (group_id, (vj_root, junc_len)) in keys.iter().enumerate() {
        let row_indices = vjl_key_to_rows.get(&(*vj_root, *junc_len)).unwrap().clone();
        let v_genes = root_to_v_genes.get(vj_root).cloned().unwrap_or_default();
        let j_genes = root_to_j_genes.get(vj_root).cloned().unwrap_or_default();

        for &ri in &row_indices {
            row_to_group[ri] = group_id;
        }

        groups.push(VjlGroup {
            group_id,
            row_indices,
            v_genes,
            j_genes,
            junction_length: *junc_len,
        });
    }

    (groups, row_to_group)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_extract_gene() {
        assert_eq!(extract_gene("IGHV1-2*01"), "IGHV1-2");
        assert_eq!(extract_gene("IGHV1-2"), "IGHV1-2");
        assert_eq!(extract_gene("IGHJ4*02"), "IGHJ4");
    }

    #[test]
    fn test_parse_call_first_true() {
        let result = parse_call("IGHV1-2*01,IGHV1-3*02", true);
        assert_eq!(result, vec!["IGHV1-2"]);
    }

    #[test]
    fn test_parse_call_first_false() {
        let result = parse_call("IGHV1-2*01,IGHV1-3*02", false);
        assert_eq!(result, vec!["IGHV1-2", "IGHV1-3"]);
    }

    #[test]
    fn test_locus_from_v_call() {
        assert_eq!(locus_from_v_call("IGHV1-2*01"), "IGH");
        assert_eq!(locus_from_v_call("IGKV1-2*01"), "IGK");
        assert_eq!(locus_from_v_call("TRBV1*01"), "TRB");
    }

    #[test]
    fn test_count_non_atcg() {
        assert_eq!(count_non_atcg("ATCGATCG"), 0);
        assert_eq!(count_non_atcg("ATCNATCG"), 1);
        assert_eq!(count_non_atcg("NNNN"), 4);
    }

    #[test]
    fn test_union_find_grouping() {
        let headers = vec![
            "v_call".to_string(),
            "j_call".to_string(),
            "junction".to_string(),
            "locus".to_string(),
        ];
        let rows = vec![
            vec!["IGHV1-2*01".into(), "IGHJ4*02".into(), "ATCGATCG".into(), "IGH".into()],
            vec!["IGHV1-2*01,IGHV1-3*02".into(), "IGHJ4*02".into(), "ATCGATCG".into(), "IGH".into()],
            vec!["IGHV1-3*02".into(), "IGHJ4*02".into(), "ATCGATCG".into(), "IGH".into()],
        ];

        let (groups, _) = assign_vjl_groups(
            &headers, &rows, "v_call", "j_call", "junction", "locus", false, 0, false,
        );

        // All three should be in the same VJL group (ambiguous V call merges them)
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].row_indices.len(), 3);
    }

    #[test]
    fn test_junction_length_partitioning() {
        let headers = vec![
            "v_call".to_string(),
            "j_call".to_string(),
            "junction".to_string(),
            "locus".to_string(),
        ];
        let rows = vec![
            vec!["IGHV1-2*01".into(), "IGHJ4*02".into(), "ATCGATCG".into(), "IGH".into()],
            vec!["IGHV1-2*01".into(), "IGHJ4*02".into(), "ATCGATCGAT".into(), "IGH".into()],
        ];

        let (groups, _) = assign_vjl_groups(
            &headers, &rows, "v_call", "j_call", "junction", "locus", false, 0, false,
        );

        // Different junction lengths → different VJL groups
        assert_eq!(groups.len(), 2);
    }

    #[test]
    fn test_light_chain_filtered() {
        let headers = vec![
            "v_call".to_string(),
            "j_call".to_string(),
            "junction".to_string(),
            "locus".to_string(),
        ];
        let rows = vec![
            vec!["IGHV1-2*01".into(), "IGHJ4*02".into(), "ATCGATCG".into(), "IGH".into()],
            vec!["IGKV1-2*01".into(), "IGKJ4*02".into(), "ATCGATCG".into(), "IGK".into()],
        ];

        let (groups, _) = assign_vjl_groups(
            &headers, &rows, "v_call", "j_call", "junction", "locus", false, 0, false,
        );

        // Only heavy chain should be in group
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].row_indices.len(), 1);
        assert_eq!(groups[0].row_indices[0], 0);
    }
}
