use clap::Parser;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};

mod io;
mod grouping;
mod distance;
mod kde;
mod kernel;
mod eigen;
mod kmeans;
mod hclust;
mod spectral;

#[derive(Parser)]
#[command(name = "scoper-fast")]
#[command(about = "Fast spectral clonotyping for AIRR-Seq data")]
struct Cli {
    #[arg(long, required = true)]
    input: Vec<String>,

    #[arg(long, required = true)]
    outname: String,

    #[arg(long, default_value = "novj")]
    method: String,

    #[arg(long, default_value = "v_call")]
    v_call: String,

    #[arg(long, default_value = "j_call")]
    j_call: String,

    #[arg(long, default_value = "junction")]
    junction: String,

    #[arg(long, default_value = "clone_id")]
    clone: String,

    #[arg(long, default_value = "locus")]
    locus: String,

    #[arg(long)]
    threshold: Option<f64>,

    #[arg(long, default_value_t = 0.95)]
    base_sim: f64,

    #[arg(long, default_value_t = 1000)]
    iter_max: usize,

    #[arg(long, default_value_t = 1000)]
    nstart: usize,

    #[arg(long, default_value_t = 0)]
    max_n: usize,

    #[arg(long, default_value_t = false)]
    first: bool,

    #[arg(long, default_value_t = false)]
    mod3: bool,

    #[arg(long, default_value_t = 12345)]
    seed: u64,

    #[arg(long, default_value = "kmeans")]
    clustering: String,

    #[arg(long, default_value_t = 0)]
    threads: usize,

    #[arg(long, default_value_t = false)]
    verbose: bool,
}

struct GroupResult {
    group_id: usize,
    row_clone_pairs: Vec<(usize, usize)>,
    eff_threshold: f64,
    junctions: Vec<String>,
    junc_length: usize,
}

fn main() {
    let cli = Cli::parse();

    std::env::set_var("OPENBLAS_NUM_THREADS", "1");
    std::env::set_var("MKL_NUM_THREADS", "1");

    if cli.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(cli.threads)
            .build_global()
            .ok();
    }

    if cli.method != "novj" {
        eprintln!("Error: only method 'novj' is supported in this version");
        std::process::exit(1);
    }

    let input_refs: Vec<&str> = cli.input.iter().map(|s| s.as_str()).collect();
    let (headers, rows) = io::read_airr_tsv(&input_refs).unwrap_or_else(|e| {
        eprintln!("Error reading input: {}", e);
        std::process::exit(1);
    });

    eprintln!("Loaded {} sequences from {} file(s)", rows.len(), cli.input.len());

    let (groups, _row_to_group) = grouping::assign_vjl_groups(
        &headers, &rows, &cli.v_call, &cli.j_call, &cli.junction, &cli.locus,
        cli.first, cli.max_n, cli.mod3,
    );

    let n_groups = groups.len();
    eprintln!("Assigned {} VJL groups", n_groups);

    let junc_idx = headers.iter().position(|h| h == &cli.junction).unwrap();

    let processed = AtomicUsize::new(0);

    let group_results: Vec<GroupResult> = groups
        .par_iter()
        .map(|group| {
            let junctions: Vec<String> = group
                .row_indices
                .iter()
                .map(|&ri| rows[ri][junc_idx].clone())
                .collect();

            let result = spectral::spectral_clones_novj(
                &junctions, cli.threshold, cli.base_sim, cli.iter_max,
                cli.nstart, cli.seed, &cli.clustering,
            );

            let done = processed.fetch_add(1, Ordering::Relaxed) + 1;
            if cli.verbose || done % 100 == 0 || done == n_groups {
                eprintln!(
                    "  [{}/{}] VJL group {} ({} seqs, {} clones)",
                    done, n_groups, group.group_id,
                    group.row_indices.len(), result.n_clusters
                );
            }

            let row_clone_pairs: Vec<(usize, usize)> = group
                .row_indices
                .iter()
                .zip(result.cluster_ids.iter())
                .map(|(&ri, &cid)| (ri, cid))
                .collect();

            let junc_length = if junctions.is_empty() { 0 } else { junctions[0].len() };

            GroupResult {
                group_id: group.group_id,
                row_clone_pairs,
                eff_threshold: result.eff_threshold,
                junctions,
                junc_length,
            }
        })
        .collect();

    // Assign global clone IDs
    let mut clone_label_per_row: HashMap<usize, String> = HashMap::new();
    for gr in &group_results {
        for &(row_idx, cluster_id) in &gr.row_clone_pairs {
            let label = format!("{}_{}", gr.group_id, cluster_id);
            clone_label_per_row.insert(row_idx, label);
        }
    }

    let mut label_to_global: HashMap<String, usize> = HashMap::new();
    let mut next_global = 1;

    let mut all_rows_with_labels: Vec<(usize, String)> = clone_label_per_row.into_iter().collect();
    all_rows_with_labels.sort_by_key(|(_, label)| label.clone());

    for (_, label) in &all_rows_with_labels {
        if !label_to_global.contains_key(label) {
            label_to_global.insert(label.clone(), next_global);
            next_global += 1;
        }
    }

    let n_clones = next_global - 1;
    eprintln!("Assigned {} clones", n_clones);

    // Build row → global clone ID mapping
    let mut row_to_clone: HashMap<usize, usize> = HashMap::new();
    for (row_idx, label) in &all_rows_with_labels {
        row_to_clone.insert(*row_idx, label_to_global[label]);
    }

    // Build output
    let mut out_headers = headers.clone();
    out_headers.push(cli.clone.clone());

    let mut rows_with_clone: Vec<(usize, usize)> = Vec::new();
    for (row_idx, label) in &all_rows_with_labels {
        let global_id = label_to_global[label];
        rows_with_clone.push((*row_idx, global_id));
    }
    rows_with_clone.sort_by_key(|&(_, gid)| gid);

    let mut out_rows: Vec<Vec<String>> = Vec::with_capacity(rows_with_clone.len());
    for (row_idx, global_id) in &rows_with_clone {
        let mut row = rows[*row_idx].clone();
        row.push(global_id.to_string());
        out_rows.push(row);
    }

    // Write clone-pass.tsv
    let out_path = format!("{}_clone-pass.tsv", cli.outname);
    io::write_airr_tsv(&out_path, &out_headers, &out_rows).unwrap_or_else(|e| {
        eprintln!("Error writing output: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", out_path);

    // Write VJL groups
    let vjl_path = format!("{}_vjl_groups.tsv", cli.outname);
    let vjl_headers = vec![
        "vjl_group".to_string(), "sequence_count".to_string(),
        "v_call".to_string(), "j_call".to_string(), "junction_length".to_string(),
    ];
    let vjl_rows: Vec<Vec<String>> = groups.iter().map(|g| {
        vec![
            g.group_id.to_string(), g.row_indices.len().to_string(),
            g.v_genes.join(","), g.j_genes.join(","), g.junction_length.to_string(),
        ]
    }).collect();
    io::write_airr_tsv(&vjl_path, &vjl_headers, &vjl_rows).unwrap_or_else(|e| {
        eprintln!("Error writing VJL groups: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", vjl_path);

    // Write eff_threshold.tsv
    let eff_path = format!("{}_eff_threshold.tsv", cli.outname);
    let eff_headers = vec!["vjl_group".to_string(), "threshold".to_string()];
    let eff_rows: Vec<Vec<String>> = group_results.iter().map(|gr| {
        let thd = if gr.junc_length > 0 && gr.eff_threshold > 0.0 {
            gr.eff_threshold / gr.junc_length as f64
        } else {
            0.0
        };
        vec![gr.group_id.to_string(), format!("{:.6}", thd)]
    }).collect();
    io::write_airr_tsv(&eff_path, &eff_headers, &eff_rows).unwrap_or_else(|e| {
        eprintln!("Error writing eff_threshold: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", eff_path);

    // Write inter_intra.tsv
    let ii_path = format!("{}_inter_intra.tsv", cli.outname);
    let mut ii_lines: Vec<String> = vec!["clone_id_x\tclone_id_y\tdistance\tlabel".to_string()];
    for gr in &group_results {
        if gr.junc_length == 0 { continue; }
        let jl = gr.junc_length as f64;

        // Build clone assignments for this group's junctions
        let clone_ids: Vec<usize> = gr.row_clone_pairs.iter().map(|&(_, cid)| cid).collect();
        let global_clone_ids: Vec<usize> = gr.row_clone_pairs.iter()
            .map(|&(ri, _)| row_to_clone[&ri]).collect();

        // Get unique clones in this group
        let mut unique_clones: Vec<usize> = global_clone_ids.clone();
        unique_clones.sort();
        unique_clones.dedup();
        let n_clones_grp = unique_clones.len();

        // Build junction-to-clone mapping for unique sequences
        let mut clone_junctions: HashMap<usize, Vec<&str>> = HashMap::new();
        for (i, &cid) in global_clone_ids.iter().enumerate() {
            clone_junctions.entry(cid).or_default().push(&gr.junctions[i]);
        }

        // Deduplicate junctions per clone
        for seqs in clone_junctions.values_mut() {
            seqs.sort();
            seqs.dedup();
        }

        // Intra-clonal: max distance within each clone
        for &cid in &unique_clones {
            let seqs = &clone_junctions[&cid];
            let max_dist = if seqs.len() <= 1 {
                0.0
            } else {
                let mut mx = 0.0_f64;
                for i in 0..seqs.len() {
                    for j in (i+1)..seqs.len() {
                        let d = hamming_dist(seqs[i], seqs[j]) as f64;
                        if d > mx { mx = d; }
                    }
                }
                mx
            };
            ii_lines.push(format!("{}\tNA\t{:.6}\tintra", cid, max_dist / jl));
        }

        // Inter-clonal: min distance between each clone pair
        if n_clones_grp > 1 {
            for i in 0..n_clones_grp {
                for j in (i+1)..n_clones_grp {
                    let seqs_a = &clone_junctions[&unique_clones[i]];
                    let seqs_b = &clone_junctions[&unique_clones[j]];
                    let mut mn = f64::INFINITY;
                    for sa in seqs_a {
                        for sb in seqs_b {
                            let d = hamming_dist(sa, sb) as f64;
                            if d < mn { mn = d; }
                        }
                    }
                    ii_lines.push(format!("{}\t{}\t{:.6}\tinter",
                        unique_clones[i], unique_clones[j], mn / jl));
                }
            }
        }
    }
    std::fs::write(&ii_path, ii_lines.join("\n") + "\n").unwrap_or_else(|e| {
        eprintln!("Error writing inter_intra: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", ii_path);

    // Write clonality_measures.tsv
    write_clonality_measures(&cli.outname, &out_rows, &out_headers);

    // Write summary
    let summary_path = format!("{}_scoper_summary.txt", cli.outname);
    let summary = format!(
        "Sample: {}\nMethod: {}\nSequences: {}\nClones: {}\nVJL groups: {}\n",
        cli.outname, cli.method, out_rows.len(), n_clones, n_groups,
    );
    std::fs::write(&summary_path, summary).unwrap_or_else(|e| {
        eprintln!("Error writing summary: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", summary_path);

    // Write versions.yml
    let versions_path = format!("{}_versions.yml", cli.outname);
    let versions = "scoper-fast:\n  scoper-fast: 0.1.0\n";
    std::fs::write(&versions_path, versions).unwrap_or_else(|e| {
        eprintln!("Error writing versions: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", versions_path);
}

fn hamming_dist(a: &str, b: &str) -> usize {
    a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count()
}

fn write_clonality_measures(outname: &str, out_rows: &[Vec<String>], headers: &[String]) {
    let prod_idx = headers.iter().position(|h| h == "productive");
    let clone_idx = headers.iter().position(|h| h == "clone_id");

    let clone_idx = match clone_idx {
        Some(i) => i,
        None => {
            eprintln!("Warning: clone_id column not found, skipping clonality measures");
            return;
        }
    };

    let n_total = out_rows.len();

    let productive_rows: Vec<&Vec<String>> = if let Some(pi) = prod_idx {
        out_rows.iter().filter(|r| r[pi].eq_ignore_ascii_case("true") || r[pi] == "T").collect()
    } else {
        out_rows.iter().collect()
    };
    let n_prod = productive_rows.len();

    if n_prod == 0 {
        eprintln!("Warning: no productive sequences, skipping clonality measures");
        return;
    }

    // Count clone sizes
    let mut clone_counts: HashMap<&str, usize> = HashMap::new();
    for row in &productive_rows {
        *clone_counts.entry(&row[clone_idx]).or_insert(0) += 1;
    }

    let mut sizes: Vec<usize> = clone_counts.values().copied().collect();
    sizes.sort_unstable_by(|a, b| b.cmp(a));
    let richness = sizes.len();

    // Frequencies
    let freqs: Vec<f64> = sizes.iter().map(|&s| s as f64 / n_prod as f64).collect();

    // Shannon entropy
    let shannon_h: f64 = if richness > 1 {
        -freqs.iter().filter(|&&p| p > 0.0).map(|&p| p * p.ln()).sum::<f64>()
    } else { 0.0 };

    // Simpson
    let simpson_lambda: f64 = freqs.iter().map(|&p| p * p).sum();
    let gini_simpson = 1.0 - simpson_lambda;

    // Evenness
    let evenness_j = if richness > 1 { shannon_h / (richness as f64).ln() } else { 1.0 };
    let clonality = 1.0 - evenness_j;

    // Chao1
    let s1 = sizes.iter().filter(|&&s| s == 1).count() as f64;
    let s2 = sizes.iter().filter(|&&s| s == 2).count() as f64;
    let chao1 = if s2 > 0.0 {
        richness as f64 + (s1 * s1) / (2.0 * s2)
    } else {
        richness as f64 + s1 * (s1 - 1.0) / 2.0
    };

    // Gini coefficient
    let gini = if richness > 1 {
        let mut sorted_asc: Vec<usize> = sizes.clone();
        sorted_asc.sort_unstable();
        let n = sorted_asc.len() as f64;
        let sum_total: f64 = sorted_asc.iter().sum::<usize>() as f64;
        let weighted_sum: f64 = sorted_asc.iter().enumerate()
            .map(|(i, &s)| (i + 1) as f64 * s as f64).sum();
        (2.0 * weighted_sum - (n + 1.0) * sum_total) / (n * sum_total)
    } else { 0.0 };

    // Top clone
    let top_clone_entry = clone_counts.iter().max_by_key(|(_, &v)| v).unwrap();
    let top_id = top_clone_entry.0.to_string();
    let top_count = *top_clone_entry.1;
    let top_freq = top_count as f64 / n_prod as f64;

    // D10, D50
    let cumfreq: Vec<f64> = freqs.iter().scan(0.0, |acc, &f| { *acc += f; Some(*acc) }).collect();
    let d10 = cumfreq.iter().position(|&c| c >= 0.10).map(|i| i + 1).unwrap_or(richness);
    let d50 = cumfreq.iter().position(|&c| c >= 0.50).map(|i| i + 1).unwrap_or(richness);
    let d10_pct = d10 as f64 / richness as f64;
    let d50_pct = d50 as f64 / richness as f64;

    // Clone size stats
    let mean_cs = n_prod as f64 / richness as f64;
    let median_cs = {
        let mut s = sizes.clone();
        s.sort_unstable();
        if s.len() % 2 == 0 {
            (s[s.len()/2 - 1] + s[s.len()/2]) as f64 / 2.0
        } else {
            s[s.len()/2] as f64
        }
    };
    let max_cs = sizes[0];

    let measures_path = format!("{}_clonality_measures.tsv", outname);
    let header_line = "sample_id\ttotal_sequences\tproductive_sequences\tclone_count\t\
        richness_chao1\tshannon_entropy\tsimpson_index\tgini_simpson\tevenness_pielou\t\
        clonality_index\tgini_coefficient\ttop_clone_id\ttop_clone_freq\ttop_clone_count\t\
        d10\td10_pct\td50\td50_pct\tmean_clone_size\tmedian_clone_size\tmax_clone_size\t\
        shm_freq_v_mean\tshm_freq_cdr_r_mean\tshm_freq_cdr_s_mean\tshm_freq_fwr_r_mean\tshm_freq_fwr_s_mean";
    let data_line = format!(
        "{}\t{}\t{}\t{}\t{:.2}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{:.6}\t{}\t\
        {}\t{:.6}\t{}\t{:.6}\t{:.2}\t{}\t{}\tNA\tNA\tNA\tNA\tNA",
        outname, n_total, n_prod, richness,
        chao1, shannon_h, simpson_lambda, gini_simpson, evenness_j, clonality, gini,
        top_id, top_freq, top_count,
        d10, d10_pct, d50, d50_pct,
        mean_cs, median_cs, max_cs,
    );

    let content = format!("{}\n{}\n", header_line, data_line);
    std::fs::write(&measures_path, content).unwrap_or_else(|e| {
        eprintln!("Error writing clonality measures: {}", e);
        std::process::exit(1);
    });
    eprintln!("Wrote {}", measures_path);
}
