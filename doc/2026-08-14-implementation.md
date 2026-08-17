# scoper-fast: Implementation Guide

**Version:** 0.1.0
**Language:** Rust (edition 2021)
**Lines of code:** ~2,250 (49 unit tests)

---

## Overview

scoper-fast is a Rust CLI that reimplements R SCOPer's `spectralClones()` algorithm for B cell clonotyping. It reads AIRR-format TSV files, assigns clone IDs via spectral clustering, and writes annotated output — a drop-in replacement for the `run_scoper.R` script in the nf-immcantation Nextflow pipeline.

**Why Rust?** R SCOPer's SOCK cluster parallelism uses TCP sockets between R processes. On large samples (>500K sequences), one worker's long-running VJL group causes idle workers' TCP connections to silently drop, producing `Error in unserialize(socklist[[n]])`. scoper-fast uses rayon thread parallelism, eliminating the TCP issue entirely.

---

## Architecture

```
AIRR TSV input(s)
  → io.rs          Parse TSV, preserve all columns
  → grouping.rs    VJL grouping (V gene × J gene × junction length)
  → main.rs        Parallel dispatch (rayon par_iter over groups)
    Per group:
    → distance.rs  Column-bucketing Hamming distance matrix
    → kernel.rs    KDE-based epsilon, adaptive RBF kernel, affinity, Laplacian
    → kde.rs       FFT-binned Gaussian KDE (used by kernel.rs)
    → eigen.rs     LAPACK dsyevd eigendecomposition, k determination
    → kmeans.rs    Lloyd's k-means with nstart restarts
    → hclust.rs    Ward's hierarchical clustering (alternative)
    → spectral.rs  Pipeline orchestration + lev4 validation
  → main.rs        Clone ID renumbering, output writing
```

### Source Modules

| Module | Lines | Tests | Purpose |
|--------|-------|-------|---------|
| `io.rs` | 63 | 0 | AIRR TSV reader/writer. Reads multiple input files, preserves all columns. |
| `grouping.rs` | 358 | 8 | VJL grouping with union-find for ambiguous V/J calls. Filters for heavy chains, max_n, mod3. Matches R's `groupGenes()` + junction length partitioning. |
| `distance.rs` | 181 | 7 | Hamming distance matrix with column-bucketing optimization (matching `fastDist.cpp` in R SCOPer). |
| `kde.rs` | 327 | 12 | FFT-binned Gaussian KDE matching R's `density()`. Linear binning to 512 grid points, Gaussian kernel via rustfft. Used for epsilon estimation and k_up determination. |
| `kernel.rs` | 191 | 4 | `infer()` epsilon estimation, adaptive RBF kernel matrix, affinity matrix construction (with auto-threshold), Laplacian matrix. |
| `eigen.rs` | 210 | 4 | Direct LAPACK FFI (`dsyevd_` via `#[link(name = "openblas")]`). Symmetric eigendecomposition, eigenvalue normalization, k determination via log-gap heuristic on KDE mode. |
| `kmeans.rs` | 225 | 5 | Lloyd's k-means with configurable nstart restarts. Pcg64 RNG (deterministic, seed-configurable). Returns 1-indexed cluster assignments. |
| `hclust.rs` | 96 | 3 | Ward's hierarchical clustering via the `kodama` crate. Deterministic alternative to k-means for validation. |
| `spectral.rs` | 325 | 6 | Pipeline orchestration. Chains lev2 (special cases) → lev3 (spectral clustering) → lev4 (affinity validation via connected components). |
| `main.rs` | 266 | 0 | CLI (clap), rayon thread pool, per-group dispatch, global clone ID renumbering, output file writing. |
| `lib.rs` | 9 | 0 | Module declarations. |

---

## Build Instructions

### Prerequisites

- Rust toolchain (1.70+)
- OpenBLAS with LAPACK (for eigendecomposition)
- conda environment with both (e.g., `presto`)

### Setup

```bash
# Activate conda env with Rust + OpenBLAS
conda activate presto

# Create symlink if conda only ships .so.0
ln -sf $CONDA_PREFIX/lib/libopenblas.so.0 $CONDA_PREFIX/lib/libopenblas.so

# Build
cargo build --release

# Run (OpenBLAS must be on LD_LIBRARY_PATH)
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:$LD_LIBRARY_PATH
./target/release/scoper-fast --help
```

### Build Notes

- `build.rs` provides `-L $CONDA_PREFIX/lib` to the linker via `cargo:rustc-link-search`.
- `eigen.rs` uses `#[link(name = "openblas")]` on the `extern "C"` block — not `ndarray-linalg`.
- BLAS thread count is forced to 1 at runtime (`OPENBLAS_NUM_THREADS=1`) to avoid contention with rayon.

---

## CLI Usage

```
scoper-fast \
  --input <file.tsv> [--input <file2.tsv> ...] \
  --outname <prefix> \
  --method novj \
  [--v_call v_call] \
  [--j_call j_call] \
  [--junction junction] \
  [--clone clone_id] \
  [--locus locus] \
  [--threshold <float>] \
  [--base_sim 0.95] \
  [--iter_max 1000] \
  [--nstart 1000] \
  [--seed 12345] \
  [--clustering kmeans|ward] \
  [--max_n 0] \
  [--first] \
  [--mod3] \
  [--threads 0] \
  [--verbose]
```

| Flag | Default | Description |
|------|---------|-------------|
| `--input` | required | One or more AIRR TSV input files |
| `--outname` | required | Output file prefix (path + sample name) |
| `--method` | `novj` | Cloning method (`novj` only in v0.1.0) |
| `--threshold` | auto | Distance threshold; auto-inferred via KDE if omitted |
| `--base_sim` | `0.95` | Base similarity for lev2 early-exit |
| `--iter_max` | `1000` | Max k-means iterations per restart |
| `--nstart` | `1000` | Number of k-means random restarts |
| `--seed` | `12345` | RNG seed for k-means initialization |
| `--clustering` | `kmeans` | Clustering algorithm: `kmeans` or `ward` |
| `--max_n` | `0` | Max non-ATCG characters in junction (0 = exclude any) |
| `--first` | `false` | Use only the first V/J allele (ignore ambiguous calls) |
| `--mod3` | `false` | Require junction length divisible by 3 |
| `--threads` | all | Number of rayon threads (0 = auto) |
| `--verbose` | `false` | Print per-group progress |

### Output Files

| File | Description |
|------|-------------|
| `{outname}_clone-pass.tsv` | AIRR TSV with `clone_id` column appended |
| `{outname}_scoper_summary.txt` | Sample, method, sequence count, clone count, VJL group count |
| `{outname}_vjl_groups.tsv` | VJL group table (group ID, size, V/J calls, junction length) |

---

## Pipeline Stage Walkthrough

### 1. VJL Grouping (`grouping.rs`)

Sequences are grouped by V gene, J gene, and junction length. Ambiguous calls (e.g., `IGHV1-2*01,IGHV1-2*02`) are handled via union-find: if sequence A has V genes {V1, V2} and sequence B has {V2, V3}, all three V genes are merged into one group. This matches R's `alakazam::groupGenes()`.

### 2. Distance Matrix (`distance.rs`)

Pairwise Hamming distances between unique junctions. Uses column-bucketing for efficiency (matching R SCOPer's `fastDist.cpp`): for each column position, sequences with the same nucleotide get distance 0, others get +1.

### 3. Kernel and Affinity (`kernel.rs`)

- **`infer()`**: Estimates epsilon (bandwidth) from the distance matrix. Collects unique positive pairwise distances, computes KDE (`kde.rs`), finds valleys — epsilon is the first valley position.
- **Kernel matrix**: Adaptive RBF kernel using local sigma (k-nearest-neighbor distance).
- **Affinity matrix**: Thresholds the kernel matrix — pairs with distance > threshold get affinity 0.
- **Laplacian**: D^(-1/2) * A * D^(-1/2) symmetric normalized Laplacian.

### 4. Eigendecomposition and k (`eigen.rs`)

- Calls LAPACK `dsyevd_` on the Laplacian.
- Eigenvalues are sorted ascending and normalized to [0,1].
- KDE on eigenvalues determines `k_up` (upper bound for k search) as the count of eigenvalues below the KDE mode + 1.
- k is chosen as the position of the largest log-gap in eigenvalues[1..k_up].

### 5. Clustering (`kmeans.rs` or `hclust.rs`)

Eigenvectors corresponding to the k smallest eigenvalues are rounded to 6 decimal places (matching R). Then either:
- **k-means**: Lloyd's algorithm with `nstart` random restarts, keeping the best by WCSS.
- **Ward's**: Hierarchical agglomerative clustering, cut at k clusters.

### 6. Validation (`spectral.rs`, lev4)

Clusters are validated against the affinity matrix: within each cluster, connected components are found via union-find. Disconnected sub-clusters are split into separate clones. This catches cases where spectral clustering groups sequences that have zero affinity.

---

## Mapping to R SCOPer

| scoper-fast | R SCOPer (`Functions.R`) | Notes |
|-------------|--------------------------|-------|
| `grouping.rs` | `prepare_db()` + `groupGenes()` | Union-find on V/J genes |
| `distance.rs` | `fastDist.cpp` | Column-bucketing Hamming |
| `kernel::infer()` | `infer()` (line 59) | Epsilon from KDE valleys |
| `kernel::kernel_matrix()` | `krnlMtxGenerator()` | Adaptive RBF |
| `kernel::make_affinity()` | `makeAffinity()` | Threshold-based |
| `kernel::laplacian_matrix()` | `laplacianMtx()` | Symmetric normalized |
| `eigen.rs` | `eigen()` + density + log-gap | k determination |
| `kmeans.rs` | `kmeans()` | Lloyd's with nstart |
| `spectral::lev4` | `passToClustering_lev4()` | Connected components |
| `spectral::lev2` | `passToClustering_lev2()` | Early-exit special cases |
| `spectral::lev3` | `passToClustering_lev3()` | Full spectral pipeline |

---

## Key Design Decisions

1. **Direct LAPACK FFI** over `ndarray-linalg`: Avoids the `ndarray-linalg` crate's complex build system and version coupling. A single `extern "C"` block in `eigen.rs` calls `dsyevd_` directly.

2. **FFT-binned KDE** over naive KDE: O(n log n) vs O(n²). Linear binning to 512 grid points matches R's `density()` default. Uses `rustfft` for the convolution.

3. **Pcg64 RNG** over Mersenne-Twister: Faster, smaller state, deterministic. The seed is configurable via `--seed` for reproducibility.

4. **rayon par_iter** over manual threading: VJL groups are independent — trivially parallelizable. rayon handles work-stealing automatically.

5. **Ward's clustering option**: Added for validation purposes — deterministic clustering isolates upstream pipeline differences from RNG noise.

---

## Known Limitations

- **novj method only.** The `vj` method (SHM-weighted dissimilarity) is not yet implemented (Phase 2).
- **No PDF plots.** The pipeline's `_spectral_density.pdf` and `_clone_summary.pdf` are not generated. These require a plotting library not yet integrated.
- **ARI ~0.95 vs R SCOPer.** Inherent to different LAPACK/FFT implementations. See `2026-08-14-benchmarking.md`.
