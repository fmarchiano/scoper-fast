# scoper-fast: Design Specification

## Context

SCOPer is an R package in the Immcantation framework that assigns B cell clonotypes from AIRR-Seq data. Its `spectralClones()` function uses spectral clustering to group sequences into clones based on junction similarity (and optionally V/J mutation profiles).

**The problem:** SCOPer's parallelism uses R's SOCK cluster (TCP sockets between processes). When a VJL group has 20K+ sequences, one worker runs for 30+ minutes while others sit idle. The idle workers' TCP connections silently drop, causing `Error in unserialize(socklist[[n]])`. This fails non-deterministically on large samples (>500K sequences). The only reliable workaround is `nproc=1` (sequential), which is slow.

**The solution:** `scoper-fast` — a standalone Rust CLI that reimplements the `spectralClones()` algorithm. It uses OS threads via rayon (no TCP sockets), making the parallelism problem disappear entirely. It reads AIRR TSV, performs spectral cloning, and writes AIRR TSV with `clone_id` — a drop-in replacement for the R call in the nf-immcantation Nextflow pipeline.

**Goal:** Identical (or near-identical) cloning results to R SCOPer, with both `novj` and `vj` methods, and dramatically better scaling for large samples.

---

## 1. Data Flow

```
AIRR TSV input(s)
  → Parse, retain all columns
  → Filter: heavy chains only (IGH/TRB/TRD via locus or v_call)
  → Filter: max_n (degenerate characters in junction)
  → Filter: mod3 (junction length divisible by 3, optional)
  → VJL grouping:
      1. Extract gene from allele (IGHV1-2*01 → IGHV1-2)
      2. Group by V gene + J gene (union-find for ambiguous calls)
      3. Sub-partition by junction length
  → Per-group spectral clustering (rayon parallel):
      1. Find unique sequences
      2. Compute distance matrix
      3. [vj] Compute mutation/likelihood matrices → weighted dissimilarity
      4. Spectral pipeline: kernel → affinity → Laplacian → eigen → k-means → validate
      5. Map unique-cluster IDs back to all sequences
  → Renumber clone IDs globally (sequential integers)
  → [Optional] Compute inter/intra-clonal distances + effective threshold
  → Write AIRR TSV with clone_id column
  → Write summary files (VJL groups, inter/intra distances, effective thresholds)
```

---

## 2. CLI Interface

Matches the R `run_scoper.R` script's calling convention:

```
scoper-fast \
  --input sample.tsv \
  --outname sample_out \
  --method novj \
  --v-call v_call \
  --j-call j_call \
  --junction junction \
  --clone clone_id \
  --locus locus \
  --threshold 0.15 \           # optional supervising cutoff (fraction of junction length)
  --base-sim 0.95 \            # base similarity for equal-distance case (default: 0.95)
  --iter-max 1000 \            # k-means max iterations (default: 1000)
  --nstart 1000 \              # k-means random restarts (default: 1000)
  --max-n 0 \                  # max non-ATCG chars in junction (default: 0)
  --first \                    # use only first V/J call (default: false, union-find)
  --mod3 \                     # filter junctions not divisible by 3
  --summarize-clones \         # compute inter/intra distances + effective threshold
  --threads 0 \                # 0 = auto-detect (default: 0)
  --verbose
```

### Outputs (matching run_scoper.R)

| File | Description |
|------|-------------|
| `{outname}_clone-pass.tsv` | Input TSV with `clone_id` column added |
| `{outname}_vjl_groups.tsv` | VJL group summary (v_call, j_call, junction_length, counts) |
| `{outname}_inter_intra.tsv` | Inter/intra-clonal distances (if `--summarize-clones`) |
| `{outname}_eff_threshold.tsv` | Per-VJL-group effective thresholds (if `--summarize-clones`) |
| `{outname}_scoper_summary.txt` | Text summary (counts, method, parameters) |

Plots (spectral density, clone summary) and clonality measures (Shannon entropy, Gini, etc.) are NOT produced by scoper-fast. These are downstream analytics that the Nextflow pipeline can generate from the TSV outputs using a lightweight R script.

### vj method additional flags

```
  --method vj \
  --germline germline_alignment \  # column name (default)
  --sequence sequence_alignment \  # column name (default)
  --targeting-model <path> \       # 5-mer targeting model file (optional)
```

---

## 3. VJL Grouping

### 3.1 Gene extraction from allele calls

AIRR v_call/j_call fields contain allele-level calls like `IGHV1-2*01` or ambiguous calls like `IGHV1-2*01,IGHV1-3*02`.

**Gene extraction:** Strip allele suffix `*XX` → `IGHV1-2`. For ambiguous calls, split on `,`, extract gene from each, deduplicate.

```
IGHV1-2*01           → {IGHV1-2}
IGHV1-2*01,IGHV1-3*02 → {IGHV1-2, IGHV1-3}
```

### 3.2 VJ grouping with ambiguity (first=false, default)

When `first=false` (the pipeline default), sequences with ambiguous calls merge with ALL matching gene groups. This requires a connected-components algorithm:

**Example:**
- Seq A: V=`IGHV1-2`, J=`IGHJ4`
- Seq B: V=`IGHV1-2,IGHV1-3`, J=`IGHJ4` (ambiguous V)
- Seq C: V=`IGHV1-3`, J=`IGHJ4`

Seq B's V call contains both `IGHV1-2` and `IGHV1-3`, so it connects A's group and C's group → all three merge.

**Implementation:** Union-find (disjoint-set forest) on `(v_gene, j_gene)` pairs:
1. For each sequence, generate all `(v_gene, j_gene)` combinations from its call lists
2. Union all these pairs into one connected component
3. Each connected component is a VJ group
4. Sub-partition each VJ group by junction length → VJL group

When `first=true`, only the first allele in each call is used (no ambiguity resolution needed).

### 3.3 Locus filtering

Before grouping, filter to heavy chains only:
- If `locus` column exists: keep rows where locus ∈ {IGH, TRB, TRD}
- If no `locus` column: derive from v_call using gene name prefix (IGHV→IGH, TRBV→TRB, TRDV→TRD)

This matches `defineClonesScoper`'s behavior (lines 1456-1472 of Functions.R).

---

## 4. Pairwise Distance Matrix

### 4.1 Match semantics (getDNAMatrix gap=0)

The distance matrix uses Hamming distance with special character handling:

| Pair | Match? | Rationale |
|------|--------|-----------|
| Same base (A-A, C-C, G-G, T-T) | Yes | Identity |
| N vs any base (A, C, G, T) | Yes | N = ambiguous, matches anything |
| N vs N | Yes | Both ambiguous |
| ? vs ? | Yes | Gap matches itself |
| ? vs any base | No | Gap doesn't match bases |
| ? vs N | No | Gap doesn't match N |
| Different bases (A-C, etc.) | No | Mismatch |

Distance = junction_length - matches. All junctions in a VJL group have the same length (guaranteed by grouping).

### 4.2 Algorithm: Column-bucketing (matching fastDist.cpp)

The existing C++ uses a column-bucketing approach that is more cache-friendly than the naive pairwise comparison:

```
For each position p in [0, L):
    Bucket sequences by their character at position p: A[], C[], G[], T[], N[], ?[]
    
    // Same-base matches: all pairs within each bucket
    For each bucket B in {A, C, G, T}:
        For each pair (i, j) in B: matches[i][j] += 1
    
    // N matches any known base (bidirectional) and other N's
    K = A ∪ C ∪ G ∪ T
    For each (n, k) where n ∈ N, k ∈ K: matches[n][k] += 1; matches[k][n] += 1
    For each pair (i, j) in N: matches[i][j] += 1
    
    // ? matches only itself
    For each pair (i, j) in ?: matches[i][j] += 1

distance[i][j] = L - matches[i][j]
distance[i][i] = 0
```

**Complexity:** O(L × n²) worst case, but with very small constants because the bucketing avoids comparing every pair at every position — only pairs within the same bucket interact.

### 4.3 Rust implementation strategy

For the Rust implementation, we use `ndarray::Array2<f64>` for the distance matrix (LAPACK needs f64 later):

1. **Encode sequences** as `Vec<u8>` (0=A, 1=C, 2=G, 3=T, 4=N, 5=?) — same encoding as fastDist.cpp
2. **Column-bucketing** with the same logic, but operating on a flat `Array2<f64>` instead of R's IntegerMatrix
3. **Potential SIMD optimization** (Phase 3): For the common case where there are no N's or ?'s, the inner loop can be vectorized to compare 32 positions at once using AVX2

### 4.4 Why spectralClones uses alakazam::pairwiseDist instead of fastDist_rcpp

The R code for `spectralClones_helper` calls `alakazam::pairwiseDist(seq, dist_mat=getDNAMatrix(gap=0))` instead of the faster `fastDist_rcpp`. This is because `pairwiseDist` returns a matrix with named rows/columns (sequence names), which the upstream code relies on. In scoper-fast, we track sequence-to-index mapping separately, so we can use the fast column-bucketing approach directly.

---

## 5. Spectral Clustering Pipeline

### 5.1 Unique sequence deduplication

**Method novj:**
- Deduplicate by junction sequence only
- Track mapping: unique_index → [original_indices]

**Method vj:**
- Deduplicate by `paste(sequence_alignment, junction, germline_alignment, sep="|")`
- Track mapping: unique_index → [original_indices]

If only 1 unique sequence → return single clone (all sequences in same clone).

### 5.2 Special cases (passToClustering_lev2)

Before running the full spectral pipeline, check for trivial cases:

```
n = number of unique sequences
bs = (1 - base_sim) * junction_length

If n == 1:
    → one clone

If all off-diagonal distances are the same value d:
    If d > bs: → all singletons (each sequence is its own clone)
    Else: → one clone

If max(distance_matrix) <= bs:
    → one clone (all sequences close enough)

Otherwise: → proceed to full spectral pipeline (lev3)
```

### 5.3 Kernel matrix (krnlMtxGenerator)

Adaptive Radial Basis Function (RBF) kernel. The key innovation is per-sequence epsilon estimation.

#### 5.3.1 Epsilon estimation (infer function)

For each row i of the distance matrix, `infer()` estimates an epsilon (bandwidth) by finding a density gap in the sorted distances:

```
Input: vec = distance_matrix[i, :] (all distances from sequence i)
vec = sort(vec)
n = length(vec)

Step 1: Smooth density gap search (if n > 2)
    Run Gaussian KDE on vec (see §5.7 for KDE details)
    Find local minima: indices where diff(sign(diff(y))) == +2
        (i.e., y goes from decreasing to increasing → a valley)
    Among all local minima, pick the one with the lowest y value (deepest valley)
    d = the x-coordinate of that deepest minimum
    If a gap was found:
        d = max(vec[vec <= d])  # snap to nearest actual distance value
        If that max is 0: d stays as-is (the gap value)

Step 2: Fallback (if no gap found, or n <= 2)
    diffVec = diff(vec)  # first differences of sorted distances
    If all positive differences are the same value:
        d = ceiling(mean(vec))
    Else:
        x = index of largest difference
        d = vec[x] if vec[x] != 0, else mean(vec[x], first positive distance)

Return d (the epsilon for this sequence)
```

#### 5.3.2 Kernel computation

```
epsilon[i] = infer(distance_matrix[i, :])  for each i

K[i, j] = exp(-distance[i,j]² / (epsilon[i] * epsilon[j]))
K[j, i] = K[i, j]  (symmetric)
K[i, i] = 1

Replace NaN with 1 (occurs when distance and epsilon are both 0)
```

### 5.4 Affinity matrix (makeAffinity)

Sparsify the kernel matrix by zeroing out entries where the original distance is too large:

**If threshold is provided:**
```
thd = threshold * junction_length
affinity[i, j] = kernel[i, j]  if distance[i, j] <= thd
                 0              otherwise
```

**If no threshold:**
```
nearest_dist[i] = min(distance[i, j] for j where distance[i,j] > 0)
thd = max(nearest_dist)  (ignoring NAs)
affinity[i, j] = kernel[i, j]  if distance[i, j] <= thd
                 0              otherwise
```

**Special case:** If the affinity matrix is diagonal (all off-diagonal entries are 0), every sequence is a singleton clone. Return immediately.

### 5.5 Laplacian matrix

Unnormalized graph Laplacian:

```
D = diagonal matrix where D[i,i] = sum(affinity[i, :])
L = D - affinity
```

### 5.6 Eigendecomposition and k determination

#### 5.6.1 Eigendecomposition

Full dense eigendecomposition of the symmetric Laplacian using LAPACK's `dsyevd`
(divide-and-conquer, called via direct FFI against the conda-provided OpenBLAS):
```
(eigenvalues, eigenvectors) = dsyevd(L)  # returns ascending order
```

R's `eigen()` returns eigenvalues in **decreasing** order and reverses them.
LAPACK's `dsyevd` returns them in **ascending** order directly (no reversal needed).

Then rescale to [0, 1]:
```
eigen_vals_scaled = (eigen_vals - min) / (max - min) * (1 - 0) + 0
```

If all scaled eigenvalues are 0: every sequence is a singleton clone.

#### 5.6.2 k upper bound via density peak

```
kde = density(eigen_vals_scaled)  # Gaussian KDE, Silverman bandwidth
peak_x = kde$x[which.max(kde$y)]  # x-coordinate of density peak
k_up = count(eigen_vals_scaled < peak_x) + 1

If k_up is NA or ∈ {1, 2}: k_up = n  (no useful upper bound)
```

#### 5.6.3 k determination via eigengap

```
log_diffs = [log10(eigen_vals_scaled[i]) - log10(eigen_vals_scaled[i-1]) for i in 2..k_up]

Count leading NaN/NA/Inf values (from log of 0 or negative values):
    nas = count of invalid entries at the start

If all entries are invalid:
    k = nas + 1
Else:
    k = nas + argmax(log_diffs[nas:]) + 1  (1-indexed)

If k == n: all singletons
```

#### 5.6.4 k-means on eigenvectors

```
eigenvectors = eigenvectors from the eigendecomposition  # columns are eigenvectors
# Pick k smallest eigenvectors (they correspond to the k smallest eigenvalues)
# Since R returns eigenvectors in columns, sorted by decreasing eigenvalue:
X = eigenvectors[:, (n-k+1):n]   # last k columns = k smallest eigenvalues

# Round to 6 decimal places (matches R: round(eigenVecs, 6))
X = round(X, 6)

# Run k-means with nstart random restarts
clusters = kmeans(X, centers=k, iter_max=iter_max, nstart=nstart)
```

### 5.7 Gaussian KDE (matching R's density())

The `infer()` function and the k-determination step both use R's `density()` function. We must replicate its exact behavior:

#### Bandwidth: Silverman's rule (bw.nrd0)

```
hi = sd(x)
iqr = IQR(x) = Q3 - Q1
    (using type-7 quantiles: Q_p = x[j] + (x[j+1] - x[j]) * h
     where j = floor((n-1)*p) + 1, h = (n-1)*p - floor((n-1)*p), 1-indexed)
lo = min(hi, iqr / 1.34)
If lo == 0: lo = hi
If lo == 0: lo = abs(x[1])
If lo == 0: lo = 1
bw = 0.9 * lo * n^(-0.2)
```

#### Density estimation (FFT-binned, matching R's `density()`)

```
n_grid = 512  (R's default)
grid = evenly spaced from (min(x) - 3*bw) to (max(x) + 3*bw), 512 points
delta = grid spacing = (to - from) / (n_grid - 1)
```

scoper-fast uses the same FFT-binned convolution approach as R's `density()`:

1. **Linear binning:** Each data point distributes weight to its two nearest grid bins
   proportionally. If a point falls 30% between grid[j] and grid[j+1], bin[j] gets
   70% and bin[j+1] gets 30%. Total weight across all bins = n (number of data points).

2. **FFT convolution:** The Gaussian kernel is constructed in the time domain on the
   same grid, wrapped for circular convolution (symmetric around index 0). Both the
   bins (zero-padded to 2×n_grid) and the kernel are FFT'd, multiplied element-wise
   in the frequency domain, then inverse-FFT'd. This is O(M log M) where M = 1024,
   independent of the number of data points.

3. **Normalization:** The raw convolution output is divided by (M × n) to account for
   FFT scaling and data count, clamped to non-negative, then rescaled so the density
   integrates to 1 via trapezoidal rule.

This matches R's `density()` output to ~0.01% relative error, which is critical for
reproducing R's gap detection in `infer()` and k upper-bound estimation in the spectral
pipeline. The `rustfft` crate provides the FFT.

**Performance advantage:** Direct evaluation is O(n × M) per call. FFT-binned is
O(n + M log M). Since `infer()` calls `density()` once per row of the distance matrix
(n times per VJL group), this reduces from O(n² × M) to O(n² + n × M log M) — a
significant speedup for large VJL groups (e.g., 3879 sequences → ~7.5B vs ~19M ops).

### 5.8 k-means (Lloyd's algorithm with random restarts)

R's `kmeans()` with `nstart > 1` runs:
1. `nstart` independent k-means runs, each with a random initialization
2. Each run uses Lloyd's algorithm until convergence or `iter.max` iterations
3. Returns the run with the lowest total within-cluster sum of squares (WCSS)

#### Initialization (Forgy method — R's default)

For each restart:
1. Randomly sample k data points as initial centers (without replacement)

#### Lloyd's iteration

```
Repeat until convergence or iter_max:
    Assignment: assign each point to nearest center
    Update: recompute center as mean of assigned points
    If no assignments changed: converged
```

#### Convergence

WCSS = sum over all clusters c: sum over points x in c: ||x - center_c||²

**Non-determinism:** k-means results vary with random initialization. Since we can't replicate R's exact random state, the cluster assignments may differ. However:
- The lev4 post-processing (§5.9) corrects many discrepancies
- Validation uses partition comparison (ARI), not exact ID matching

### 5.9 Cluster validation (passToClustering_lev4)

After k-means, verify that cluster assignments are consistent with the affinity graph. For each k-means cluster, check that all members are connected through non-zero affinity edges. If not, split into connected components.

```
For each cluster z (from k-means):
    Extract the affinity submatrix for sequences in cluster z
    Find connected components in this submatrix (non-zero entries = edges)
    If multiple components: split into separate clones

Return updated cluster assignments
```

The connected-components algorithm in the R code uses an iterative merging approach:
1. For each sequence i in the cluster, find all sequences j where affinity[i,j] ≠ 0
2. Merge these neighbor sets into groups using set-union
3. Each final group becomes a separate clone

In Rust, we can use union-find for cleaner O(n·α(n)) performance.

### 5.10 Clone ID assignment

After per-group clustering:
1. Within each VJL group: clone IDs are `"{group_index}_{cluster_id}"`
2. Map unique-sequence cluster IDs back to all original sequences (duplicates get same clone ID)
3. After all groups are processed: renumber clone IDs to sequential integers (1, 2, 3, ...)
4. Sort output by clone_id
5. Convert clone_id to string

---

## 6. vj Method: Mutation-Weighted Dissimilarity

The `vj` method extends `novj` by incorporating V/J region mutation profiles to weight the junction distance.

### 6.1 Sequence preparation

1. **Junction distance matrix:** Same as novj (Hamming distance on junction sequences)

2. **Germline/sequence alignment processing:**
   - Extract `germline_alignment` and `sequence_alignment` columns (IMGT-gapped)
   - Trim junction/CDR3 region from both (positions `IMGT_V_length+1` to `IMGT_V_length+junction_length`)
   - Pad ragged ends with N
   - Compute consensus germline (if multiple germlines in group):
     For each position, take the most frequent base. If tied, use the "catchAll" method
     from shazam::consensusSequence — majority vote with ties broken deterministically.
     If all germlines are identical, use that single germline directly.
   - Trim all to minimum common length

### 6.2 Mutation matrix

For each pair of sequences, compare mutations relative to the consensus germline:

```
For each position p:
    mutation_i = germline[p] → sequence_i[p]  (recorded as "G<dist>S" string, e.g., "A0A" for no mutation)
    mutation_j = germline[p] → sequence_j[p]
    
    If both positions are mutated (distance != 0) and mutation_i == mutation_j:
        shared_mutations += 1
        nonmutability *= (1 - avg_mutability_at_position_p)
    
    If position is mutated in sequence_i: total_mutations += 1
    If position is mutated in sequence_j: total_mutations += 1

Normalize:
    nu = 2 / (informative_positions_i + informative_positions_j)
    shared_matrix[i,j] = 2 * nu * shared_mutations
    total_matrix[i,j] = nu * total_mutations
    mutability_matrix[i,j] = nonmutability  (product of (1 - mutability))
```

`informative_positions` = count of A, C, G, T in the sequence (excluding N, gaps).

This computation is already in C++ (`pairwiseMutMatrixRcpp`). The Rust implementation replicates the same logic.

### 6.3 Mutability model

The `targeting_model` parameter provides a 5-mer mutability model (from shazam). For each position p, the mutability score is looked up using the 5-mer centered at p in the germline:

```
motif = germline[p-2:p+3]  (5-mer)
mutability[i, p] = targeting_model.mutability[motif]
```

Positions within 2bp of the edges get mutability 0. NA values are replaced with 0.

For scoper-fast, we need to:
1. Define a file format for the targeting model (tab-delimited: 5-mer → mutability)
2. Load it at startup if `--targeting-model` is provided
3. If not provided, `mutability_matrix` is all 1's (no mutability weighting)

### 6.4 Likelihood matrix

```
sigma_sh = sd(upper_triangle(shared_matrix))
sigma_tot = sd(upper_triangle(total_matrix))

If sigma_sh is NA or 0:
    likelihood_matrix = all zeros (no preference among pairs)
Else if sigma_tot is NA or 0:
    x = 1 - exp(-shared² / (2 * sigma_sh²))
    likelihood_matrix = mutability * x
Else:
    x = 1 - exp(-shared² / (2 * sigma_sh²))
    y = exp(-(total - shared)² / (2 * sigma_tot²))
    likelihood_matrix = mutability * x * y

diagonal(likelihood_matrix) = 1
```

### 6.5 Weighted dissimilarity

```
dissimilarity = junction_distance * (1 - likelihood)
```

**Fallback:** If the VJ weighting had no effect (dissimilarity == junction_distance everywhere) or if any row sums to 0, fall back to novj method (junction distance only).

---

## 7. Inter/Intra-Clonal Distance Summary

When `--summarize-clones` is set, compute distances between and within clones:

### 7.1 Per-VJL-group computation

For each VJL group:
1. Get all unique junction sequences, labeled by clone_id
2. Compute pairwise Hamming distance matrix (same semantics as §4)
3. For each clone: **intra-clonal distance** = max(distances within clone) / junction_length
4. For each pair of different clones: **inter-clonal distance** = min(distances between clones) / junction_length

### 7.2 Effective threshold

Find the density crossover point between intra-clonal and inter-clonal distance distributions:

```
If both intra and inter have > 5 data points (with distance > 0):
    Compute KDE of intra distances (on shared grid [min, max])
    Compute KDE of inter distances (on same grid)
    Find x-values where the densities cross (sign change in intra > inter)
    Filter crossings to range [mean(intra) - sd(intra), mean(inter) + sd(inter)]
    effective_threshold = mean of remaining crossings, rounded to 2 decimal places
Else:
    effective_threshold = NA
```

---

## 8. Parallelism Strategy

### 8.1 Coarse-grained: rayon over VJL groups

VJL groups are completely independent. Use `rayon::par_iter()` over all groups. Rayon's work-stealing scheduler naturally handles the skewed group sizes — small groups complete quickly, freeing threads for the large ones.

This replaces R's SOCK cluster entirely:
- **No TCP sockets** → no connection drops
- **No serialization** → no `unserialize` errors
- **Work-stealing** → no idle workers while one grinds on a huge group

### 8.2 BLAS thread control

The eigendecomposition calls LAPACK (via direct FFI to OpenBLAS), which can use multi-threaded BLAS internally. To prevent rayon threads and BLAS threads from fighting for cores:

```
Set OPENBLAS_NUM_THREADS=1 (or MKL_NUM_THREADS=1)
Let rayon use all available cores for group-level parallelism
```

This is controlled at startup via environment variables.

### 8.3 Memory-aware concurrency limiting

For large VJL groups, each group allocates multiple n×n f64 matrices:
- Distance matrix: n² × 8 bytes
- Kernel matrix: n² × 8 bytes  
- Affinity matrix: n² × 8 bytes
- Laplacian matrix: n² × 8 bytes
- Eigenvectors: n² × 8 bytes

For n=20,000: each matrix is 3.2 GB, total ~16 GB per group.

**Strategy:** Before processing, estimate peak memory per group from n_unique². If estimated memory exceeds a configurable threshold (default: auto-detect from available RAM), limit rayon's parallelism for large groups using a semaphore or channel-based approach:

```
small groups (n < 5000, < 800 MB total): unlimited parallelism
medium groups (5000 ≤ n < 15000): limited to max 2 concurrent  
large groups (n ≥ 15000): sequential (one at a time)
```

---

## 9. Module Layout

```
scoper-fast/
  Cargo.toml
  src/
    main.rs              # CLI entry point, argument parsing, orchestration
    io.rs                # AIRR TSV reading/writing, column preservation
    grouping.rs          # VJL grouping: gene extraction, union-find, junction length
    distance.rs          # Hamming distance matrix (column-bucketing)
    spectral.rs          # Full spectral pipeline: lev2 → lev3 → lev4
    kernel.rs            # infer(), krnlMtxGenerator(), makeAffinity(), laplacianMtx()
    eigen.rs             # Eigendecomposition wrapper, k determination
    kmeans.rs            # k-means with nstart random restarts
    kde.rs               # Gaussian KDE (density estimation, bandwidth)
    mutations.rs         # [Phase 2] VJ mutation matrices, likelihoods
    summary.rs           # Inter/intra distances, effective threshold
    lib.rs               # Re-exports for testing
  tests/
    integration.rs       # End-to-end tests with small AIRR TSV fixtures
  benches/
    distance_bench.rs    # Microbenchmark distance computation
    spectral_bench.rs    # Microbenchmark full pipeline on known data
  scripts/
    compare_partitions.py  # ARI comparison of R vs Rust output
    generate_fixtures.R    # Generate test fixtures from R SCOPer
  doc/
    (this file)
```

---

## 10. Dependencies

```toml
[package]
name = "scoper-fast"
version = "0.1.0"
edition = "2021"

[dependencies]
clap = { version = "4", features = ["derive"] }
csv = "1"
ndarray = "0.16"
libc = "0.2"
rayon = "1.10"
rand = "0.8"
rand_pcg = "0.3"
indicatif = "0.17"
log = "0.4"
env_logger = "0.11"
serde = { version = "1", features = ["derive"] }
indexmap = "2"
rustfft = "6"
num-complex = "0.4"
```

**Key dependency choices:**

| Crate | Purpose | Rationale |
|-------|---------|-----------|
| `ndarray` | Dense matrices | Industry standard for scientific computing in Rust. |
| Direct LAPACK FFI (`dsyevd_`) | Eigendecomposition | Links against system OpenBLAS via `#[link(name = "openblas")]`. Avoids the `ndarray-linalg` / `openblas-src` build system complexity. |
| `csv` | TSV parsing | Handles quoting, escaping, and streaming. |
| `rayon` | Thread parallelism | Work-stealing, zero-overhead. |
| `rand` + `rand_pcg` | k-means initialization | Pcg64 is fast and sufficient for k-means random starts. |
| `indicatif` | Progress bars | Shows VJL group progress during processing. |
| `indexmap` | Ordered hash maps | Preserves column order when reading/writing TSV. |
| `rustfft` | FFT | For FFT-binned KDE matching R's `density()` exactly. |

**NOT using external crates for:**
- **LAPACK binding:** Direct FFI call to `dsyevd_` (symmetric eigendecomposition, divide-and-conquer). Only one LAPACK routine is needed; a full binding crate adds build complexity without benefit. Requires `libopenblas.so` in the link path (conda env provides this).
- **k-means:** Hand-rolled (~80 lines). R's kmeans has specific nstart behavior we need to match exactly.
- **KDE:** Hand-rolled (~120 lines). FFT-binned convolution matching R's `density()` with Silverman bandwidth (bw.nrd0).

---

## 11. Validation Strategy

### 11.1 Unit tests

Each module has unit tests comparing against known R outputs:

- **distance.rs:** Compare against `fastDist_rcpp` output for known sequences (with N and ? characters)
- **kde.rs:** Compare against R `density()` output for known distributions
- **kernel.rs:** Compare `infer()` and kernel matrix against R output for small matrices
- **kmeans.rs:** Verify convergence and WCSS calculation (not exact cluster assignments due to non-determinism)
- **grouping.rs:** Compare VJL groups against `alakazam::groupGenes()` output

### 11.2 Integration tests

End-to-end comparison using the ExampleDb dataset from SCOPer:

```R
# Generate reference output
library(scoper)
data(ExampleDb)
result <- spectralClones(ExampleDb, method="novj", nproc=1, summarize_clones=TRUE)
write.table(as.data.frame(result), "reference_output.tsv", sep="\t", row.names=FALSE)
```

### 11.3 Partition comparison (ARI)

Since k-means is non-deterministic, clone IDs won't match exactly. Use Adjusted Rand Index (ARI) to compare partitions:

```python
# scripts/compare_partitions.py
from sklearn.metrics import adjusted_rand_score
import pandas as pd

r_output = pd.read_csv("r_clone-pass.tsv", sep="\t")
rust_output = pd.read_csv("rust_clone-pass.tsv", sep="\t")

# Merge on sequence_id to align rows
merged = r_output.merge(rust_output, on="sequence_id", suffixes=("_r", "_rust"))
ari = adjusted_rand_score(merged["clone_id_r"], merged["clone_id_rust"])
print(f"ARI: {ari}")  # 1.0 = identical partitions
```

ARI = 1.0 means the partitions are identical (just with different labels). ARI > 0.99 is acceptable given k-means non-determinism.

### 11.4 Full-scale validation

Run on the Briney 2019 subset data (the same samples used for maskprimers-fast validation):
1. Run R SCOPer on the subset
2. Run scoper-fast on the same input
3. Compare ARI per sample
4. Compare VJL group assignments (these should be deterministic and identical)
5. Compare inter/intra distance distributions

---

## 12. Phased Implementation Plan

### Phase 1: Core novj pipeline

**Deliverable:** scoper-fast handles `--method novj` and produces identical VJL groups and near-identical clone assignments.

1. **io.rs** — AIRR TSV reader/writer preserving all columns
2. **grouping.rs** — Gene extraction, union-find for ambiguous calls, junction length partitioning
3. **distance.rs** — Hamming distance matrix with column-bucketing
4. **kde.rs** — Gaussian KDE matching R's `density()` with Silverman bandwidth
5. **kernel.rs** — `infer()`, `krnlMtxGenerator()`, `makeAffinity()`, `laplacianMtx()`
6. **eigen.rs** — Full eigendecomposition via ndarray-linalg, k determination
7. **kmeans.rs** — k-means with nstart random restarts
8. **spectral.rs** — Full pipeline (lev2/lev3/lev4), special cases
9. **main.rs** — CLI, rayon parallelism, clone ID renumbering
10. Integration tests against R SCOPer

### Phase 2: vj method

**Deliverable:** scoper-fast handles `--method vj` with mutation-weighted dissimilarity.

1. **mutations.rs** — Germline consensus, junction trimming, mutation matrix, mutability model loading
2. Likelihood matrix computation
3. Weighted dissimilarity and fallback logic
4. Integration tests for vj method

### Phase 3: Summary outputs + optimization

**Deliverable:** Full feature parity with run_scoper.R (minus plots).

1. **summary.rs** — Inter/intra distances, effective threshold, VJL group table
2. Memory-aware concurrency limiting for large groups
3. SIMD distance computation (if profiling shows it matters)
4. Benchmark on full Briney dataset
5. Nextflow module integration

---

## 13. Risks and Mitigations

| Risk | Impact | Mitigation |
|------|--------|------------|
| KDE bandwidth mismatch vs R | Wrong epsilon estimates → wrong clusters | Implement bw.nrd0 exactly; validate on known distributions; compare intermediate values |
| Eigendecomposition numerical differences | Slightly different eigenvalues → different k | Use same LAPACK routine (dsyevd); allow small tolerance; compare eigenvalue vectors |
| k-means non-determinism | Different cluster assignments per run | lev4 validation corrects most differences; ARI comparison; increase nstart if needed |
| groupGenes ambiguity resolution | Wrong VJL groups → wrong everything | Test with known ambiguous V/J call patterns; compare group assignments exactly |
| Memory for 20K groups | OOM on large samples | Memory-aware concurrency; estimate per-group memory; process large groups serially |
| OpenBLAS build complexity | Hard to cross-compile | `openblas-static` for self-contained binary; Docker build for Nextflow |
| Targeting model format (vj) | Can't load shazam's R object | Define TSV format; provide R script to export model |

---

## 14. Reference: Key R Functions → Rust Modules

| R Function (Functions.R) | Line | Rust Module | Notes |
|--------------------------|------|-------------|-------|
| `spectralClones()` | 1222 | main.rs | Entry point, delegates to defineClonesScoper |
| `defineClonesScoper()` | 1255 | main.rs | Orchestration: prepare → group → cluster → renumber |
| `prepare_db()` | 481 | grouping.rs | Filtering + VJL grouping |
| `spectralClones_helper()` | 2037 | spectral.rs | Per-group method dispatch |
| `passToClustering_lev2()` | 2168 | spectral.rs | Special case handling |
| `passToClustering_lev3()` | 2210 | spectral.rs | Core spectral pipeline |
| `passToClustering_lev4()` | 2296 | spectral.rs | Affinity-based cluster validation |
| `findGapSmooth()` | 65 | kde.rs | KDE-based gap detection |
| `infer()` | 85 | kernel.rs | Per-row epsilon estimation |
| `krnlMtxGenerator()` | 114 | kernel.rs | Adaptive RBF kernel |
| `makeAffinity()` | 141 | kernel.rs | Threshold-based sparsification |
| `laplacianMtx()` | 149 | kernel.rs | Unnormalized Laplacian |
| `rangeAtoB()` | 159 | eigen.rs | Eigenvalue rescaling |
| `likelihoods()` | 166 | mutations.rs | Gaussian kernel likelihood |
| `pairwiseMutions()` | 185 | mutations.rs | Mutation matrix computation |
| `pairwiseMutMatrixRcpp()` | RcppMutation.cpp:10 | mutations.rs | Core mutation counting (Rcpp) |
| `fastDist_rcpp()` | fastDist.cpp:40 | distance.rs | Column-bucketing distance (Rcpp) |
| `calculateInterVsIntra()` | 336 | summary.rs | Post-clustering summary |
