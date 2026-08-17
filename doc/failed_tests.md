# scoper-fast Failed Tests & Rejected Approaches

**Date:** 2026-08-17

---

## Test: Switching LAPACK eigensolver from `dsyevd` to `dsyev`

### Hypothesis

The ARI gap (~0.05) between scoper-fast and R SCOPer is caused by different LAPACK eigendecomposition algorithms. scoper-fast uses `dsyevd` (divide-and-conquer), while R's `eigen()` calls `dsyev` (QR iteration). Switching scoper-fast to `dsyev` should produce eigenvalues closer to R's, cascading into better KDE peak agreement, better k determination, and higher ARI.

### What was changed

In `src/eigen.rs`, replaced the `dsyevd_` FFI declaration and calls with `dsyev_` (same LAPACK interface minus the `iwork`/`liwork` integer workspace parameters). The backup was kept as `eigen.rs.dsyevd` for easy revert.

### Results (sample 316188_1-1, 95,147 sequences, 1,671 VJL groups)

| Metric | dsyevd (original) | dsyev (tested) |
|--------|-------------------|----------------|
| Clone count | 5,065 | 5,198 |
| R SCOPer clone count | 5,151 | 5,651 |
| ARI vs R SCOPer | **0.951** | **0.935** |
| Runtime | 20s | 11m 39s |

### Why it failed

1. **ARI got worse, not better.** Pair-level agreement dropped from 0.951 to 0.935 despite the clone count moving closer in absolute terms (5,198 vs 5,065 against R's 5,151/5,651).

2. **OpenBLAS `dsyev` != R's `dsyev`.** R ships its own reference LAPACK (or links a system LAPACK build), not OpenBLAS. OpenBLAS re-implements the LAPACK routines with different internal optimizations (blocking, vectorization, accumulation order). So switching the algorithm name from `dsyevd` to `dsyev` doesn't actually reproduce R's floating-point path — it just trades one set of numerical differences for another.

3. **35x slower for no benefit.** `dsyev` (QR iteration) is O(n^3) vs `dsyevd` (divide-and-conquer) which is faster in practice on the matrix sizes seen in VJL groups (up to ~4,000 x 4,000). Runtime went from 20s to 11m 39s.

### Conclusion

The remaining ARI gap (~0.05) is an inherent cost of independent implementation: different LAPACK builds, different FFT libraries, different floating-point accumulation order at every stage. Closing it further would require linking R's exact LAPACK and FFT shared libraries, which defeats the purpose of a Rust reimplementation.

**Decision: Keep `dsyevd`.** The 0.95 ARI with 20s runtime is the best trade-off. Reverted `src/eigen.rs` to the `dsyevd` version.
