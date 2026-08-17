# SCOPer spectralClones() SOCK Cluster Limitation

## Pipeline step

**SCOPER_HIERARCHICALCLONES** — clonal assignment via `scoper::spectralClones(method="novj")`.
Runs on AWS Fargate via Nextflow. Located in `modules/local/scoper/hierarchicalclones/main.nf`.

## The problem

`spectralClones()` uses R's `parallel::SOCKcluster` for multi-core parallelism. SOCK clusters create child processes connected to the parent via **TCP sockets**. The parent distributes VJL groups (V gene + J gene + junction length) to workers and waits for results.

VJL group sizes are extremely skewed — most are small (10-100 seqs), but dominant groups can have tens of thousands of sequences. A group of 20K sequences requires ~200M pairwise distance comparisons. When one worker gets a massive group, it runs for 30+ minutes while other workers sit idle. R's SOCK cluster has **no heartbeat mechanism**, so idle workers' TCP connections silently drop at the OS level. When the parent tries to read from a dead socket:

```
Error in unserialize(socklist[[n]]) : error reading from connection
```

The error is **non-deterministic** — which VJL groups land on which worker varies per run, and TCP timeout behavior depends on OS/network state and Fargate's networking layer.

## Affected samples

Only large samples trigger this. In the Briney 2019 dataset:

| Sample | Sequences | Outcome |
|--------|-----------|---------|
| 316188_1-1 | ~95K | OK with nproc=4 |
| 316188_2-1 | ~95K | OK with nproc=4 |
| 316188_3-1 | ~95K | OK with nproc=4 |
| 326650_2-1 | ~170K | OK with nproc=4 |
| 326650_3-1 | ~170K | OK with nproc=4 |
| 326650_1-1 | ~539K | Fails with nproc=4 |
| 326651_1-1 | ~700K | Fails with nproc=4 |
| 326651_2-1 | ~1.3M | Fails with nproc=4 |
| 326651_3-1 | ~820K | Fails with nproc=4 |

Reducing from `nproc=16` to `nproc=4` did not fix it — fewer sockets but the root cause (long-running single-worker compute) is unchanged.

## Workaround

Set `nproc=1` — disables SOCK cluster entirely, runs sequentially in the main process. No sockets, no `unserialize` error. Slower (no within-task parallelism) but reliable.

A 1.3M sequence sample may take 2-4 hours instead of ~1 hour, but will complete without errors.

## Resource settings

With `nproc=1`, SCOPer only needs:
- **cpus = 4** (Fargate tier; only 1 core used by R, rest available for OS/IO)
- **memory = 36 GB** (peak RSS observed at ~3 GB for 539K seqs; 36 GB gives headroom for 1.3M)

Previous settings of `cpus=16, memory=120GB` were overkill.

## Potential future fixes

1. **Fork cluster instead of SOCK** — `parallel::makeForkCluster()` uses shared memory (no TCP), but not supported on all platforms and R warns against it.
2. **Chunked VJL processing** — split large VJL groups into sub-batches before passing to workers, so no single worker runs for 30+ minutes. Requires patching SCOPer upstream.
3. **Use `future` backend** — R's `future` package has better timeout handling and can use different parallelism backends. Would require SCOPer to switch from `parallel` to `future`.
4. **Pre-split large samples** — split input by VJL group externally, run SCOPer per-group with `nproc=1`, then merge. Adds pipeline complexity.

## Config locations

- `modules/local/scoper/hierarchicalclones/main.nf` — inline R script, `nproc` setting
- `conf/modules.config` — `cpus` and `memory` for SCOPER_HIERARCHICALCLONES
- `nextflow.config` — aws_batch profile override for SCOPER_HIERARCHICALCLONES
