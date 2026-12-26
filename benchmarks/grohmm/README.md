# Benchmark groHMM tuning

This standalone Nextflow workflow measures two changes separately. Normal nascent runs never build or load the experimental library.

- `BASELINE` runs the [original tuning script](https://github.com/nf-core/nascent/blob/db4338c6ae6f4efcdc4ef01ca02230276df3a844/bin/grohmm_parametertuning.R) for each pair. Compare it with one `PREPARE` plus all `SHARED` tasks. The R scripts in this directory read the BAMs, count 50 bp windows and build consensus annotations once.
- `GAMMA` runs stock and cached Baum–Welch back to back in separate R sessions on the same worker, using the same prepared inputs. The cache reuses log densities for integer counts 1–4096 only when shape and scale match exactly. Other counts go directly to `dgamma`.

This benchmark compiles a standalone C prototype. It does not measure the Blood container in [#252](https://github.com/nf-core/nascent/pull/252). All arms use the checkout's `bin/grohmm_transcriptcalling.R` for the final refit.

## Run one pair first

From the repository root, use Nextflow 25.10.2, Linux x86-64 and Docker with access to GitHub, Docker Hub and the Seqera container registry. Use a fresh output directory and omit `-resume` for timings. `-C` isolates the benchmark from the pipeline configuration.

```bash
nextflow -C benchmarks/grohmm/nextflow.config run benchmarks/grohmm -with-docker \
    --outdir results/grohmm-smoke
python3 benchmarks/grohmm/summarize.py results/grohmm-smoke
```

The default uses the public S0mR1 BAM and hg19 chromosome 7 annotations at UTS 30 and LtProbB −150. This checks execution and equivalence. One pair cannot measure the savings from sharing inputs across a grid.

## Run the full grid on batch compute

Use a dedicated work directory and a batch config that selects your executor, queue and container runtime. From the same checkout on the launch host, set `BATCH_CONFIG`, `WORK`, `OUT`, `BAM` and `GTF` to paths accessible to that environment. For the GM_0h comparison use the coordinate-sorted ERR2114683 BAM and the matching hg38 `genes.gtf`. For a pooled group, pass a quoted BAM glob and use a new output directory. Do not mix genome assemblies.

```bash
nextflow -C "benchmarks/grohmm/nextflow.config,$BATCH_CONFIG" run benchmarks/grohmm \
    -work-dir "$WORK" --outdir "$OUT" --bam "$BAM" --gtf "$GTF" --full_grid
```

This runs 63 pairs (UTS 5 through 45 by 5, LtProbB −100 through −400 by −50) four times each, plus four winner refits. Budget for 252 tuning fits. The default is one CPU, 6 GB and six hours per task, with up to three concurrent tasks **per process**. Increase memory for a large pool. Keep the same machine type across arms.

## Check equivalence before interpreting speed

After a successful run, copy the entire output directory locally and run `python3 benchmarks/grohmm/summarize.py <directory>` with Python 3.9 or later.

- `verification.txt` reports the winning pair and byte comparisons of all three ordered tuning tables, raw calls and final BED files. The workflow checks grid completeness, preserves the pipeline's CSV hash order for ties and refits from BAM at threshold 1, separate from tuning at 0.1. Calls stay in the `REFIT` work directories.
- `trace.tsv` measures whole tasks. The summary compares time from first start to last completion, CPU seconds estimated from runtime and CPU utilization, and maximum single-task RSS. The two arms compete for workers, so elapsed time includes scheduling gaps. Refits and native builds are excluded.
- `gamma/<UTS>_<LtProbB>/metrics.tsv` and `gamma/refit/metrics.tsv` measure `detectTranscripts` only. The summary sums fit times, not parallel elapsed time. RSS is the R process high-water mark through the fit, including input loading. Stock runs first. Do not extrapolate a single fit's ratio to an entire pipeline.

`BUILD` verifies the source archive checksum and compiles the [pinned groHMM HMM sources](https://github.com/bioc/groHMM/tree/114289a2a69cd7b44473cc0347ad1915b129d3c1/src) twice with identical 17-digit likelihood logging. Only the cached build defines `CACHE_GAMMA`. A small fixture exercises fractional and boundary counts and repeated fits. Each paired task fails on a changed likelihood trace, serialized model or output, including the winner refit. Inspect `stock.trace` and `cached.trace` in its work directory on failure. See [#249](https://github.com/nf-core/nascent/issues/249) for validation status.
