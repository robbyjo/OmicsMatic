# Original ANGSD male X-chromosome contamination

The adapter runs ANGSD’s original simple count writer and `misc/contamination` from source. P002 used ANGSD 0.935 through nf-core/eager. The EAGER command counts bases on GRCh37 X:5000000–154900000 at mapping and base quality ≥30, then runs the contamination executable with the bundled CEU HapMap. The matching upstream HapMap has SHA-256 `ac4e7f8a3d3600662edd8b3e4de54f7d2cf854bff114bc96e534c6a50d9cabf4`. Release 0.944 is also available. The four estimator rows correspond to Methods 1 and 2, each evaluated with the old and new likelihood. [EAGER study implementation](https://github.com/nf-core/eager/blob/10bfbdff86607f816c4e1819e8ede0f5f00ea2ac/main.nf#L2616-L2617) · [ANGSD methods](https://github.com/ANGSD/angsd/wiki/Contamination) · [Pinned releases and qualified binaries](ORIGINAL-SOURCE.json)

## Private installation and analysis

Use a Linux host with Git, GNU make, C and C++ compilers, autoconf, automake, and development headers for zlib, bzip2, xz, curl and OpenSSL. The installer compiles the selected ANGSD release and pinned HTSlib in a private directory. The two original programs are independently verified against the resulting installation receipt at each execution where used. [Private build script](../../../tools/literature/angsd/install_runtime.sh)

~~~sh
sh tools/literature/angsd/install_runtime.sh 0.935 "$PWD/angsd-0.935"
java -jar omicsmatic-0.4.1.jar angsd original \
    --revision 0.935 --runtime "$PWD/angsd-0.935" \
    --bam sample.bam --region X:5000000-154900000 \
    --hapmap HapMapChrX.gz --seed 7 --threads 2 \
    --print-counts true --out new-result
~~~

Use one indexed, coordinate-sorted BAM from a male individual, or supply `--counts existing.icnts.gz` from one chromosome and one sample. The original representation contains five little-endian integers per record, the position and the counts for A, C, G and T. Use a population allele-frequency file appropriate to the suspected contaminant and a coordinate build matching the data. The packaged examples use GRCh37. The estimator applies frequency, position, depth, transversion and site-spacing filters. Each retained focal site needs all eight neighboring count positions. The program captures both source point estimates and their jackknife standard errors. To reproduce the historical default sampling behavior, use `--seed 0`. Specify a positive seed for a repeatable Method 2 draw. [Command and estimator source](https://github.com/ANGSD/angsd/blob/fe3546fd4a8cb1f7462799b38b0aac620ca40fe0/misc/contamination.cpp)

The output includes `estimates.tsv`, the complete `estimator.log`, and the generated `counts.icnts.gz` when starting from BAM. `--print-counts true` also runs the original diagnostic and returns its HapMap and per-position rows in `source-counts.tsv`. GCS recovery details include whole-file checksums and generation identifiers. [Reusable reference recovery](ORIGINAL-REFERENCE.json)

## Warnings and actions

- **Single-thread ML jackknife.** The original single-thread branch passes an incorrect optimizer context and can return misleadingly small ML standard errors. The independent measured-data controls reproduced this discrepancy while preserving the point estimates. Use `--threads 2` for the threaded implementation. The adapter retains the original values and marks single-thread results with a warning. [Aggregate benchmark checks](ORIGINAL-COMPARISON.json)
- **Unavailable estimates.** With no qualifying depth, the source can write four rows of `nan`. Inspect the number of surviving focal positions, the population panel and the eight flanking bases. A negative MoM estimate remains available as emitted by the original method. With `--skip-ml true`, Method 1 writes its original −1 sentinel and Method 2 still computes the likelihood estimates.
- **SKIP3** identifies the missing BAM, index, counts, panel or matching runtime. Restore the specified item or install the named revision. If the environment disallows installation, record the analysis as skipped. **FAIL2** reports malformed counts, incompatible options or a caller failure. Inspect `WARNINGS.md`, `counter.log`, and `estimator.log` before retrying in a fresh output directory.

The original reference benchmark covers two independently measured male 1000 Genomes intervals and a controlled admixture of their reads. Details include an unreportable depth control and a transversion-only run. [Six-profile comparison](ORIGINAL-COMPARISON.json) · [Private scientific output recovery](ORIGINAL-RETENTION.json)
