# Replaying the MAPS mouse contact example

The authors’ deposited mm10 example provides preprocessed long and short contact files, the narrowPeak anchors, genomic features, regression inputs and fitted outputs for each of 19 autosomes and chromosome X. The 7 May 2023 run uses 10 kb bins and a 1 Mb range. The independent controls begin with those released FEATHER contact files. The source, runtime identities and full reference inventory are recorded in [RUNTIME.json](RUNTIME.json) and [REFERENCES.json](REFERENCES.json). [Original example](https://github.com/ijuric/MAPS/tree/21222de72b30457365af378a84e27a9b05f86e36/examples/outputs/test_set1)

| Comparison at 10 kb | Fitted pairs | Candidate pairs | Final BEDPE rows |
|---|---:|---:|---:|
| Positive Poisson, 19 autosomes and X | 10,468 | 58 | 54 |
| Negative binomial, chromosomes 1–5 | 3,550 | 14 | 13 |
| Positive Poisson, 19 autosomes with the first chr1 AND anchor excluded | 10,309 | 58 | 54 |

Native and upstream preparation matched the 12,885 ordered rows in all 40 released regression input tables. Both also produced the original per-chromosome QC totals. For the three model runs, the verifier compared all fitted columns, all candidate columns and their order, all summary statistics, and all 14 BEDPE columns. The native cluster caller and both formatters matched the directly executed R workflow, including ties at the cluster summit. [Numerical comparisons](ORIGINAL-COMPARISON.json)

All 54 published 10 kb interactions matched the new original-software run across coordinates, counts, expected counts, FDR, labels, sizes, scores and summit indicators at the recorded tolerance. The complete published fits show 45,931 numeric fields outside that tolerance across seven model-output columns. The largest absolute differences were 0.1963 in the refitted expectation and 0.0417 in FDR. The publication does not establish the cause of this difference. The fixed 2023 upstream tables remain available for direct use. [Historical and per-field comparisons](ORIGINAL-COMPARISON.json)

The earlier, separately released expected BEDPE has 47 interactions with 5 kb anchors. Using the genuine 5 kb mouse MboI features with the 2023 FEATHER inputs produced 11,402 prepared pairs and 37 final interactions. All 37 coordinate pairs occur in the earlier BEDPE. Ten earlier calls were absent. Among the 37 shared pairs, 30 cluster types, 35 summit flags and zero read counts matched the earlier deposit. The native and upstream commands matched each other on all 37 current results. The older deposit does not document the complete FEATHER input lineage required to attribute these differences. [Matched-resolution comparison and feature reference](ORIGINAL-FIVE-KB.json)

## Statistical scope and diagnostics

The original R caller fits each chromosome’s AND and XOR groups separately. Each first-stage regression uses log effective length, GC, mappability, distance and short-read coverage as covariates. The refit retains observations with a first-stage tail probability greater than the reciprocal of that group’s size. The original code computes its FDR adjustment within each group and its Bonferroni multiplier across all tested groups. Candidate pairs meet count ≥12, observed/expected ≥2 and FDR <0.01. The formatter keeps clustered contacts and singletons with FDR <0.0001. [GPL source](https://github.com/HuMingLab/MAPS/blob/0dfac91b74f465f49b130ef3007de1857d62ba66/bin/MAPS/MAPS_regression_and_peak_caller.r)

- **Full-example negative-binomial fitting failed** in the chr6 XOR dispersion estimate with the installed MASS. The packaged diagnostic reports the failure and omits partial output. The five-chromosome result above establishes the smaller run's behavior. For the full example, the documented positive-Poisson configuration completed.
- **To apply the original bin filter**, omit the explicit model option and use autosome-only input. The five-argument R parser fails when its sex-chromosome branch changes the type of the argument vector. Its six-argument path ignores the filter when the model is explicit. Review the packaged warning and select a configuration appropriate for the intended cohort.
- Original post-fit processing exits successfully before writing a loop table when no candidates pass. When all candidates are singletons the R classifier fails before defining the rank cutoff. The native program exposes these distinct outcomes. For a chromosome whose fitted probabilities are all exactly zero, the original replacement code leaves 1,111,111 in that field and consequently reports negative cluster scores. Such scores are unsuitable for interpreting statistical significance. [Five original classifier controls](ORIGINAL-EDGES.json)
- The original Python routine has a first-peak special case that can remove the preceding bin even when a later peak covers it. The packaged native workflow preserves this behavior. [Preparation comparison](ORIGINAL-PREPARE-EDGE.json)

## Reproduction and restoration

The following commands start from an empty validation directory. Set `PY` to a Python 3.9 environment with pandas 1.3.4 and NumPy 1.21.4, `R` to a compatible Rscript, `JAR` to the tested application, and `S` to the absolute path of `tools/literature/maps`. Both original R models require VGAM and MASS. Formatting additionally requires data.table. The full runs used R 4.6.2, VGAM 1.1-14, MASS 7.3-65 and data.table 1.18.99. Release 1.18.6.1 of data.table produced byte-identical outputs from all three model runs. [Runtime record](RUNTIME.json)

```sh
python3 "$S/original_references.py" --refs refs --out source-inventory.json
python3 "$S/original_control.py" --refs refs --work direct --python "$PY" --rscript "$R"
python3 "$S/original_compare.py" --refs refs --direct direct --work comparisons --jar "$JAR" --python "$PY" --rscript "$R" --out comparison.json
python3 "$S/original_edges.py" --refs refs --work edge-cases --jar "$JAR" --rscript "$R" --out edges.json
python3 "$S/original_prepare_edge.py" --refs refs --work first-peak --jar "$JAR" --python "$PY" --out first-peak.json
python3 "$S/original_fivekb.py" --refs refs --work five-kb --jar "$JAR" --python "$PY" --rscript "$R" --out five-kb.json
```

The main reference bundle contains the 133 original files byte-for-byte. Restore the versioned objects with the commands below. The secondary 5 kb file belongs directly under `refs`. The JSON manifests supply source Git blob IDs, complete SHA-256 digests and the independently read back GCS generations. [Primary reference](REFERENCES.json) · [5 kb reference](ORIGINAL-FIVE-KB.json)

```sh
mkdir -p refs
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/maps/ijuric-21222de7-mm10-10kb/original-test-set1.tar#1796559591238392' original-test-set1.tar
echo '43d25050443dcfee5538a0a352b79770b65c070c7735dae1855184486bafc517  original-test-set1.tar' | sha256sum -c -
tar -xf original-test-set1.tar -C refs
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/maps/ijuric-21222de7-mm10-5kb/mm10-features-5kb.tsv#1796560163291387' refs/mm10-features-5kb.tsv
echo 'd93ec4b6c9ad0403a43e2bb7b565ab83be9702384288592643c1704997d61183  refs/mm10-features-5kb.tsv' | sha256sum -c -
```
