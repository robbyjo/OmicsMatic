# Original GWAS benchmark and comparison

The released GWAS_E2G_benchmarking 1.0 workflow evaluated the deposited human PBMC B-cell Multiome prediction map against all 94 released UK Biobank fine-mapping tables. The original Snakemake and R code completed 104 steps for genome-wide gene linking and its baseline. An independent chromosome-22 overlap and curve comparison completed 110 steps. The native implementation reproduced all 1,671 result rows and all integer counts. Across 26,364 numerical values, the largest finite absolute difference was 4.98 × 10⁻¹³. [Original MIT-licensed workflow](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/tree/c43bee694c6abfa1cf54477fc433ba8e370ded18) · [All direct results](ORIGINAL-COMPARISON.json)

| Original operation | Study input and result |
| --- | --- |
| Baseline | PoPS and nearest-TSS baselines on all 31 eligible traits in the silver-standard table produced 62 rows. The native rank ledger contains 27,418 rows. |
| Individual gene linking | All 10,370,062 released candidate pairs from PBMC B cells entered preprocessing. The individual branch received 489,070 unthresholded variant/prediction intersections. It returned 62 rows across 31 traits with and without PoPS. |
| Group gene linking | The upstream `ALL` biosample group contained this same one cell type. The group branch received 4,465 gene-retaining intersections after thresholding at 0.177 and returned 62 rows. For lymphocyte count, individual precision/recall was 0.50/0.272727 and group precision/recall was 0.666667/0.181818. Both input scopes and labels are retained. |
| Fixed overlap | The chromosome-22 control supplied chromosome-matched GWAS, prediction and background sites. The original genome partition retained 134,553 background observations. Both individual and group rows enter the same Bonferroni calculation. All 50 rows match the packaged CLI. |
| Enrichment–recall curve | The original workflow returned 1,435 rows at 49 thresholds. The input comprised 15,432 unthresholded GWAS/prediction intersections and 852,920 background/prediction intersections. |
| Pooling | On the complete original input tables, the original R helper functions and packaged CLI agreed for all 49 pooled curve thresholds, one fixed-overlap row, two model/PoPS rows and two baseline rows. Pooling these selected observations includes their repeated trait and biosample contributions. [Grouped results](ORIGINAL-POOLING.json) |

**Background availability.** The original study's Synapse file download returned HTTP 403. Its cited Broad LDSC archive has moved to a requester-pays bucket. The tested chromosome-22 comparison uses the public GRCh38 1000 Genomes European variant-site BIM distributed by Dartmouth, converted to one-base BED intervals. The same chromosome restriction was applied to the original GWAS files and B-cell map. Reproducing the historical genome-wide enrichment requires access to the study's own background, or independent verification of its full reconstruction. [Synapse v1 source](https://www.synapse.org/Synapse:syn52264319) · [Public chromosome-22 control](https://rcweb.dartmouth.edu/Szhao/QBS148-statsgen/e2/ldsc/1000G.EUR.hg38.22.bim) · [Public recovery records](REFERENCES.json)

**Missing data and empty results.** The genuine linking evaluator fails when every intersection trait falls outside the silver-standard table. Both original overlap routines fail on a header-only GWAS intersection paired with a populated merged variant table. The packaged CLI reports `FAIL2` and explains which inputs to check. A nonempty intersection whose scores all fall below the requested curve threshold succeeds with a header and zero rows in both implementations. [Direct and packaged diagnostics](ORIGINAL-LIMITS.json)

## Reproduce the source comparison

Use Linux x86-64, a Python 3.11+ validation interpreter, and a Python 3.9–3.11 interpreter for the Snakemake environment. Provide R and the packages recorded in the runtime receipt, plus BEDTools 2.31.1. The validated host used Python 3.9.19 for Snakemake 7.32.4 and R 4.6.2. The setup program checks every one of the 28 original workflow, configuration and license files against the pinned source archive. A separate installation reproduced the complete runtime receipt. [Runtime and package versions](RUNTIME.json)

Restore the workflow archive and chromosome-22 BIM with the generation-specific commands in `REFERENCES.json`. The previously archived `PBMC_17_B.tsv.gz` is 738,172,676 bytes and has SHA-256 `7bc0912799211882bd8db85586c6ce8846c30cdd14543256eb53f4a562ea2d24`. Its original generation-specific restore command is in the B-cell reference record. Use private, writable paths for analysis runs. [Benchmark reference files](REFERENCES.json) · [Complete B-cell map](../sce2g/P153-BCELL-REFERENCES.json)

```sh
repo=/path/to/OmicsMatic
code="$repo/tools/literature/gwas-e2g-benchmarking"
docs="$repo/docs/literature/gwas-e2g-benchmarking"
refs=/absolute/path/to/restored-references
runs=/absolute/path/to/new-runs
runtime=/absolute/path/to/new-runtime
jar=/absolute/path/to/omicsmatic-0.4.1.jar
mkdir -p "$runs/upstream"
tar -xzf "$refs/GWAS_E2G_benchmarking-v1.0.tar.gz" -C "$runs/upstream" --strip-components=1
python3 "$code/setup_original.py" --archive "$refs/GWAS_E2G_benchmarking-v1.0.tar.gz" \
  --prefix "$runtime" --python /path/to/python3.9 --allow-install --allow-download \
  --expected "$docs/RUNTIME.json" --out "$runs/runtime.json"
for mode in genome-linking chromosome22
do
  python3 "$code/original_benchmark.py" --case "$mode" --runtime "$runtime" \
    --upstream "$runs/upstream" --predictions "$refs/PBMC_17_B.tsv.gz" \
    --chr22-bim "$refs/1000G.EUR.hg38.22.bim" --out "$runs/$mode"
done
for script in original_compare original_pool original_limits
do
  python3 "$code/$script.py" --jar "$jar" --upstream "$runs/upstream" \
    --runs "$runs" --out "$runs/$script-output"
done
```

The genome-wide gene-linking targets read the full GRCh38 prediction and GWAS tables. The background and distal-partition files are co-outputs of an upstream rule. Only the distal genome partition from that rule contributes to the genome-wide linking and baseline estimates. The study paper's full Figure 2 performance separately pools its published biosample and trait combinations. [Upstream rule definitions](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/tree/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/rules) · [Paper release](https://doi.org/10.1038/s41588-026-02695-8)
