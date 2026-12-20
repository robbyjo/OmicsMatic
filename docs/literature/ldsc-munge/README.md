# Preparing GWAS summary statistics for LDSC

Use `ldsc-tools munge` with Java 17 or newer. The command converts two-sided GWAS P values to signed Z scores. It accepts a study table and an optional allele panel. No Python installation is needed for analysis.

**Check the effect allele and sample size before using the scores.** The sign describes A1 in the study. Reference matching accepts a swap or a strand complement and keeps both the original allele order and the original sign. Check the genome build, population and ID convention separately. This step neither infers ancestry nor resolves coordinates.

```sh
java -jar omicsmatic-0.4.1.jar ldsc-tools munge --sumstats study.tsv.gz --merge-alleles panel.tsv.gz --out prepared
```

Here is a minimal study with per-variant sample sizes.

```text
SNP A1 A2 P BETA N INFO FRQ
rs1 A C 0.05 -0.03 10000 0.90 0.02
rs2 G T 0.01 0.01 10000 0.99 0.95
```

For a panel with these rows the output starts with rs2, still coded G/T with Z of 2.576. The second row is rs1 with Z of −1.960. The last row contains only the rs3 ID.

```text
SNP A1 A2
rs2 T G
rs1 A C
rs3 A G
```

## Inputs and quality checks

- Use whitespace-separated, unquoted fields and a header. Use a `.gz` suffix for gzip. The optional panel needs unique IDs and the exact headers SNP, A1 and A2. Only the study header uses aliases. Check the resolved fields in `manifest.yaml`.
- Provide SNP, A1, A2, P and a signed statistic. BETA, LOG_ODDS and Z have null zero. OR has null one. For multiple candidates or a custom column, choose one explicitly with `--signed-sumstats SCORE,0` or `--signed-sumstats OR,1`. The statistic determines only the sign. The magnitude comes from the two-sided P value using a log upper normal tail. A negative sign requires a statistic strictly below the null.
- Use exactly one source of sample size. Supply N, both N_CAS and N_CON, or a positive constant via `--N 10000` when the study has no N fields. WEIGHT is an alias of N. Confirm that it contains sample counts. For case-control columns, the program scales each case count by dividing by the mean case fraction among rows tied at maximum total sample size. This is the upstream convention.
- Rows with missing required data and IDs outside the panel leave first. With INFO present, values must be at least `--info-min` (default 0.9). With FRQ, MAF or EAF present, the smaller of f and 1−f must be strictly above `--maf-min` (default 0.01). Comparisons use binary floating point, including at the upper boundary. P must be in (0, 1]. The study pair must be two distinct, strand-unambiguous A/C/G/T bases. Missing INFO fails its filter.
- Keep the first passing occurrence of each ID. Then require per-variant N at least the linearly interpolated 90th percentile divided by 1.5, or a positive `--n-min`. A duplicate cannot replace an earlier row rejected on N. The median signed statistic must be within 0.1 of the null after the N check and before allele matching.
- Memory scales with the panel size or the number of distinct passing IDs when no panel is supplied. For large inputs set a suitable Java heap with `-Xmx` before `-jar`. Use plain or gzip files. This implementation covers a single INFO and frequency column, signed tests and biallelic SNPs. Prepare other formats, multi-INFO inputs, study-count filtering and unsigned statistics separately. Conflicting or malformed fields stop the run.

## Reading the results

**Use results only after exit 0.** Look at `analysis-status.json` and any `WARNINGS.md` before fitting a model. Exit 3 (SKIP3) indicates an unavailable file. Restore the named input. Exit 2 (FAIL2) indicates an error. Correct the reported problem and choose a new output directory. A failed or skipped analysis provides no usable score table.

| File | Interpretation |
| --- | --- |
| `munge.sumstats.gz` | SNP, A1, A2, Z and N in panel order. Without a panel, rows follow first passing study occurrences. Unmatched panel rows have four empty fields. |
| `complete.sumstats.gz` | Same columns and order with blanks removed. Use this file for [rg-batch](../ldsc-batch.md). Provide the appropriate LD reference and weights separately. |
| `qc.tsv` | One reason per excluded study row. Excluded rows and complete rows sum to input rows. Panel blanks count separately. |
| `manifest.yaml` | Input hashes, selected columns, thresholds, effect median, mean unrounded chi-square and counts. |

Both files serialize numeric fields to three decimals. Interpret a warning about a mean chi-square below 1.02 in the context of study power. If INFO or frequency data are absent, check whether the input was already filtered. With a panel, investigate large losses before analysis. A match to one panel does not establish that two studies already use the same effect allele.

## Paper context and checks

[P200](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/) names summary-statistic munging. P024 and P019 report HapMap3 preparation or allele matching. These roles motivate the operation. No author-specific allele panel, historical filters or regression result is inferred. See the [paper-level uses](../catalog-20261220/tool-uses.tsv).

The numerical reference was the unchanged [CBIIT program at 6c67395](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/munge_sumstats.py). The [fixture checks](../../../tools/literature/ldsc-munge/probes.py) compare six successes, including case-control sizes, OR, a P value of 1e−300, panel blanks and sample-size boundaries. They also check four expected rejections. The Python 3 header reader failed on the compressed GWAS fixture. The verifier checks that error and compares Java's gzip result with the unchanged upstream command on identical decompressed input. Both read the compressed allele panel directly.

The [study check](../../../tools/literature/ldsc-munge/study.py) uses the first 16 MiB of the [public IGF-1 file from Hofmeister and Kutalik](https://zenodo.org/records/15687116) under CC BY 4.0. It checks complete BGZF members and drops any partial final record. For each [R036](https://pmc.ncbi.nlm.nih.gov/articles/PMC12527933/) paternal, maternal and additive scan, the script selects ID, ALLELE1, ALLELE0, model P and model beta. The fixed N of 109,385 uses the IGF-1 participant count from [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12527933.1/41586_2025_9357_MOESM1_ESM.pdf). This sensitivity setting cannot reconstruct the unavailable per-variant N. There is no panel or regression fit in this comparison.

| Scan | Chromosome 1 records | Excluded allele pairs | Complete matched output rows |
| --- | ---: | ---: | ---: |
| Paternal | 241,039 | 33,887 | 207,152 |
| Maternal | 241,039 | 33,887 | 207,152 |
| Additive | 241,039 | 33,887 | 207,152 |

All 621,456 rows agreed on order, identifier, both alleles, N and signed Z at serialized precision for both Java output forms. The same variants recur across the three scans.

### Repeating the comparisons

Only these verification scripts need Python. Use an isolated environment with Python 3.14.10, NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3 and bitarray 3.8.0. Extract the [pinned source](https://codeload.github.com/CBIIT/ldsc/zip/6c673952cee74bd5c57aef1555a03b1c015399a0) and set MUNGE to the absolute path of its `munge_sumstats.py`. From the repository root, set JAVA and JAR to the Java executable and current build. Use new output paths.

```sh
python tools/literature/ldsc-munge/probes.py "$JAVA" "$JAR" "$MUNGE" new-probes
curl -fL --range 0-16777215 -o igf1.bgzf.part https://zenodo.org/records/15687116/files/ukb.phenotype_30770.Hofmeister_Nature_2025.txt.gz
python tools/literature/ldsc-munge/study.py "$JAVA" "$JAR" "$MUNGE" igf1.bgzf.part new-study
```

The scripts check source fingerprints. The study script also requires prefix SHA-256 `87d28db0df0a5f3ba8e2c38304ff63ddbbfb9466089c15db7bf5a120800844ea`. If the data source or reference runtime is unavailable, skip that comparison. Check for exit zero and a passing `summary.json` in each output. A nonzero exit requires reviewing the reported difference or prerequisite before claiming agreement.
