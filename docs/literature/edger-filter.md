# Filter gene counts and sum technical replicates

Use `edger-normalize filter` before [matrix normalization](EDGER_NORMALIZATION.md). It reads feature-by-sample counts, evaluates each feature on the original sample columns, then optionally sums technical replicates of the retained rows. `edger-normalize sum-tech-reps` does just the summation. Both run in Java. For dispersion estimation and differential expression, see [the original edgeR workflow](EDGER_MODELS.md).

**Check the study rule before running.** A threshold on raw counts, a fixed threshold in counts per million (CPM) and edgeR's library-dependent cutoff can retain different genes. The command requires an explicit rule and never guesses replicate membership.

## Small example

Save the following files as tab-separated UTF-8 text.

`counts.tsv`

```tsv
feature_id	a1	b1	a2	b2
wide	20	20	20	20
rare	12	0	0	0
pair	2	2	0	0
high	40	0	40	0
```

`groups.tsv`

```tsv
sample_id	group
a1	A
b1	B
a2	A
b2	B
```

`replicates.tsv`

```tsv
sample_id	replicate_id
a1	A
b1	B
a2	A
b2	B
```

`libraries.tsv`

```tsv
sample_id	library_size
a1	1000000
b1	1000000
a2	1000000
b2	1000000
```

```text
java -jar omicsmatic.jar edger-normalize filter --counts counts.tsv --rule filterByExpr --groups groups.tsv --libraries libraries.tsv --out grouped
java -jar omicsmatic.jar edger-normalize filter --counts counts.tsv --rule p237 --libraries libraries.tsv --replicates replicates.tsv --out merged
java -jar omicsmatic.jar edger-normalize sum-tech-reps --counts grouped/counts.tsv --replicates replicates.tsv --out summed
```

The grouped analysis keeps wide and high. With the supplied library sizes, p237 requires two CPM in at least one of four libraries, so all four rows pass. The separate summation example produces A and B columns with (40, 40) for wide and (80, 0) for high. The replicate IDs represent technical repeats in this example. Never infer them from a treatment group.

## Inputs and rules

Use `feature_id` then unique sample IDs in the counts header. Use a unique, unpadded, unquoted identifier for every feature. Nonnegative finite fractional counts are allowed. Metadata must contain exactly the same samples in column order, one row per sample, starting with `sample_id`. Input names ending in .gz, .bgz or .bgzf are decompressed. Use a fresh output directory.

- **filterByExpr** uses the edgeR 4.10.7 matrix rule. Choose either `--groups` with a second column named `group`, or `--design` with named numeric columns. With neither option, all samples form one group. The base sample requirement is the smallest group size, or the reciprocal of maximum leverage for a design. Like R's `stats::hat`, the calculation adds an intercept and uses a relative QR tolerance of 1e-7 for dependent columns.
- Above `--large-n` (10), multiply only the excess by `--min-prop` (0.7). Require that many samples at or above the CPM cutoff, counting across all groups. The cutoff is `--min-count` (10) divided by the median library size and multiplied by one million. The row sum must also reach `--min-total-count` (15). The count of qualifying samples and row sum use edgeR's 1e-14 tolerance. The per-library CPM comparison is inclusive without tolerance.
- **Library sizes** default to column sums before filtering. For filterByExpr and p237, `--libraries` takes a second column named `library_size`. Provide positive effective sizes (library size × normalization factor) to match a previously normalized DGEList. Use the original library sizes at the stage described in the paper. The command does not estimate factors implicitly.
- **Replicate IDs** use `--replicates` with a second column named `replicate_id`. The output follows first appearance, including nonadjacent columns. A shared ID cannot span different supplied groups or design rows. Only the count matrix is aggregated. Recompute library sizes and normalization factors for the matrix used downstream.

| Rule | What the command checks for each gene | Preparation and limitations |
| --- | --- | --- |
| [p104](https://www.nature.com/articles/s41588-026-02733-5) | ≥5 reads in ≥40% of donors | One cell type at a time, after excluding donors with fewer than five nuclei. This implements the stated count rule. The original filterByExpr arguments are unresolved. |
| [p182](https://doi.org/10.1016/j.ajhg.2024.10.019) | ≥10 reads in ≥158 samples | Literal article threshold. See the differing notebook calculation below. |
| [p183](https://doi.org/10.1016/j.ajhg.2025.11.012) | >6 reads and >0.1 TPM together in ≥20% of samples | Supply `--tpm` with the identical feature IDs and sample columns in order. Both inequalities are strict. |
| [p212](https://doi.org/10.1016/j.ajhg.2025.09.003) | Exclude genes with <5 counts in ≥25% of samples | Run within each study. Exactly one quarter below five triggers exclusion. |
| [p237](https://doi.org/10.1016/j.ajhg.2026.02.014) | ≥2 CPM in ≥25% of samples | Apply before normalization. Where the external data require technical summation, supply the explicit mapping for use after filtering. |

**P182 has three different thresholds.** The article describes 158 samples. The [author notebook](https://hmgubox2.helmholtz-munich.de/public.php/dav/files/Manuscript_code?accept=zip) mentions 168 in text. Its code computes TMM factors, then calls grouped filterByExpr with 240 and 276 samples before removing outliers. The [3.38.4 default method](https://github.com/bioc/edgeR/blob/f5a3bb568a23b34146ac66329a95ee4785093536/R/filterByExpr.R) therefore requires 10 + (240 − 10) × 0.7 = 171 libraries above the CPM cutoff, plus the total count check. Use `--rule filterByExpr --groups groups.tsv --libraries effective.tsv` to model that call. The reported 16,993 retained genes cannot be independently recomputed without the original input matrix.

## Check the results

- `filter.tsv` records each input gene in order, the keep flag, qualifying and minimum sample counts, coverage, total count and its check, and the CPM cutoff where applicable. The standalone sum produces no filter table.
- `counts.tsv` contains retained counts in input feature order. `samples.tsv` records the original columns, destination IDs, pre-filter library sizes and design leverage where applicable. The run manifest includes input hashes and dimensions.
- **Read WARNINGS.md before using the matrix.** With zero retained features, counts.tsv contains just the header. Review thresholds, grouping and library sizes before normalization. **SKIP3** requires restoring a missing input. **FAIL2** requires fixing the named error, such as reordered metadata, a nonfinite value or conflicting options. Neither failure publishes a partial count table. Retry with a new output path.

## Checks against original edgeR

The [P237 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087474/) cites the Lawrence lab [GSE222365](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222365) deposits. We processed both complete deposited count matrices separately. Each contains 57,907 unique feature IDs. We changed the first header from gene to feature_id and kept the sample columns and counts in their published order. These are independent matrix checks. The authors' exact sample subsets and downstream models remain unverified.

| Input | Libraries | Required by p237 | p237 retained | filterByExpr control retained | Both |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Pilot](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222365/suppl/GSE222365_counts_pilot_study.txt.gz) | 10 | 3 | 15,413 | 16,744 | 15,123 |
| [Expanded](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222365/suppl/GSE222365_counts_expanded_study.txt.gz) | 48 | 12 | 15,420 | 15,020 | 15,020 |

The extra edgeR controls treat the pilot as one group and use the dis and par labels in the expanded sample names as two groups. They test the package rules independently of the article criterion. No libraries were merged in these two matrices. Controls with explicit replicate mappings tested aggregation and the order of operations.

For a downstream comparison we recalculated library sizes from the retained counts, estimated TMM factors and calculated log₂ CPM with a prior count of two. This is a declared validation convention. If the analysis requires pre-filter sizes, supply those explicitly. The [comparison results](edger-filter/RESULTS.json) include the maximum absolute errors, group sizes and hashes. P104, P182, P183 and P212 use boundary examples because the original complete matrices were unavailable.

### Repeat the comparisons

The [reference manifest](edger-filter/REFERENCES.json) records the original URLs and hashes. Obtain the two GSE222365 files above in a directory named `published`, or restore the exact archive generation using the recorded commands. The additional external comparison dataset listed in the inventory was left out of the analysis. Use Python 3.11 or newer and R with edgeR 4.10.7. The [checker](../../tools/literature/edger_filter/check.py) calls the [R reference](../../tools/literature/edger_filter/reference.R) and both Java commands from a clean output directory.

```text
python -B tools/literature/edger_filter/check.py --jar omicsmatic.jar --sources published --out expression-check
```

Inspect `checked.json` for 15 comparisons. If R or the pinned package is unavailable, skip this reference comparison and supply a compatible R library before retrying. The Java commands run independently.
