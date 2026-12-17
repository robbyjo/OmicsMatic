# Precomputed MutPred2 missense scores

[P174, In silico prediction](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824617/) used precomputed scores and published cutoffs to assess human KDM2A missense variants. This native command matches supplied scores and applies the study's evidence thresholds. It neither runs MutPred2 nor predicts scores. **Computational evidence alone cannot establish a diagnosis or clinical classification.** Do not count concordant computational predictors as independent evidence. The calibration and interpretation guidance are in [Pejaver et al., 2022, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9748256/).

## Match a score table

Use tab-separated UTF-8 files, optionally gzipped with a `.gz` suffix. These synthetic examples use placeholder identifiers.

```sh
java -jar omicsmatic.jar mutpred2-scores annotate --input requests.tsv \
  --scores scores.tsv --build GRCh38 --out matched
```

`requests.tsv` has a unique nonmissing `id` and one forward genomic allele per row. Specify selectors whenever the applicable transcript or protein is known.

```text
id	chrom	pos	ref	alt	transcript	protein
q1	chr1	700	A	G	tx.1	pr1
q2	1	700	A	G	NA	NA
```

`scores.tsv` is a normalized table of **raw** MutPred2 scores. Provide one context per row. Use `NA` or `.` for an unavailable transcript, protein or score. Confirm tool version, provenance and the appropriate human missense context before preparing the table. The command cannot establish these from a column name. It accepts neither raw multi-transcript vectors nor rank scores as a substitute.

```text
build	chrom	pos	ref	alt	transcript	protein	MutPred2_score
GRCh38	1	700	A	G	tx.1	pr1	0.829
GRCh38	1	700	A	G	tx.2	pr2	0.310
```

- Use `GRCh38` or `GRCh37` consistently. The command checks the score table's build and any `build` column in the request. Positions are one-based. Use chromosomes 1–22, X, Y or MT, with an optional `chr` prefix. Use distinct uppercase single-base A, C, G or T alleles. There is no coordinate or strand conversion.
- Transcript and protein selectors are optional in the request. An omitted column, `NA` or `.` leaves that selector unspecified. Identifiers match exactly, including versions. No alias mapping occurs. In the example, q1 matches one score and q2 is ambiguous.
- `annotations.tsv` preserves request order, requested and selected context, matching row count, score, status, category and Table S2 color. Multiple contexts remain `ambiguous_context` even when scores agree. Within a context, repeated identical values collapse with a warning. Conflicting values, including a mixture of missing and observed scores, remain `conflicting_scores`. The program never chooses the maximum.

## Apply thresholds directly

For a reviewed single score per row, run

```sh
java -jar omicsmatic.jar mutpred2-scores evidence --input selected.tsv --out evaluated
```

`selected.tsv` needs unique `id` and `MutPred2_score` columns. Both modes accept decimals in [0,1] without rounding before comparison. Use up to 64 characters and decimal scales from −128 through 128. Use `NA` or `.` for a missing score. `evidence.tsv` records status, score and category. Both modes provide `summary.tsv` with counts by status, category and color.

| Raw score | Evidence category | P174 color |
|---|---|---|
| [0, 0.010] | BP4_strong | Green |
| (0.010, 0.197] | BP4_moderate | Green |
| (0.197, 0.391] | BP4_supporting | Green |
| (0.391, 0.737) | indeterminate | Yellow |
| [0.737, 0.829) | PP3_supporting | Red |
| [0.829, 0.932) | PP3_moderate | Red |
| [0.932, 1] | PP3_strong | Red |

**Read `WARNINGS.md`, `analysis-status.json` and each row's status.** An exit of 0 can still mean no request had a usable score. `NA` indicates missing or unresolved evidence. Yellow indicates an observed score between the two supporting cutoffs. Check genomic coordinates and build for missing records, then check reference, alternate, transcript and protein mismatches. Resolve ambiguous contexts or conflicting scores at the source. Exit 3 (`SKIP3`) requires restoring missing input files. Exit 2 (`FAIL2`) requires correcting the reported data or options. Retry with a fresh output directory. Failed runs publish no result tables.

## Published numerical check

The [verifier](mutpred2-scores/verify.py) downloads the [P174 article](https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/PMC12824617.1.xml), [Table S2 on PDF page 27](https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/mmc1.pdf#page=27), [Table S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/mmc2.xlsx) and [calibration table](https://pmc-oa-opendata.s3.amazonaws.com/PMC9748256.1/PMC9748256.1.xml) in memory and checks their SHA-256 hashes. It reads only the numerical annotation sheet from the workbook.

S2 identifies MutPred2 and MANE Select NM_012308.3. S5 labels its raw column `MutPred_score`. **Only for these eleven rows**, the verifier confirms exact equality against S2 by unique GRCh38 chromosome 11 position before using those scores. None of the rank scores matches the printed value. This comparison does not establish that other sources' `MutPred_score` fields represent MutPred2. S5 supplies one Ensembl transcript per row and a predictor protein identifier. Neither table establishes the underlying model build.

A reversed source order tests the allele and context lookup. All eleven raw values and all eleven PDF cell colors match. Applying the published cutoffs gives one PP3 moderate, three BP4 supporting and seven indeterminate results. Only the three color directions are directly visible in S2. Additional synthetic checks exercise threshold boundaries, missing values and ambiguous contexts.

Use an existing writable `SCRATCH` directory and a Python environment with pdfplumber and openpyxl (tested with 0.11.9 and 3.1.5 respectively). The verifier removes temporary comparison tables and saves aggregate results.

```sh
python -I -B -X utf8 docs/literature/mutpred2-scores/verify.py --source SCRATCH \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-report.json
```
