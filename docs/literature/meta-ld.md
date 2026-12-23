# Prepare ancestry-weighted LD for SuSiE

Use `susie-tools meta-ld` to select shared variants, align the reference to the effect allele and combine signed linkage disequilibrium (LD) matrices. The command runs in Java. It supplies ordered inputs to the [RSS diagnostic](susie-rss-diagnostics.md) and [SuSiE workflow](../vignettes/susie-tools.md).

**Before fitting, verify the reference strand, genome build, sample membership and weights.** A matching pair of allele labels cannot resolve a strand ambiguity. The command performs no lift-over, complement inference, indel normalization or missing-genotype imputation. Review `WARNINGS.md`, `selection.tsv` and `weights.tsv`. If a group cannot represent the study population, obtain a more suitable panel.

## Run a locus

Restore [the P200 archive](meta-ld/REFERENCES.json) to `data` and check its generation and SHA-256. Replace `omicsmatic.jar` with your package. Choose fresh output directories. The example uses the midpoint of two chromosome 6 hits. For a single center, pass one position to `--center-bp`.

```sh
java -jar omicsmatic.jar susie-tools meta-ld --help
java -jar omicsmatic.jar susie-tools meta-ld --input data/summary.tsv --study-n ukb_n,aou_n,mvp_n,bbj_n,finn_n --bfile data/panel --groups data/selected.tsv --weights data/weights.tsv --genome-build GRCh38 --chr 6 --center-bp 133184618,133394072 --radius-bp 500000 --unusable exclude --ld-format plink2 --out midpoint
java -jar omicsmatic.jar susie-tools rss-diagnostic --variants midpoint/variants.tsv --ld midpoint/ld.unphased.vcor1.bin --ld-format plink2 --sample-size 35713 --out diagnostic
```

This run keeps 1,172 variants. Inspect the signed scores, sample weights and small-eigenvalue diagnostic before fitting. **The resulting s is about 0.00432. The paper reports s at most 0.003.** The example is a sensitivity analysis. Obtain the original study inputs before making a replication claim.

## Supply your data

Provide UTF-8 tab-separated tables with headers. Use one human autosome (1–22) per calculation. The inputs must already share the declared genome build and forward strand.

| Input | Required contents |
|---|---|
| `--input` | Unique `variant_id`, integer `chr` and `pos`, uppercase DNA `effect` and `other`, `panel_id`, finite `beta`, positive `standard_error` and the selected sample-count columns. Use a single dot for an explicitly unmatched panel ID. |
| `--study-n` | Comma-separated column names. Each study needs a positive integer at the variant. Zero, NA, a dot or an empty field marks an absent contribution. |
| `--bfile` | Prefix for SNP-major PLINK BED, BIM and FAM files. A supplied panel ID must identify the same chromosome, position and alleles in either order. |
| `--groups` | Columns `fid iid group`. Include each desired FAM pair exactly once. Unlisted people are omitted. Each group needs at least two people. Check relatives explicitly even when parents are unrecorded. |
| `--weights` | Exactly `group effective_n` or `group cases controls`, in that order. Provide one positive effective size or two positive integer counts per group. Use the same group names in both tables. |

The inclusive window uses the exact midpoint even when it falls between bases. Centers may be absent from the shared variants. At most 5,000 shared variants are allowed. The default `--unusable fail` stops at a missing panel match, incomplete call vector or constant group. With `--unusable exclude` these markers leave **all** groups together, keeping the rows comparable. Coordinate and allele discrepancies still fail. `NOT_SHARED` in the selection table gives the missing study columns. `EXCLUDED` identifies the reference problem.

For each group the command computes signed Pearson correlations of hard-call dosages. It multiplies row and column by −1 where the effect allele is BIM allele 2. It averages these matrices with weights proportional to the supplied effective sizes or to `4 × cases × controls / (cases + controls)`. This preserves within-group correlations without adding between-group differences in allele frequency. The weights are fixed across markers. They do not model changes in sample size or overlap across cohorts.

The output follows retained input order. `variants.tsv` gives Z = beta / standard error on the original effect allele. The default `ld.tsv` contains the signed square matrix with row and column IDs. The binary option writes little-endian float64 values in row order and an adjacent `.vars` list. `a1_sign` in the audit is the reference orientation multiplier. Never apply it twice.

**SKIP3** means a required input is unavailable or too few markers or samples remain. Restore the named input, inspect cohort support and check the window. **FAIL2** means an invalid option, an inconsistent input or a failed calculation. Resolve the reported issue and rerun in a new directory. No fit should follow either exit.

## Interpret P200

[Shi et al., AJHG](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/) describe five contributing biobanks, ±500 kb around each lead, an additional chromosome 6 midpoint and weights based on effective sample size. Two index markers lack at least one contribution. Keeping them as centers preserves the intended windows. The [GWAS deposit](https://www.ebi.ac.uk/gwas/studies/GCST90809428) has 13,423,260 records. The window union has 18,759, of which 4,668 have all five study counts and a unique panel match. Variant `6:132799643:A:C` is constant in EAS and excluded in both windows that contain it.

[Figure 1B](https://pmc-oa-opendata.s3.amazonaws.com/PMC13393102.2/gr1.webp) gives 7,303 European and 1,301 East Asian cases. The deposit reports 1,571,536 and 188,415 participants in those strata. This yields relative weights 0.84908 and 0.15092. We did not assign the remaining 365 cases across the other categories. The public NYGC reference has 633 EUR and 585 EAS samples in this calculation. The archive also includes 490 AMR samples with no weight assigned in this example. The roster uses all individuals in each selected group, including relatives. Exact author weights, panel membership and software settings remain unresolved. For RSS we use 35,713, the rounded effective sample size for all 8,969 cases and 1,962,542 controls, consistent with the [power calculation](https://pmc-oa-opendata.s3.amazonaws.com/PMC13393102.2/mmc1.pdf). This is a separate choice from the group weights.

[Results and checksums](meta-ld/RESULTS.json) cover all six matrices and original susieR 0.14.2 fits with up to 10 components and 95% coverage. Every matrix entry was checked independently with NumPy. Java and R null-likelihood estimates agreed within 5 × 10⁻¹¹. Only the first chromosome 8 window met the paper's s threshold.

| Center | Variants kept | Fitted s | Sizes of credible sets |
|---|---:|---:|---|
| 6:133184618 | 1,334 | 0.004375 | 6, 15 |
| 6:133394072 | 1,091 | 0.004162 | 6 |
| 6:133289345 (midpoint) | 1,172 | 0.004319 | 6 |
| 8:71007227 | 1,032 | 0.002818 | 155 |
| 8:71583477 | 1,380 | 0.006254 | 7, 29 |
| 10:93191324 | 1,263 | 0.004915 | 2 |

All 133 markers listed in [Tables S5–S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC13393102.2/mmc2.xlsx) were retained in the corresponding analyses. The first chromosome 6 window yields two sets while the midpoint yields only the six-marker set. The first chromosome 8 fit includes all 81 S7 markers in a set of 155. The 29-marker and two-marker sets match S8 and S9 in membership. PIPs differ. **77 of 81 S7 Z scores have the opposite sign from the deposited beta divided by standard error.** The other 56 scores across the five tables agree. The verifier keeps the published and deposited values side by side. Confirm allele coding and the original summary statistics before interpreting the differences.

## Repeat the comparison

Use Python with NumPy and an R installation with susieR 0.14.2. The verifier checks every restored file, independently decodes BED and recomputes the study mask, LD and scores. It then checks the diagnostic against R and writes per-marker comparisons under the relevant locus directories. Supply `--library` for a private R library or `--paper-dir` for local copies of the pinned article XML and workbook.

```sh
python tools/literature/meta_ld/verify.py --jar omicsmatic.jar --data data --work verify-p200
```

To prepare a new reference from the public deposit and indexed panel, run `python tools/literature/meta_ld/reference.py --out data` in a fresh location. Allow several GB of RAM and a network connection. Use `--archive` with the original compressed summary file to avoid downloading it again. Missing prerequisites skip the comparison. Check the hashes and use the pinned reference for exact restoration.
