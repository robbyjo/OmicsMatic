# PLINK 2 score sums and case/control evaluation

Use `plink-tools --task score2` for [the revised shaPRS IBD analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/). Java reads autosomal hard calls from a variant-major BED/BIM/FAM trio. It can join outcomes, combine PRS-CS chromosome files, compute one score per person and compare scores with binary outcomes. PLINK, R and Python are needed only for independent verification. To use the earlier profile conventions see [PLINK 1.9 scores](plink-profile.md).

**Keep both individual tables private.** Check genome build, strand, effect allele, sample eligibility and the order of inputs. The command uses exact ID and named allele for a match. Check the other allele and position independently. No strand inference, score training, calibration to absolute risk or ancestry adjustment is performed.

## Run a model

The verifier below can create the example directory `data`. Each command needs a fresh output folder.

```sh
java -jar omicsmatic.jar plink-tools --task score2 --bfile data/panel --parts data/parts.tsv --phenotype-source data/source.fam --iid-mode prefix --evaluate true --seed 1748 --out combined
java -jar omicsmatic.jar plink-tools --task score2 --bfile data/panel --weights data/wide --fam data/outcomes.fam --keep data/keep --evaluate true --seed 1748 --out subset
java -jar omicsmatic.jar plink-tools --task score2 --bfile data/panel --weights data/plain --layout plain --fam data/outcomes.fam --out plain
```

The [R048 script](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/IBD_reNewWave_pub_AJHG.sh#L1133-L1144) applies PRS-CS weights using columns 2, 4 and 6. Supply six headerless whitespace-separated fields in order, chromosome, variant ID, base position, effect allele, other allele and signed effect. The helper also supports three-column input, ID, effect allele and weight, selected with `--layout plain`. Supply one model at a time. Weights may be gzip compressed.

* For already prepared weights use `--weights`. A repeated ID fails validation. All rows must be valid, including excluded rows.
* For [ordered PRS-CS concatenation](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/IBD_reNewWave_pub_AJHG.sh#L1207-L1219) use `--parts`. Its first line must be `weights`. Supply one file path per subsequent line, relative to the manifest or absolute. List files in the intended concatenation order. The authors used a shell glob and kept the first weight per ID. The original locale and ordering are unknown. A later occurrence is discarded even if the first row mismatches the BIM.
* As in [PLINK 2 ignore-dup-ids](https://www.cog-genomics.org/plink/2.0/score), **every occurrence of a duplicated genotype ID is excluded**. Inspect `variants.tsv` for DUPLICATE_BIM, DUPLICATE_WEIGHT, ABSENT and ALLELE_MISMATCH. The first-part and first-line fields identify the winning weight. Unique matched variants must be on chromosomes 1–22.

## Samples and outcomes

Use FAM column 6 with 1 for controls, 2 for cases and NA, 0 or -9 for missing. Use a headerless `--keep` file of FID IID pairs to restrict both scoring and frequency estimation. Results retain FAM order. Choose one of these [phenotype replacement methods](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/IBD_reNewWave_pub_AJHG.sh#L667-L675) when the original outcomes are stored separately.

* `--fam` accepts an aligned replacement with identical first five columns and row order.
* `--phenotype-source` reads a separate six-column FAM and joins by IID. Use `--iid-mode exact` for GWAS2 or `prefix` for GWAS1, which takes the source IID before the first underscore. The target IID remains unchanged. Ambiguous source keys, repeated retained target IIDs and unmapped retained people fail this join.

At least 50 retained founders are required by default. The explicit `--small-sample true` override mirrors the PLINK 2 frequency override for testing. Missing dosages use the retained founder mean, or one copy when all reference calls are missing. Check reference_alleles for zero. In `scores.tsv`, ALLELE_CT counts observed alleles and NAMED_ALLELE_DOSAGE_SUM counts observed named copies. SCORE1_SUM also includes imputed contributions. NO_CALLS rows are wholly imputed. Review eligibility and repeat with an explicit keep file if necessary.

## Evaluate scores

`score-input.tsv` contains IID, PHENO1 and SCORE1_SUM at six significant digits for the [authors' evaluation step](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/IBD_reNewWave_pub_AJHG.sh#L1093-L1097). Retain the full FID/IID table for sample identification. The projection and evaluation use row order. The full score table retains Java double precision.

`--evaluate true` writes `evaluation.tsv`. It omits missing outcomes and includes all remaining scores, including fully imputed ones. Supply at least two cases and two controls and varying scores. The [public correlator.R](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/main/R/correlator.R) reports Pearson correlation, its square, a two-sided correlation test, an SD for squared correlation, and ROC AUC with a 95% DeLong interval. ROC direction follows the group medians. Check the direction column because a reversed score can have high AUC.

**The SD resamples scores alone**, with 1,000 draws of the score vector with replacement and fixed outcomes. It is unsuitable as a paired bootstrap standard error. The published script omits a seed. Java uses R's rejection sampler with a positive integer seed, default 1. A constant resample leaves SD undefined and produces NA with a warning.

**Exit 3 (SKIP3)** means a required file or overlap is missing. Restore the file or check variant and sample IDs. **Exit 2 (FAIL2)** means invalid inputs, options or evaluation. Check standard error, `WARNINGS.md` and `analysis-status.json` when available. Correct the specified problem and use a new directory. A failed evaluation withholds all result tables. Omit evaluation for a scoring-only run.

## Verify independently

The [verification script](../../tools/literature/plink-score2/verify.py) requires Python 3.11+, the [pinned PLINK 2 Windows build](../../tools/literature/plink-score2/references.json), Java, R and pROC. If a prerequisite is unavailable, skip verification. Give executable paths and a new output filename. To work offline add `--refs DIR` with all five pinned source files.

```sh
python -B tools/literature/plink-score2/verify.py --java /path/to/java --jar omicsmatic.jar --plink /path/to/plink2.exe --rscript /path/to/Rscript --examples data --out comparison.json
```

The comparison reads the author scripts as text. It runs PLINK 2 on synthetic panels and [calculates the statistics independently in R](../../tools/literature/plink-score2/compare.R). [Monti et al.](https://doi.org/10.1016/j.ajhg.2024.06.003) provide independent GRCh38 IBD models [PGS004081](https://www.pgscatalog.org/score/PGS004081/) and [PGS004023](https://www.pgscatalog.org/score/PGS004023/). Respect each file's terms and citation requirements. The checks cover all 1,073,268 PRS-CS and 1,018,068 LDpred2 weights. The 856,877 variants in R048 describe construction of the original scores. The historical PLINK build, weights, individual results and clinical performance remain unverified.
