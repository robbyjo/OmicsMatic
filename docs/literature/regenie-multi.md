# Test several quantitative traits in one BED scan

Use `regenie-tools --method qt-java` with a comma-separated list of quantitative traits. The command reads each variant once, adjusts it for the shared covariates and computes a separate association for each phenotype. It implements the additive autosomal BED calculation from REGENIE 4.1.3. It does not perform a joint multivariate test.

**Supply matching step-1 predictions.** Java runs step 2 locally. To fit a model, use the [existing REGENIE adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) with an installed runtime. If you cannot install it, use existing matched predictions or skip the analysis. Never replace missing predictions with zeros. For one phenotype, use the [single-trait interface](regenie-qt.md).

## Use a saved fit

Supply every quantitative phenotype in fitted order and the assembly recorded in the model. Keep the phenotype, covariate, prediction and metadata files together. Java checks their recorded hashes and the mapping of each column to its prediction file. It uses the fitted missingness policy, covariates, categories and rank transformation.

```sh
java -jar omicsmatic.jar regenie-tools --method qt-java \
  --model fit --genome-build b37 --phenotype-columns Y1,Y2 \
  --genotypes study --allele-order last --min-mac 5 --out scores
```

## Use external predictions

Use the BED prefix without a suffix. With `--allele-order last`, BIM column 6 is the reference and column 5 is the effect allele. Choose `first` for the opposite orientation. Confirm the build and coding independently. White-space delimited phenotype and covariate tables begin with FID and IID. Use `NA` for missing entries. Duplicate sample keys, ambiguous pairs and nonfinite measurements fail validation.

```sh
java -jar omicsmatic.jar regenie-tools --method qt-java \
  --genotypes study --allele-order last --min-mac 5 \
  --phenotypes phenotypes.txt --phenotype-columns Y1,Y2 \
  --covariates covariates.txt --covariate-columns age,sex,site --categorical site \
  --pred-list predictions.list --missing per-trait --rint false --out scores
```

The prediction list has two whitespace-separated fields per line and no header. Relative paths start at the list's directory. Provide a distinct file per trait. Each LOCO file starts with `FID_IID` and joined sample IDs. Include a row for each tested chromosome and numeric predictions for every observed, eligible sample. Column order can vary between files.

```text
Y2 predictions/second.loco
Y1 predictions/first.loco
```

**Check the mapping before interpreting results.** An external list cannot establish that labels, individuals, preprocessing and scale match the fit. A missing eligible prediction fails the analysis. Some upstream configurations can remove additional samples instead. Use a fresh output directory for every run.

## Choose the analysis population

- `--missing complete` applies the intersection across selected traits and covariates, equivalent to fitting and testing with [`--strict`](https://rgcgithub.github.io/regenie/options/).
- `--missing per-trait` keeps people with at least one observed trait and complete covariates. Design projection and genotype mean imputation use this union. Each phenotype's sample count, allele frequency and minor allele count use its own observations. Repeated single-phenotype fits can give different estimates.
- `--rint true` applies the Blom rank transformation with average ranks for ties within each observed phenotype. Leave it off for data transformed before fitting. Supply the same covariate columns and categorical levels as in step 1. The design must be full rank.
- `--sex-specific male` or `female` restricts the BED sample roster by FAM sex 1 or 2. Unknown sex is excluded. Check the fit and sample definition for that stratum.

For a partially observed phenotype, the response is zero outside its mask before projection onto the shared design. The score uses residuals on observed rows after subtracting the standardized chromosome-specific prediction. For sparse markers the denominator includes squared fitted dosage on rows outside that trait's mask. The sparse threshold is half the genotype roster after any sex restriction. See the original [phenotype projection](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Pheno.cpp), [genotype counts](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Geno.cpp) and [score equations](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step2_Models.cpp).

## Read the output

| File | What to check |
| --- | --- |
| `traits.tsv` | Eligible people, tested variants and excluded variants per phenotype |
| `results.tsv` | Trait and marker, allele orientation, effect frequency, observed genotype N, beta, SE, chi-square and negative log10 P |
| `excluded.tsv` | Trait, marker and exclusion reason, including LOW_MAC |
| `manifest.yaml` | Input hashes, union size, transformation, residual degrees of freedom and chromosome scales |
| `WARNINGS.md` and `analysis-status.json` | Exclusions, imputation, external input risks and required action |

**SKIP3** means a prerequisite such as an external prediction file was unavailable. Restore the named input or skip the analysis. **FAIL2** requires correcting the indicated input or option. For a changed sealed model, restore the intact fit or refit. Either code leaves no successful association tables. If a phenotype has no testable variant, review its genotype calls, MAC filter, covariates and phenotype variation before rerunning the full set.

This path expects uncompressed, additive autosomal BED data. Use the original adapter for multi-phenotype BGEN, PGEN or binary tests. For chromosome X or other inheritance models, consult the separate single-trait guides. Prediction arrays are held in memory for each trait and chromosome. Allow heap space for the full set. Java excludes markers with no residual genotype variation on the observed rows, even if a sparse denominator includes fitted variation on missing rows. Very small residual variation, nearly dependent designs and exact-zero scores can differ at numerical boundaries. Java computes the analytic SE even at zero score. Study-scale speed and memory have not been benchmarked.

## Study motivation

The [catalog](catalog-20261224/tool-uses.tsv) has 36 REGENIE observations across 34 papers. The following methods describe analyses of multiple traits. They do not establish one specific batching scheme or missing-value policy.

| Paper | Reported use and scope |
| --- | --- |
| [P152](https://doi.org/10.1038/s41588-024-01930-4) | REGENIE 3.1.1 used genome-wide predictors and separate platform tests. The panel included 80 rank-normalized quantitative traits and 20 binary traits. Only the quantitative component motivates this command. |
| [R010](https://doi.org/10.1038/s41588-025-02355-3) | Version 3.2.5 supplied LOCO predictors for additive GWAS of 249 NMR traits in three ancestry groups. The separate exome analysis used 3.1.1. |
| [R042](https://doi.org/10.1038/s41586-026-10532-5) | Version 3.1.1 tested metabolic phenotypes separately in seven ancestry groups. The paper also applied imputation quality filters that require a separate dosage workflow. |
| [R051](https://doi.org/10.1016/j.ajhg.2025.04.004) | Version 2.2.4 supported sex-specific FinnGen validation for height, BMI and weight. The primary UK Biobank analysis used BOLT-LMM. |

## Reproduce the software comparison

[Results, source hashes and study evidence](regenie-multi/RESULTS.json) cover the upstream synthetic example with 500 samples, 500 markers on three chromosomes and two traits. These checks establish compatibility for the tested 4.1.3 cases. No participant data or historical study estimates were used.

| Case | Y1 and Y2 eligible | Y1 and Y2 tested | Change |
| --- | --- | --- | --- |
| full | 500, 500 | 500, 500 | Original example |
| strict | 373, 373 | 500, 500 | Missing traits and covariates, complete cases |
| per_trait | 411, 435 | 500, 500 | Same gaps, union of 473 |
| rint | 411, 435 | 500, 500 | Same gaps and within-trait rank transformation |
| masked | 411, 435 | 487, 489 | Gaps, one in 13 genotype calls masked in step 2, first allele as reference and MAC cutoff 50 |

Both the saved-fit and external-list paths matched the original on 4,976 associations. The remaining 24 pairs failed the per-trait MAC threshold. Identity, marker order, N and exclusion reasons matched exactly. The tolerance for each numeric field was 0.51 units at the last of six significant digits plus 1e-9, with an absolute 1e-9 limit at zero.

A further comparison used three traits, average ranks for ties, a categorical site effect and a different trait order in Java. All 1,500 associations matched the upstream results. For that check, start with the per_trait inputs. For one-based sample number i, set Y3 to NA at multiples of five and otherwise to `(7*i + floor(i/9)) mod 17`. Add the categorical site `1 + i mod 3` and select V1, V2 and site. Use rank normalization, the last reference allele and minimum MAC 1. Fit and test in the original program with Y1,Y2,Y3. Supply the predictions in that order and request Y3,Y1,Y2 from Java using the external list. The three eligible counts in Java order were 383, 411 and 435.

From the repository root, set `REGENIE` to the executable accepted by the [reference generator](../../tools/literature/regenie_qt/multi_reference.py) and `JAR` to the executable JAR. The generator checks the example and runtime hashes and runs both original steps. Use new output paths.

```sh
python tools/literature/regenie_qt/multi_reference.py reference --exe "$REGENIE"
python - <<'PY'
import json, os, pathlib, subprocess
root = pathlib.Path("reference")
out = pathlib.Path("analyses")
out.mkdir()
for c in json.loads((root / "cases.json").read_text()):
    d = root / c["name"]
    subprocess.run(["java", "-jar", os.environ["JAR"], "regenie-tools",
        "--method", "qt-java", "--genotypes", d / "example_3chr",
        "--allele-order", c["allele_order"], "--min-mac", str(c["min_mac"]),
        "--phenotypes", d / "phenotype.txt", "--phenotype-columns", "Y1,Y2",
        "--covariates", d / "covariates.txt", "--covariate-columns", "V1,V2,V3",
        "--pred-list", d / "predictions.list", "--missing", c["missing"],
        "--rint", str(c["rint"]).lower(), "--out", out / c["name"],
        "--no-config", "--no-log"], check=True)
PY
python tools/literature/regenie_qt/multi_verify.py reference analyses checked.json
```
