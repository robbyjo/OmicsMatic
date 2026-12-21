# Compute PLINK 1.9 polygenic scores from BED files

Run `plink-tools --task score` in Java with a variant-major BED/BIM/FAM trio and a locally supplied model. This command needs no PLINK installation. It supports diploid hard calls on human autosomes 1 through 22. It takes the named allele and the signed coefficient as supplied. Resolve genome build, strand, ambiguous alleles, units and sample eligibility before scoring.

**Keep individual scores private.** A score has no calibration to absolute disease risk here. Inspect `WARNINGS.md` and `variants.tsv` before interpreting it. A partial overlap can materially change the result.

## Examples

The verification command below can generate the small `data` directory. Use a new output directory for each command.

```sh
java -jar omicsmatic.jar plink-tools --task score --bfile data/panel --weights data/weights.tsv --out average
java -jar omicsmatic.jar plink-tools --task score --bfile data/panel --weights data/wide.tsv --columns 2,4,6 --mode sum --out weighted
java -jar omicsmatic.jar plink-tools --task score --bfile data/panel --models data/models.tsv --mode sum --out batch
```

For a single model supply whitespace-separated ID, named allele and finite weight in that order, with no header. For other layouts set the three one-based `--columns` and use `--header true` to skip the first nonblank line. Text weights can be gzip compressed. To run independent models in one transaction supply a TSV like this, with unique model names. Relative weight paths resolve from the manifest directory. Use the manifest alone for these per-model settings.

```tsv
model	weights	columns	header
simple	weights.tsv	1,2,3	false
wide	wide.tsv	2,4,6	false
```

Select people with a headerless two-column `--keep` file containing FID and IID. The retained founders estimate frequencies. `--nonfounders true` includes other retained people in this estimate. Both settings score all retained people. If there are no reference calls at a marker, the frequency defaults to 0.5 and the run warns. By default the less frequent allele is treated as A1, retaining BIM order for ties. `--keep-allele-order true` always retains BIM order. Both preserve the named effect allele.

## Reading the results

* `variants.tsv` records each weight, allele, source line and status. Exact ID and case-sensitive allele matches enter the score. Check `ABSENT` and `ALLELE_MISMATCH` against the original study. The two BIM alleles, reference allele count, named frequency and effective A1 help audit the match.
* `scores.tsv` includes model, FID and IID. CNT counts observed alleles and CNT2 counts observed copies of the named alleles. DENOM is the allele count for an average. A sum reports the same count for reference without dividing.
* By default the contribution is the number of named alleles times the coefficient. Missing genotypes contribute twice the reference frequency times the coefficient. SCORE divides the total by twice the number of included markers. `--mode sum` returns SCORESUM. `--center true` subtracts the expected contribution at each marker. A missing call then contributes zero.
* `--missing omit` works only for an uncentered average. It drops missing calls and divides by CNT. **Exclude NO_CALLS rows** even if the displayed value is finite. PLINK can return an imputed value or zero, and reports `nan` for an omitted average with all weights zero and no calls.

**Exit 3 (SKIP3)** means a required file, sample overlap or usable model is missing. Restore the file or reconcile IDs and alleles. **Exit 2 (FAIL2)** means invalid input or settings. Fix the indicated row, incompatible flags or output path. Java checks every weight, even for absent variants, and rejects duplicate weight IDs, duplicate matched BIM IDs and unresolved matched alleles. A failed or skipped model prevents publication of the whole batch. See standard error and the output status and warning files when created. Retry in a fresh directory.

## Study evidence and checks

[R048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) used scores in independent and ancestry-specific test sets. The authors used sums with [columns 1,2,3](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/main/bash/shaPRS_crossAncestry_v4.sh#L1182) and [columns 2,4,6](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/shaPRS_revisionAFR_AJHG.sh#L1062). The revised IBD script uses PLINK 2 with different duplicate handling. This implementation covers [PLINK 1.9 scoring](https://www.cog-genomics.org/plink/1.9/score) only. It does not train the models.

[R049](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/) scored 13 traits in 6,847 TwinsUK participants. The downstream analysis used 533 people. [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/mmc2.xlsx) allows matching three examples by trait, publication and number of original variants. The comparison uses [PGS000833](https://www.pgscatalog.org/score/PGS000833/), [PGS000864](https://www.pgscatalog.org/score/PGS000864/) and [PGS002811](https://www.pgscatalog.org/score/PGS002811/). Respect each scoring file's attribution and terms. Exact historical files, scoring flags and individual participant results remain unverified.

The [verification script](../../tools/literature/plink-profile/verify.py) requires Python 3.11 or later, openpyxl, Java and a genetics PLINK executable matching the [pinned versions](../../tools/literature/plink-profile/references.json). If these are unavailable, skip the comparison. On Windows, `plink.exe` on PATH can refer to PuTTY. Specify the verified executable by path.

```sh
python -B tools/literature/plink-profile/verify.py --jar omicsmatic.jar --plink /path/to/genetics/plink.exe --examples data --out comparison.json
```

The verifier retrieves pinned public evidence in temporary storage. For offline use add `--refs DIR` with the nine source files named in the manifest. Author scripts are read as text only. Keep any generated example private. Both engines use the same synthetic genotypes, coordinate IDs on GRCh37, alternating allele order and a simulated second allele where absent. The runner compares 32 people per model over all 1,514,610 weights, checks both sum layouts and a batch, and checks 294 family profiles in nine configurations against PLINK's printed precision. It never needs study participants.
