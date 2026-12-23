# Review P130 duplicate samples within ADC

**Do not pass `script-01b.txt` to PLINK.** It contains the original sample ID and a sex code. [PLINK treats a headerless two-column list as family ID and individual ID](https://www.cog-genomics.org/plink/2.0/filter#keep). A missing sex code can instead leave one field. Confirm the intended exclusions with the sample custodian before changing any files.

Use this native Java command for the within-ADC step of the [neuropathology GWAS](https://doi.org/10.1038/s41588-024-01939-9). The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549054.1/41588_2024_1939_MOESM1_ESM.pdf#page=3) describes the KING screen. The detailed selection rules below come from the authors’ [v0.11 analysis archive](https://doi.org/10.5281/zenodo.11090130). The [ROSMAP versus NACC preference](king-cohorts.md) is a separate decision. The actual study rosters and historical exclusions remain unverified.

The [source map](adc-duplicates/SCRIPT-USES.tsv) connects 16 operations with the versioned script lines. Its four linked catalog labels are KING, PLINK, PLINK 2 and data.table. It also identifies helper dependencies such as stringi and magrittr. A blank catalog key indicates a script annotation outside those four links. These annotations do not increase the count of published implementations.

## Try the simulated examples

Run from the repository root with distinct new output directories. These commands need Java and the supplied reports. They leave the input files unchanged. Keep identifiers and reports in a private location.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar study-stats adc-duplicates --source con --input examples/adc-duplicates/pairs.tsv --missing examples/adc-duplicates/missing.tsv --uds examples/adc-duplicates/uds.tsv --mds examples/adc-duplicates/mds.tsv --out adc-pairs --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar study-stats adc-duplicates --source psam --input examples/adc-duplicates/post.psam --out adc-unique --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar study-stats adc-duplicates --source psam --input examples/adc-duplicates/duplicates.psam --out adc-duplicates --no-config --no-log
```

The first example lists seven records from five pairs. The second writes three unique names in `renamed.psam`. The third withholds the rename and reports a repeated name and a disagreement between the two name transformations. See [all example inputs](../../examples/adc-duplicates).

## Review the pair decisions

The [shell workflow](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01_remove_dup_iids.sh) uses PLINK 2 to make a BED panel at MAF 0.05, KING `--duplicate` to find candidate pairs and PLINK 1.9 `--missing` on their samples. The command begins at those reports. The later participant and variant missingness thresholds belong to a separate QC step.

| File | Required content |
| --- | --- |
| `--input` | Tab-delimited KING .con with FID1, ID1, FID2, ID2, N, N_IBS0, N_IBS1, N_IBS2, Concord, HomConc and HetConc. Both FIDs must be 0. Preserve the original report order. |
| `--missing` | PLINK .imiss with whitespace-separated FID, IID, N_MISS, N_GENO and F_MISS. Supply one row per candidate IID with FID 0. |
| `--uds` | Tab or comma table with NACCID, NACCVNUM, NACCAVST, NPFORMVER, BIRTHMO and BIRTHYR. The visit numbers must both be present and equal. |
| `--mds` | Tab or comma table with NACCID, NPFORMVER, MDSBIRTHMO and MDSBIRTHYR. All visits are eligible. |

Reject a candidate suffix equal to any 01a missing code. The R reader also applies these codes to the visit ID column. Use unquoted printable ASCII sample IDs without spaces and integer visit, form and date codes. Blank numeric cells and the codes `-4`, `999`, `9999` and `888` represent missing data. In this step `-9` still counts as a present NPFORMVER. Month must be 1–12 and year 1–9999 when present. Supply one eligible record per candidate NACCID across the two tables. Extra fields such as race and sex have no effect on the decision. Java retains text IDs including leading zeros. Check any numeric-looking names against the raw files because R can infer numeric types.

[Step 01a](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01a_dup_list.R) joins on the suffix after the last underscore. For each pair, sort by the reported F_MISS in ascending order, breaking ties by ASCII IID as in the preceding sorted join. The displayed `pi_hat` is the script's IBS score `(2 × N_IBS2 + N_IBS1) / (2 × N)`. It imposes no cut-off.

| Birth month and year | NPFORMVER | Script lists |
| --- | --- | --- |
| Different or incomplete | Any | Both records |
| Match | Both present | Second in sorted order |
| Match | One present | The record without a form |
| Match | Neither present | **First in sorted order**, even when it has fewer missing calls |

Compare `review.tsv` with `script-01a.txt`. The latter preserves three successive blocks in pair order, first birth mismatches or unknowns, then second records with a form, then first records without a form. Each line has FID 0 and the original IID. Repeated IIDs are listed as often as the script lists them. An unlisted row does not establish identity. Resolve every repeated or conflicting choice across the whole roster. No input birth dates appear in the review table.

**If visits are missing or duplicated, stop and reconcile the joins.** The original inner joins can lose candidates. Repeated rows can change the R wide table to counts. Java rejects those inputs. It also rejects a nonzero family ID because 01a overwrites it, invalid call counts and a header-only pair table. With no pairs, review the original PSAM separately.

## Check the remaining IDs

Supply the independently reviewed post-01a PSAM with `#IID` first, `SEX` present and one distinct original ID per row. The [01b expression](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01b_dup_naccid_list.R) removes the first match of `[[:digit:]]*_` anywhere, then strips the suffix starting at the next underscore. It reports later occurrences of each label in file order. A literal `NA` sex code becomes a blank field in the diagnostic. The [01c expression](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/prep/adc/01c_rename_psam.R) keeps the last suffix. For `01_NACC5_dup` the two labels are `NACC5` and `dup`.

A collision, invalid label or disagreement blocks `renamed.psam`. Review all marked rows in `review.tsv`. With unique agreeing names the projection puts `#FID IID SEX` first, sets FID to 0 and keeps the other fields in order as text. Verify the names, the extra columns and the sample order against the matching genotype files. The original conditional branch [creates BED files](https://www.cog-genomics.org/plink/2.0/data#make_pgen) but its next step expects PGEN, PVAR and PSAM. Check all three files before continuing. Never reuse a directory containing a previous duplicate list.

## Warnings and validation

* **Exit 0** means the review ran. Read `WARNINGS.md` and check the manifest even when no rename was written.
* **SKIP3** means an input file is unavailable. Restore the indicated authorized file and use a fresh output directory.
* **FAIL2** means the settings or data failed validation. Correct the named header, count, family ID or visit join. A failed or skipped analysis publishes no partial selection.
* The [comparison results](adc-duplicates/RESULTS.json) use synthetic records only. The two packages were checked against the archived R scripts after substituting only the two visit file paths. The comparison spans 720 combinations, including missing dates, ties, both visit sources and all four missing codes. The resulting 1,296 lines agree in order after line-ending normalization.
* Each simulated genotype panel started with 8,192 markers. PLINK retained 7,993 for screening, KING recovered four known pairs and the first removal step excluded five samples. The 60-sample panel yielded 55 readable renamed records. In the 61-sample control the original two-column 01b list left all 56 remaining samples in place, including the repeated name. That branch did not create a matching PSAM. This test establishes behavior on these controls only.

The main comparison used R 4.2.2, data.table 1.14.10 and stringi 1.8.3 on Windows. The supplement names both R 4.2.1 and 4.2.2. It does not identify which ran each script. The cumulative package also matched on R 4.4.1 and 4.6.1. PLINK executables were available builds of the stated major versions. Consult the results file for the build dates and hashes.

The [ambiguous-join comparison](../../tools/literature/adc_duplicates/ambiguity.py) duplicates one eligible UDS visit in the example. R then counts rows in the whole wide table and lists one sample twice. Another pair with different birth months loses one of its two exclusions. Removing a visit or replacing its key with a missing code also changes the list. Java rejects all three inputs and writes no decision file. This guard is intentional.

To rerun the optional comparison, supply the pinned v0.11 archive, a permitted private Windows KING 2.2.7 executable, PLINK 1.9 and 2, and R with data.table, stringi, magrittr and pacman already installed. See [the verifier](../../tools/literature/adc_duplicates/verify.py) and [control generator](../../tools/literature/adc_duplicates/reference.py). Use a new private folder. The verifier runs the original exclusion branch only on generated controls and needs no participant files.

```sh
python -B tools/literature/adc_duplicates/verify.py --jar build/cli/omicsmatic-0.4.1.jar --java JAVA_PATH --archive RELEASE_ZIP --rscript RSCRIPT_PATH --plink PLINK_PATH --plink2 PLINK2_PATH --king KING_PATH --out NEW_PRIVATE_FOLDER
python -B tools/literature/adc_duplicates/ambiguity.py --jar build/cli/omicsmatic-0.4.1.jar --java JAVA_PATH --archive RELEASE_ZIP --rscript RSCRIPT_PATH --out ANOTHER_NEW_FOLDER
```

If these programs are unavailable, skip the optional comparison. The native review remains available with prepared inputs.
