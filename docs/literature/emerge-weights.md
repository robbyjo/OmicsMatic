# Lift eMERGE polygenic score weights from GRCh37 to GRCh38

Use `prs-validation emerge` to prepare one or all six public models for [AoUPRS scoring](aouprs.md) and [calibration](prs-calibration.md). The converter runs in Java with HTSJDK. [Biji et al. (P191)](https://doi.org/10.1016/j.ajhg.2026.05.014) report using Hail 0.2.130. The [published notebook](https://github.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/blob/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb/h_analysis_of_survey_data_and_regressions.ipynb) starts from raw scores. The exact chain, strand, indel and exclusion decisions in the authors' preparation are unreported.

**Review `mapping.tsv` before scoring.** With the example policies below, 627 source rows are excluded and another 69 require an indel check. Confirm those alleles against normalized variants in the target VCF. A high mapping rate cannot establish that a partial score is suitable for a cohort.

## Get the public inputs

Use the original bytes from [Broad's eMERGE models at 1bb585b](https://github.com/broadinstitute/eMERGE-implemented-PRS-models-Lennon-et-al/tree/1bb585bee233dff0382d1ff33475937db20285a6/prs_files), the [Hail GRCh37-to-GRCh38 chain](https://hail.is/docs/0.2/guides/genetics.html#liftover-variants-from-one-coordinate-system-to-another), and the [UCSC hg38 reference](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/). See the [exact URLs, sizes, checksums and results](emerge-weights/RESULTS.json). Cite the original models and check their terms before use.

The optional downloader also retrieves [Graham et al.'s LDL cholesterol model, PGS000889](https://www.pgscatalog.org/score/PGS000889/), for independent verification. Use Python 3.11 or later and a filesystem supporting hard links. Allow about 6 GiB for inputs and results. Omit `--download` to check local files and decompress the genome offline. The script never replaces an existing input.

```sh
python tools/literature/emerge_weights/inputs.py models --download
```

For manual preparation, place the six `<trait>_PRS_weights.txt` tables in one directory. Preserve the original line endings and duplicate field names. Keep the compressed chain and unpack the genome to `hg38.fa`. The command builds an index in memory. It checks primary chromosome lengths and logs the FASTA hash. Verify that your file has the expected GRCh38 sequence. The CLI does not require PGS000889, Python, Hail, a prebuilt FASTA index or cloud access.

## Convert the models

Build with `gradlew.bat executableJar` on Windows or `./gradlew executableJar` on Linux. Use a fresh output directory. To prepare a single model, add `--trait` with a trait from the table below. In that mode only its weight file is required alongside the chain and FASTA.

```sh
java -Xmx2g -jar build/cli/omicsmatic-0.4.1.jar prs-validation emerge --input-dir models --chain models/grch37_to_grch38.over.chain.gz --target models/hg38.fa --negative complement --indels anchor --out lifted --no-log --no-config
```

| Trait | Input rows | Exported | Excluded | Check indel anchor |
| --- | ---: | ---: | ---: | ---: |
| asthma | 985,837 | 985,465 | 372 | 0 |
| ckd | 471,316 | 471,063 | 253 | 0 |
| coronary_heart_disease | 460,482 | 460,482 | 0 | 0 |
| hypercholesterolemia | 9,009 | 9,008 | 1 | 0 |
| breast_cancer | 309 | 308 | 1 | 47 |
| prostate_cancer | 269 | 269 | 0 | 22 |
| **Total** | **1,927,222** | **1,926,595** | **627** | **69** |

**Choose both policies explicitly.** The mapping uses one-based points and a minimum match fraction of 0.95. Hail returns the locus and strand. The following allele rules are local decisions.

- `--negative complement` complements both alleles of primary reverse-strand SNVs, retaining the coefficient. The example complements 1,422 rows. `--negative exclude` omits reverse hits. Reverse-strand indels always require separate realignment.
- `--indels anchor` admits forward indels only when the first base of each allele matches the target anchor. Inspect `REVIEW_ANCHOR` for the rest of the sequence and left alignment. `--indels exclude` omits all indels.
- Check `coverage.tsv` by trait. The negative and indel counts overlap other categories. Use `mapping.tsv` for mutually exclusive outcomes. The source ID remains a GRCh37 label. Join on the separate target contig and position. `source_row` and `weight_record` are one-based data row numbers. Missing records have `NA`.
- In the example, 541 rows had no unique point mapping and 84 mapped to nonprimary contigs. The asthma site at chr13 position 100972571 on GRCh38 has an unknown reference base. The breast cancer insertion at GRCh37 chromosome 1 position 145604302 maps to the negative strand. All were excluded. If multiple source rows within a model reach one target position, every colliding row is excluded.

## Why the two A1 columns differ

The hypercholesterolemia file has 5,376 rows with discordant A1 fields. For **this revision**, field 2 is the effect allele and field 3 is its signed coefficient. At all 9,009 hg19 coordinates the effect, other allele and exact decimal weight agree with [PGS000889](https://www.pgscatalog.org/score/PGS000889/). This reading also follows [UCSC's eMERGE importer](https://github.com/ucscGenomeBrowser/kent/blob/1dedbd46c366091fd9d93d961b4b7b91d83ad743/src/hg/makeDb/scripts/prsEmerge/prs2bed.py#L18-L29). The ID supplies the allele pair in no assumed effect order. The effect can be the reference allele. Swapping the order of the pair never changes the coefficient. A file hash mismatch stops the import.

## Score and check the outputs

Once you have reviewed the exclusions, use an authorized, filtered GRCh38 VCF. This example assumes dense diploid GT calls. Review the [representation options](aouprs.md#choose-the-correct-mode) for sparse exports. Keep participant-level results private.

```sh
java -Xmx3g -jar build/cli/omicsmatic-0.4.1.jar prs-validation aouprs --vcf calls.vcf --mode mt --assembly GRCh38 --weights-dir lifted --out raw --no-log --no-config
```

These files use the full published model lists before projection. The separate eMERGE cohort site lists, CKD APOL1 adjustment, removal of related participants and participant selection are outside the converter. Scores are research measurements. Check `WARNINGS.md` and `analysis-status.json`. For exit 3 restore missing inputs. For exit 2 check the hash, format, assembly, policy or available storage. Retry in a new output directory.

## Reproduce the validation

Use Hail 0.2.130, Java 11, PySpark 3.3.4 and a private Linux temporary directory for the first command. Use the project JDK for the CLI comparison. The second command runs the Java converter, checks every projection against the ordered Hail digests, independently reads the target FASTA, checks all CSV rows and runs 18 score comparisons on three simulated participants at twelve selected sites. The test VCF intentionally covers only those sites, so unmatched-weight warnings are expected. No controlled All of Us data were used.

```sh
python tools/literature/emerge_weights/reference.py models reference-run
python tools/literature/emerge_weights/verify.py java build/cli/omicsmatic-0.4.1.jar models reference-run/hail.json java-run
```
