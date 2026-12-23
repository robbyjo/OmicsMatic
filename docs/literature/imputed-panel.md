# Quality control for previously imputed human genotypes

Use `imputed-panel` with existing allele-frequency summaries or autosomal BGEN dosages. The [R040 gene–environment study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) used UK Biobank genotypes already imputed with IMPUTE4. The [R038 heritability study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851931/) compared HRC + UK10K and TOPMed. Its TOPMed analysis ran on DNAnexus. This Java implementation performs the local panel filters. It neither runs imputation nor connects to DNAnexus. The original participant data and exact retained counts remain unverified.

| Profile | Strict quality and frequency filters | Additional checks |
| --- | --- | --- |
| `r040-ukb` | INFO > 0.7 and MAF > 0.01 | Use preselected individuals or supply participant exclusions. The UK Biobank paragraph uses strict inequalities. BBJ recruitment and QC have other rules. |
| `r038-hrc`, `r038-topmed` | INFO > 0.3 and MAF > 0.0001 (0.01%) | Sample hard-call missing fraction < 0.05, variant hard-call missing fraction < 0.1 and exact Hardy–Weinberg P > 10⁻⁸. |
| `p250-ukb` | INFO > 0.7 | For [P250's baseline and MILTON cohorts](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/), supply the eligible population or explicit omissions. Check MAC ≥ 400 at the association step. |

## Screen UK Biobank frequencies

```sh
java -jar omicsmatic-0.4.1.jar imputed-panel mfi --input ukb_mfi_chr22_v3.txt --chrom 22 --out selection
```

Supply one chromosome of [UK Biobank MFI data](https://biobank.ndph.ox.ac.uk/ukb/ukb/auxdata/ukb_mfi_chr22_v3.txt) without a header. The eight whitespace-separated fields in order are the SNP identifier, rsID, position, first allele, second allele, minor allele frequency, minor allele and INFO. A missing INFO or requested MAF (`NA` or `.`) is an explicit exclusion. Negative INFO scores also fail the threshold. Check `--chrom` against the file provenance. This screen selects unique SNP identifiers and allows repeated rsIDs. Frequencies in the public file describe the release population.

## Filter BGENs with an aligned annotation table

```tsv
chrom	bgen	mfi
1	data/chr1.bgen	data/chr1.mfi
2	data/chr2.bgen	data/chr2.mfi
```

```sh
java -jar omicsmatic-0.4.1.jar imputed-panel qc --input panels.tsv --profile r038-topmed --sample panel.sample --maf-source dosage --id-field rsid --hard-gap 0.1 --out topmed-qc
java -jar omicsmatic-0.4.1.jar imputed-panel qc --input panels.tsv --profile r040-ukb --maf-source panel --id-field snpid --omit excluded.txt --out ukb-qc
java -jar omicsmatic-0.4.1.jar imputed-panel qc --input panels.tsv --profile p250-ukb --sample panel.sample --id-field snpid --omit excluded.txt --out milton-qc
```

* Each manifest row points to a different autosomal shard and corresponding headerless eight-field MFI table. Relative paths resolve against the manifest. Prepare the same fields for other panels using their own INFO values. Inputs must contain biallelic diploid Layout 2 records in the same order and assembly, with matching position and allele order.
* Choose the first BGEN identifier (`snpid`, with the existing reader’s fallback to rsID and then chromosome, position and alleles) or the second (`rsid`). The selected key must match the corresponding MFI column and be unique across the whole input. Check downstream software’s identifier convention before using the selection.
* With embedded BGEN sample IDs, the default family ID is the individual ID. For explicit family IDs or files without embedded IDs, provide one Oxford sample file in genotype order with `ID_1`, `ID_2` and the type row. Individual IDs must be unique. When both sources are present, each shard must consistently use the Oxford IID or the unique FID_IID pair, in order. Verify sample order independently for files without embedded IDs.
* Supply externally determined exclusions as one individual ID per line without a header. R040 excluded sex-chromosome aneuploidy, sex mismatches and heterozygosity or missingness outliers. This command does not infer those flags.
* `--maf-source dosage` calculates the less frequent allele’s frequency using nonmissing retained dosages, including those too uncertain for hard calls. `panel` uses the MFI value unchanged. The two denominators can differ.
* For P250 omit both `--maf-source` and `--hard-gap`. The screen records MAF for review without filtering on it or deriving hard calls. A missing panel MAF may be written as `NA` or `.`. The external INFO comparison uses decimal arithmetic. Exactly 0.7 fails. Missing INFO and sites with no observed dosages among retained participants are excluded.
* For R038 pass every shard of one panel together. Sample missingness is measured across all supplied variants before variant testing on retained participants. The paper leaves the order, distance, founder subset and exact-test convention unspecified. Choose `--hard-gap` in [0, 0.5) explicitly. The example uses the [PLINK 2 hard-call distance](https://www.cog-genomics.org/plink/2.0/input#hard_call_threshold) of 0.1. Calls are nearest integers within that distance. Dosage precision may change decisions near boundaries. The two-sided exact HWE test uses hard calls in all retained samples.
* The reader streams genotype records. Allow memory for sample counts and a set of identifiers to detect duplicates. Tens of millions of variants may require a larger heap.

## Use the selection in a REGENIE association test

Run `imputed-panel qc` once for the panel. Keep the entire output directory together. Supply `--panel-qc DIR` to [REGENIE single-variant testing](regenie-bgen.md) with one original BGEN shard per command and a separate destination for each run. Use the exact BGEN file and the same Oxford sample file used for QC. For example, pass `--format bgen --genotypes data/chr1.bgen --sample panel.sample --panel-qc milton-qc` alongside the trait, covariate and prediction inputs. Check the participants in the predictions against the eligible cohort before interpreting any association.

**For P250**, select `bt-java --min-mac 400 --correction firth-approx` and supply the study-specific `--p-threshold`. Check both the baseline and MILTON cohort definitions. The panel INFO comes from the external MFI table. The posterior INFO in `dosages.tsv` is calculated from the association samples. Adding `--min-info` at that step applies another, inclusive filter and can change the analysis.

`panel-bridge.tsv` records each shard's chromosome, variant count, input SHA-256 hashes, profile, selected identifier, MAF source and checksums of the four selection files. Rows follow the manifest order. A sample hash of `NA` means QC ran without an Oxford file. Use an explicit matching Oxford file during QC when preparing a REGENIE analysis. The MFI-only command has no sample selection and produces no bridge. If a selection is incomplete or a checksum differs, rerun QC on the original inputs in a new directory.

## Outputs and required actions

Read `variants.tsv` for per-variant decisions and `extract.txt` for selected IDs. In `qc` mode check `samples.tsv`. Apply both the headerless family and individual pairs in `keep.tsv` and the variant selection to the original data. Keep sample lists in the approved environment. Do not run association tests on an empty selection.

**SKIP3** means an input is unavailable or no participants qualified. Check locations, roster and panel completeness. **FAIL2** indicates invalid settings or inconsistent inputs. Check the first mismatch, IDs, allele order, sample order and duplicates. Read `analysis-status.json` and `WARNINGS.md` and retry in a fresh directory. Neither status publishes partial selections.

## Independent comparisons

For [the verifier](imputed-panel/verify.py), put the executable from the [official Windows build of 8 December 2026](https://s3.amazonaws.com/plink2-assets/plink2_win64_20261208.zip) in `SOURCE/plink2.exe`. Its SHA-256 is `c49c47098f5543cecb718a497a2f4db2a19f38330ae1344d8d7ab5a4918bb346`. Use a fresh report path and allow access to the public MFI file.

```sh
python docs/literature/imputed-panel/verify.py --source SOURCE --java JAVA_EXE --jar JAR_FILE --out NEW.json
```

The first 1,048,576 bytes of the public chromosome 22 table contain 16,441 complete rows. The R040 thresholds retained 319. Two synthetic BGEN shards were checked against PLINK 2. Maximum absolute differences were below 5 × 10⁻⁷ for 80 HWE results and 1.4 × 10⁻⁶ for 160 MAF results. These comparisons use the printed PLINK values and its dosage precision.
