# R010 · Prepare metabolite gene masks

[The Nature Genetics article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513840/) describes two-step rare variant association testing with REGENIE 3.1.1 through DNAnexus Swiss Army Knife 4.9.1. This command prepares local REGENIE input files from previously called and annotated human variants. It separates synonymous controls and makes overlaps between masks inspectable. **No DNAnexus job, association test or gene P value is produced by this command.**

After preparation, [test quantitative burdens in Java](regenie-burden.md) with the same callable variants and matched LOCO predictions. Run the synonymous controls separately.

## Input and choices

Use a UTF-8 tab-separated file with exact IDs matching your genotype data. Supply one resolved annotation per variant and gene in a single genome assembly. For the study, the authors selected the most severe VEP 106.1 consequence across protein-coding transcripts and used LOFTEE, REVEL and CADD v1.6. Resolve transcript ties upstream. These synthetic rows illustrate the file format.

```text
id	gene	chr	position	consequence	plof	loftee	vep_impact	cadd_phred	revel	maf
v1	G1	1	12	stop_gained	1	HC	HIGH	NA	NA	0.00005
v2	G1	1	17	missense_variant	0	NA	MODERATE	21	0.1	0.002
v3	G1	1	23	missense_variant	0	NA	MODERATE	20	0.5	0.003
v4	G1	1	33	synonymous_variant	0	NA	LOW	NA	NA	0.001
```

```sh
java -jar omicsmatic.jar metabolite-masks build --input annotated.tsv --out masks \
  --plof-base vep-high --mask-five damaging-missense --chromosome 1
```

* Use chromosomes 1 through 22 or X and positive base positions. Omit `--chromosome` to include all chromosomes. A variant ID must resolve to one locus and a gene to one chromosome. Use simple IDs without whitespace or commas.
* Supply a pLOF indicator (0 or 1), LOFTEE status (HC, LC or NA) and VEP impact (HIGH, MODERATE, LOW or MODIFIER). A pLOF flag and LOFTEE status are separate evidence. Missing LOFTEE status cannot qualify a variant as high confidence.
* A damaging missense call requires `missense_variant` and **CADD PHRED > 20 or REVEL > 0.5**. Equality does not pass. Change thresholds with `--cadd-cutoff` and `--revel-cutoff`. If one score suffices the other may be NA. If damage is unresolved due to NA, the default `--missing-scores error` fails. `--missing-scores exclude` withholds the damage assignment and retains ordinary missense eligibility.
* `--plof-base hc|vep-high|all` selects high-confidence, VEP HIGH or all supplied pLOF calls for M3a and M3b. `--mask-five damaging-missense|vep-high|union` interprets the fifth definition as score-qualified missense, any VEP HIGH or their union. Both options are required. These are explicit modeling choices because the publication does not supply the generating mask code.

| Label | Included calls |
| --- | --- |
| M1 | pLOF with LOFTEE HC |
| M2 | pLOF with VEP HIGH |
| M3a | Selected pLOF base or damaging missense |
| M3b | Selected pLOF base or any missense |
| M4a | Fifth definition chosen above |
| M4b | Missense excluding pLOF |
| SYN | Synonymous variants in a separate bundle |

The six noncontrol labels occur in Supplementary Table 8. Their correspondence to the six prose definitions above is inferred. The Methods give frequency cutoffs of 0.005% and 0.5%, represented by `--bins 0.00005,0.005` as fractions. Table 8 also contains a singleton result. Optional `maf` is a fraction in [0, 0.5] or NA. The cumulative preview includes equality and never filters the output. REGENIE applies its own alternative-allele frequencies and singleton policy. Confirm allele orientation and the analysis population before interpreting bins.

## Use the outputs

`membership.tsv` records each selected input pair, category, eligible masks and preview bins. Each annotation category encodes one membership combination. This permits overlapping mask definitions with a single annotation per pair. Empty masks are omitted with warnings. `sets.txt` uses the earliest included position per gene as a reporting coordinate. `aaf-bins.txt` holds the comma-separated cutoffs. The following example requires the project's managed REGENIE 4.1.3 runtime and a compatible quantitative `regenie-tools --method fit` model. Genotype format, allele order, block size, MAC floor, test and collapse rule are example settings.

```sh
java -jar omicsmatic.jar regenie-tools --method genes --runtime MANAGED_HOME \
  --format bed --genotypes GENOTYPE_PREFIX --allele-order last --genome-build b38 \
  --block-size 100 --model FIT_BUNDLE --test additive --min-mac 1 --correction none \
  --annotations masks/annotations.txt --set-list masks/sets.txt --masks masks/masks.txt \
  --mask-rule max --aaf-bins 0.00005,0.005 --vc-max-aaf 0.005 --gene-tests burden --out NEW
```

For synonymous testing, prefix **all three** filenames with `syn-` and choose a fresh output path. Inspect membership and downstream reports. **SKIP3** means required inputs, selected rows or eligible variants are missing. Restore them or change the selection. **FAIL2** means an annotation or option is inconsistent. Read stderr, `WARNINGS.md` and `analysis-status.json` before retrying. The separate REGENIE command skips execution if its managed runtime is unavailable.

R010 reports 249 phenotypes, 19,026 genes, leave-one-chromosome-out predictions with and without a trait-specific polygenic score, and adjustment for age, sex, fasting and ten ancestry PCs. It describes Cauchy combination across masks and bins. Both adjusted and unadjusted results are relevant. The paper's single-variant MAC >5 and reporting MAF <0.0005 rules belong to the separate ExWAS. The [public author scripts](https://github.com/comp-med/ukb-mgwas/tree/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/02_GWAS/ancestry_specific/EUR) use REGENIE 3.2.5 for common variants, pruned BED input at step 1 and 23 array tasks for BGEN analysis at step 2. They do not establish the private WES job arguments or chromosome partitioning.

## Verification

The [verifier](metabolite-masks/verify.py) streams the [public workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12513840.1/41588_2025_2355_MOESM4_ESM.xlsx) into memory and checks its SHA-256, `9d98d479da85d937465cef5018081e7e3e20fe569dd450b9eb2686f589ee50cf`. It inventories 3,709 strongest-mask rows in ST8. ST9 gives 4,131 associations for 326 distinct variants. The verifier checks repeated rows for consistency and uses 189 missense and 11 synonymous variants with no pLOF assignment. It encodes these terms as MODERATE and LOW, respectively, for the stated missense-only fifth-mask profile. ST9 lacks LOFTEE and VEP impact columns, so no pLOF labels are reconstructed. One missense variant lacks REVEL. The threshold test and an independent expansion of generated files agree on 172 damaging missense calls. Using the published minor effect-allele frequencies, 57 of the 200 pairs qualify at 0.00005 and all 200 at 0.005. These are selected published hits, insufficient to recover the original burden sets or P values.

The independent downstream check uses the project's anonymous [REGENIE example fixtures](https://github.com/rgcgithub/regenie/tree/5ff08954c5ada4c8fd037a8d38cbb57acbf0dd01/example). It runs a local 4.1.3 quantitative fit and two strict step-2 tests on 500 simulated individuals, 60 synthetic annotations and a 0.5 cutoff chosen for the example. It checks 180 memberships across 12 burden and two synonymous rows, decodes the simulated BED separately to verify maximum-dosage frequencies and checks one-degree-of-freedom chi-square tails against printed log P values. [REGENIE's input documentation](https://rgcgithub.github.io/regenie/options/) and the [3.1.1 file examples](https://github.com/rgcgithub/regenie/tree/05b76b4d4bb1c09dd569dc1d59169043b737393b/example) cover the annotation, set-list and mask formats.

```sh
python -I -B -X utf8 docs/literature/metabolite-masks/verify.py \
  --source SCRATCH_DIR --java /path/to/java --jar /path/to/omicsmatic.jar \
  --regenie /path/to/regenie --out new.json
```

Use Python 3.11+, openpyxl and an existing writable scratch directory. The verifier can recognize the hash-pinned development Cygwin executable from a project build staging directory. Otherwise supply `--regenie` explicitly. Override `--cygwin-bin` or `--fixtures` when required. If no executable is available the verifier records the public checks and skips the downstream test with exit 3.
