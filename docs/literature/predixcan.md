# Predict gene expression and estimate TWAS inflation

[Estimate model-specific inflation](#estimate-model-specific-inflation-for-s-predixcan) from null statistics, or predict expression using the workflow below.

Use `predixcan` with fitted PredictDB weights. It produces one predicted expression value per person and covered gene. Scoring runs entirely in Java. Choose the tissue, population, genome assembly and model key before running.

**Check coverage before using predictions.** A partial prediction is the sum for compatible variants only. A gene with no overlap has no prediction column. A missing dosage can make an individual value unavailable even when every variant was present. Read `WARNINGS.md`, `coverage.tsv` and `variants.tsv` together.

## Run

Use an unused output directory for each command. Replace `omicsmatic.jar` with the local executable JAR.

```sh
java -jar omicsmatic.jar predixcan --model weights.db --dosage data.txt.gz --samples ids.tsv --out scores
java -jar omicsmatic.jar predixcan --model R015.db --schema rossi-cis --vcf panel.vcf.gz --mode gt --out cis
java -jar omicsmatic.jar predixcan --model weights.db --key varID --match b38 --vcf-list inputs.txt --mode ds --out tissue
java -jar omicsmatic.jar predixcan --model weights.db --bgen data.bgen --sample data.sample --use-rsid true --out panel
```

* **Model**. Supply a closed, standalone SQLite PredictDB database with `weights` and `extra`. The default key is `rsid`. Specify a column with `--key` for another identifier. Explicit keys follow the MetaXcan chromosome-prefix convention for build 38. Inspect the recorded effective key and variant IDs. The default allele columns are `ref_allele` and `eff_allele`. Select `--schema rossi-cis` for `refAllele` and `effectAllele`. The model stays read-only.
* **Text**. Supply headerless whitespace-separated rows with chromosome, variant ID, position, first allele, second allele, frequency and one second-allele dosage per person. Each value is between 0 and 2 or `NaN`. The frequency does not rescale predictions. Supply one tab-separated FID and IID pair per line without a header, in dosage order.
* **VCF**. Use diploid biallelic records. Supply `--mode gt` for genotype calls or `--mode ds` for alternate-allele dosage. For multiple files, list one path per line relative to the list file. Sample IDs and order must agree. Each sample name becomes both FID and IID. A literal ID of `.` is ignored. With `--match b38`, supply positions already on GRCh38 for keys like `chr1_101_A_G_b38`. This option performs no liftover. Split multiallelic sites first and verify the calls for each alternate allele. Resolve duplicate matched keys before running.
* **Missing calls**. A diploid GT with missing alleles counts observed alternate copies, so `./.` contributes zero ALT copies and `.|1` contributes one. The command warns about these calls. Prefer DS with `.` if missing values should propagate to the prediction. DS uses the supplied decimal value as a double. Readers that round to a 32-bit float can produce small differences.
* **BGEN**. Use layout 2 with diploid biallelic dosages. The default uses the primary ID. Select `--use-rsid true` to match the stored rsID. The second allele in file order defines dosage. If sample IDs are absent, supply an Oxford sample file with `ID_1 ID_2` and the matching type row. Embedded IDs become both FID and IID. Any accompanying sample file must agree exactly.
* **Size**. Use `--genes genes.txt` for one exact gene ID per line, including version suffixes where applicable. The score matrix may use at most one quarter of the maximum Java heap. Split large runs by gene or increase the heap. The reader limits the database to 4 GiB, five million weights and 500,000 annotations.

## Interpret and troubleshoot

For each matched variant, the contribution is the fitted coefficient multiplied by the effect-allele dosage. Input order determines accumulation order. An SNP allele swap uses two minus the supplied dosage. The scorer checks literal orientations before complements. It does not swap indels, add an intercept, center samples or rescale partial scores. Palindromic alleles are ambiguous. Verify their strand or select `--skip-palindromic true`.

| File | What to check |
|---|---|
| `predictions.tsv` | FID and IID followed by covered genes. A missing dosage propagates as `NA` to affected sample and gene pairs. |
| `coverage.tsv` | For every selected gene compare observed weight count, matched count, annotation and missing predictions. Review each `PARTIAL` or `NO_OVERLAP` row. |
| `variants.tsv` | Check allele orientation, mismatches, absent keys, palindromic exclusions and missing dosages. |

**Skipped, exit 3.** Supply missing inputs. If there is no overlap, check the key, assembly, allele definitions and filters. If the matrix is too large, reduce the gene list. **Failed, exit 2.** Correct the reported model, call, duplicate, format or sample-order problem and rerun in a fresh directory. Never use skipped or failed output for downstream analysis.

## Evidence and limits

* [R015, Nature Genetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/#Sec25) applied tissue-specific CIS weights to held-out genotypes. The [authors’ script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP6.Apply_EpiXcan_CIS_MODULE_Models/1.make_MetaXcan_sh_CIS.pl#L62-L71) uses genotyped VCF. The [public deposit](https://zenodo.org/records/18936827) provides the CIS_HP model used below.
* [R024, AJHG](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/#sec2.10.1) imputed expression from UK Biobank genotypes. Its [whole-blood workflow](https://github.com/hakyimlab/twas-inflation/blob/9a1577e6a802978cce7952847d76d7f981c318c6/submission/predixcan_n-and-p-null_pred.slurm#L21-L41) also performs build conversion. Prepare coordinates separately. The command covers prediction only. Model training, association testing, variance correction and cohort replication are outside this check.
* The comparison pins [MetaXcan Predict.py](https://github.com/hakyimlab/MetaXcan/blob/964f1fdb5bf9585585690e85bb0eca7b67663ddb/software/Predict.py) and its [scoring code](https://github.com/hakyimlab/MetaXcan/blob/964f1fdb5bf9585585690e85bb0eca7b67663ddb/software/metax/predixcan/Utilities.py#L263-L278) at release 0.8.1 for reproducibility. The exact individual prediction executable used by each study is unconfirmed.

## Reproduce the comparison

Use Python 3.12 in a disposable environment for the comparison only. Install the dependencies listed in [RESULTS.json](predixcan/RESULTS.json) and extract the pinned MetaXcan release. Skip this check if the software or public model is unavailable. The Java command itself needs neither Python nor a network connection.

```sh
python tools/literature/predixcan/rossi.py --out reference
python tools/literature/predixcan/compare.py --java java --jar omicsmatic.jar --model reference/R015.db --predict MetaXcan/software/Predict.py --work new-check
```

The download uses byte ranges. It checks the selected ZIP member, its CRC and SHA-256. The full archive checksum is publisher metadata. Java reads the original member directly. For upstream only, the verifier renames two allele columns on a separate copy and checks every row, storage type and row order.

Seven synthetic samples exercise 57,815 weights across 4,732 genes. The reference uses text dosages for all three scenarios. Java additionally reads the equivalent VCFs. The verifier checks predictions by gene, sample order, coverage for all genes and missingness. BGEN uses separate Java fixtures. No participant data were used.

| Input | Full genes | Partial genes | No overlap | Finite values | Missing values |
|---|---:|---:|---:|---:|---:|
| Complete fractional dosages | 4,732 | 0 | 0 | 33,124 | 0 |
| Flips, omissions, mismatches, palindromic filtering and missing calls | 704 | 3,964 | 64 | 32,517 | 159 |
| Complete hard calls | 4,732 | 0 | 0 | 33,124 | 0 |

The largest observed absolute difference across 98,765 finite values was zero. The verifier uses absolute and relative tolerances of 1e-12. All 159 missing values agreed. This comparison tests the fitted-weight calculation with synthetic inputs. It does not establish predictive accuracy in a study population.

## Estimate model-specific inflation for S-PrediXcan

Use `predixcan estimate-phi` with **null squared Z statistics** for one model and tissue. Predicting expression alone does not estimate inflation. Choose the estimator before preparing files. Both run locally in Java. No R installation or upstream download is required for analysis.

| Method | What to supply | Reported φ for each gene |
|---|---|---|
| `grid` | Means or replicate files across sample sizes N and simulated heritabilities h² | max(0, slope + slope SE) |
| `job` | Replicate statistics at one N and h² | max(0, (mean − 1 + 2s) / (N h²)) |

The [R024 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/) describes an unweighted regression of the mean squared Z on N times h². The [authors’ guide](https://github.com/hakyimlab/twas-inflation/wiki/Estimating-phi-for-variance-control-method) fits a free intercept and floors the adjusted slope at zero. Its example settings differ from the paper. The paper used 1,000 simulations at each of 35 combinations of N (2,000, 6,000, 10,000, 14,000, 16,000, 18,000 and 20,000) and h² (0, 0.25, 0.5, 0.75 and 1). Each combination contributes one mean, even if replicate counts differ. The usual residual degrees of freedom are the number of settings minus two.

The [single-setting job](https://github.com/hakyimlab/twas-inflation/blob/9a1577e6a802978cce7952847d76d7f981c318c6/submission/predixcan_n-and-p-null_pred.slurm) runs [est_phi.R](https://github.com/hakyimlab/twas-inflation/blob/9a1577e6a802978cce7952847d76d7f981c318c6/code/est_phi.R). For r replicates, the script uses s = sample SD / √(r − 1). The script sets reported `chi_se` to zero whenever φ is zero, including when replicate values vary.

### Files and commands

Use plain UTF-8 TSV with literal tabs and unquoted fields. Gzip files may end in `.gz`, `.bgz` or `.bgzf`. A replicate file starts with unique gene IDs, one per column, in the same order for every file. There is no row ID. Each subsequent line is one null replicate. Provide at least two per file. Check that values are finite and nonnegative. Signed scores, observed association statistics and P values are inappropriate inputs.

```tsv
G1.1	G2.2
6	0.25
7	0.50
8	0.75
```

For the grid, supply a settings file with header `sample_size`, `h2`, `path`. Paths can be absolute or relative to that file. Give a different file for each distinct setting. Use at least three settings and at least two distinct products of N and h². Use positive integer N and simulation h² from 0 to 1. The single-setting job requires h² above zero.

```tsv
sample_size	h2	path
2000	0	null-2000-0.tsv.gz
6000	0.5	null-6000-05.tsv.gz
10000	1	null-10000-1.tsv.gz
```

For precomputed means use `--grid`. Replace the path column with one column per gene, preserving literal IDs. The output flags unknown replicate counts. The following commands illustrate separate runs. Use an unused destination and a closed input database without an existing φ column.

```sh
java -jar omicsmatic.jar predixcan estimate-phi --method grid --grid-files settings.tsv --model original.db --out grid-calibration
java -jar omicsmatic.jar predixcan estimate-phi --method grid --grid means.tsv --out grid-estimates
java -jar omicsmatic.jar predixcan estimate-phi --method job --sample-size 100000 --h2 0.9 --chi-table null.tsv.gz --model original.db --out job-calibration
```

### Check the output before use

1. Inspect `settings.tsv` for counts, N, h², products and input checksums. Review the input hashes in `manifest.yaml`. Check the simulation population and model provenance separately.
2. Read `phi.tsv` for every input gene, including estimates absent from the database. It includes the fitted intercept, signed slope and its SE for the grid, or the mean and reported SE for the job. Replicate counts are totals over settings. Inapplicable or unknown fields use `NA`. The Java reader keeps underscores literally and warns because the R job splits names on underscores.
3. With `--model`, review `matches.tsv`. The new `model.db` contains only `extra` and `weights` plus the four job indexes. It appends φ to exactly matched annotations, omits unmatched annotations and retains all weights, even for missing annotations. Supply unique text keys in `extra.gene` and weight columns `gene` and `varID`. Check your downstream allele and model schema separately. Additional tables and constraints are outside this export. The original database stays unchanged.
4. For MetaXcan tag 0.8.1, select the new model and `source-phi` calibration. Supply the **target GWAS** sample size and heritability. The downstream correction divides the raw Z by the square root of 1 + φ N h². Check every required gene has a factor. Never fill missing factors with zero.

**Exit 3 skips analysis.** Restore missing inputs, resolve a model with no overlapping gene IDs, or install a complete platform-compatible JAR with a writable executable temporary directory for SQLite. **Exit 2 means an error.** Correct malformed tables or options. For a database with a journal or WAL, export a closed standalone copy using SQLite. Preserve live sidecars. Read stderr and `WARNINGS.md` when available and retry in a fresh directory. Review warnings even on success.

### Reproduce the checks

[Recorded comparisons](predixcan/PHI-RESULTS.json) separate synthetic controls from the [published model](https://uchicago.box.com/s/w0nzszuvuwcsznvo8x4c15o4hujqrwm7/file/1698223674379) and [Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087401.1/mmc3.xlsx). The 660 published pairs of quantiles and means fall within the range allowed by the 7,247 model factors, assuming matched gene sets. Three negative reported heritabilities produce increases. Three other estimates exceed one. The audit retains all six values as published. These aggregate bounds cannot recover the missing null replicates, individual gene corrections or participant-level results.

Use Python 3.11+ from the repository root. For the first check, supply the unmodified linked R script from the indicated commit and install the R packages listed in [reference_phi.R](../../tools/literature/predixcan/reference_phi.R). The second uses a synthetic model with 7,247 columns. The third checks SHA-256 before reading the two public files in memory and requires SQLite deserialization support. Replace `--download` with `--model en_Whole_Blood.db --table mmc3.xlsx` for offline use.

```sh
python tools/literature/predixcan/verify_phi.py --jar omicsmatic.jar --upstream est_phi.R --out comparison
python tools/literature/predixcan/scale_phi.py --jar omicsmatic.jar --out width-check
python tools/literature/predixcan/check_r024.py --download --out published.json
```
