# Predict gene expression from individual genotypes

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
