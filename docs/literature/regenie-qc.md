# Carry imputation QC into REGENIE association tests

Use `imputed-panel qc` once on the full panel. Pass that completed directory as `--panel-qc` to `regenie-tools --method qt-java` or `bt-java` on **one original autosomal BGEN shard per run**. The command applies both the participant and marker selections. You can use matched external LOCO predictions or a fitted model. See [panel input files](imputed-panel.md), [BGEN and INFO](regenie-bgen.md), [quantitative outcomes](regenie-qt.md), [binary outcomes](regenie-bt.md) and [inheritance](regenie-nonadditive.md).

**Decide which population the INFO threshold refers to.** The panel filter uses the supplied MFI value as a decimal. The association tests recompute INFO from the probabilities of people retained for that trait. Even when both use the same nominal cutoff the answers can differ. The cited methods do not establish the exact INFO denominator in every analysis. Record the source, population, assembly and allele order before selecting a filter.

| Option | Calculation | Boundary |
| --- | --- | --- |
| `imputed-panel qc --profile p250-ukb` | External INFO alone, no MAF or hard-call filter | INFO > 0.7 |
| `--profile r038-hrc` or `r038-topmed` | External INFO, panel or dosage MAF and hard-call checks | INFO > 0.3, MAF > 0.0001, sample missing < 0.05, marker missing < 0.1 and exact HWE P > 10⁻⁸ |
| `--profile r040-ukb` | External INFO and panel or dosage MAF | INFO > 0.7, MAF > 0.01 |
| `regenie-tools --info-gt X` | Optional additional trait-specific INFO filter | Strictly greater than X |
| `regenie-tools --min-info X` | Optional additional trait-specific INFO filter | At least X |

Choose at most one trait-specific INFO option. Without either, panel decisions still apply. For example, an external INFO of exactly 0.7 fails the P250 screen. A value of 0.700000000000000001 passes even if the trait-specific INFO is lower. `--min-mac` is inclusive and uses observed alleles in the trait analysis.

## Examples on generated data

After running the checks below, use the generated files in `check/synthetic`. These examples use an intentionally permissive Firth trigger of 0.5 for testing. Choose a justified trigger for your study. Run the following commands from the project directory with a local JAR named `omicsmatic.jar`.

```sh
java -jar omicsmatic.jar imputed-panel qc --input check/synthetic/panels.tsv --sample check/synthetic/example.sample --omit check/synthetic/omit.txt --profile p250-ukb --id-field rsid --out qc-milton
java -jar omicsmatic.jar regenie-tools --method bt-java --format bgen --genotypes check/synthetic/chr2.bgen --sample check/synthetic/example.sample --panel-qc qc-milton --phenotypes check/synthetic/phenotypes.txt --phenotype-columns BT --covariates check/synthetic/covar.txt --covariate-columns AGE --loco check/synthetic/BT.loco --allele-order first --min-mac 400 --correction firth-approx --p-threshold 0.5 --approx-carriers true --out milton-bt
java -jar omicsmatic.jar imputed-panel qc --input check/synthetic/panels.tsv --sample check/synthetic/example.sample --omit check/synthetic/omit.txt --profile r038-topmed --id-field snpid --maf-source dosage --hard-gap 0.1 --out qc-topmed
java -jar omicsmatic.jar regenie-tools --method qt-java --format bgen --genotypes check/synthetic/chr1.bgen --sample check/synthetic/example.sample --panel-qc qc-topmed --phenotypes check/synthetic/phenotypes.txt --phenotype-columns QT --covariates check/synthetic/covar.txt --covariate-columns AGE --loco check/synthetic/QT.loco --allele-order last --min-mac 5 --out topmed-qt
```

1. Check the complete panel roster and the order of the manifest, MFI and BGEN records. Prepare different panels separately. The R038 missingness filter uses all supplied shards, so screening chromosomes separately can change who is included. Choose the hard-call distance explicitly. `0.1` is a test setting.
2. Supply the same BGEN bytes and the same Oxford sample file used for QC. For embedded IDs alone, the association reader requires unambiguous FID_IID pairs. The QC roster records the raw embedded key twice in this mode. An explicit Oxford file is preferable when identifiers contain underscores. Verify the original order yourself for files without embedded IDs.
3. Review `keep.tsv`, `samples.tsv`, `extract.txt` and `variants.tsv`. The reader checks their hashes against the manifest and `panel-bridge.tsv`. It locates the exact shard by digest and reads the corresponding variant rows in order. The sample mask precedes sex and complete-case selection. Marker IDs in every association table use the chosen `rsid` or `snpid` field. A unique SNPID permits repeated rsIDs. In ordinary runs without the panel option, REGENIE still requires unique rsIDs.
4. Compare `panel-selection.tsv` against `dosages.tsv`. The former includes both INFO values, panel MAF, QC dosage MAF, the panel decision and trait-specific N and MAC. In `excluded.tsv`, PANEL_QC takes precedence over trait-level filters. Inspect the individual reasons in the selection table. Cohort exclusions can change the traits, covariate levels and predictions available for a test. Confirm the selected population before interpreting effects.

**SKIP3** means restore the missing files, or skip the dependent analysis if they are unavailable. **FAIL2** means inspect `WARNINGS.md` and `analysis-status.json`. For old or inconsistent QC outputs regenerate the complete panel directory with the original inputs. Run into a fresh destination. An MFI-only screen cannot establish participant eligibility. Empty association results are not published as successes.

## Evidence and limits

* [P250, MILTON](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/) used REGENIE for binary traits with approximate Firth, INFO > 0.7 and MAC ≥ 400. The profile covers the external INFO step. Use the correct association options independently. The trigger was unspecified. [Supplementary Tables 9b and 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/41588_2024_1898_MOESM4_ESM.xlsx) yielded 20 traits and 3,540 rows mapping to 3,270 distinct UK Biobank tests and 545 markers. The minimum reported INFO was 0.712658. The lowest autosomal MAC estimated from reported N and rounded frequency was about 415.68. Exact counts remain unknown. The 13 chromosome X markers need ploidy-aware denominators. Retain the 100 markers with multi-base alleles when auditing the published table.
* [R038](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851931/) compared HRC + UK10K and TOPMed for 34 traits. Hard-call thresholds, missingness ordering and founder choices require confirmation for full replication. [R040](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) uses different thresholds for its UK Biobank analysis. See the [panel guide](imputed-panel.md) for assumptions.
* We checked the 532 published autosomal marker definitions in 22 shards with deliberately artificial genotypes, MAC exactly 400, external published INFO and artificial traits. These checks verify identity, allele orientation and boundary decisions. The individual study inputs and the pre-filter universe were unavailable.
* Across 18 original REGENIE 4.1.3 comparisons with explicit participant and variant lists, 214 synthetic associations and 146 exclusions agreed on admission. Independent checks covered all 360 dosage rows. The maximum absolute difference against independent fits was below 8.74 × 10⁻¹⁰. **Review 17 numeric fields in nine binary results** that exceeded the original printing allowance of 2 × 10⁻⁸ plus 0.51 units of the sixth significant digit. Each absolute difference was below 0.000024. Verify borderline results with the intended release.

## Reproduce

Use fresh destinations and Java 17 or later. The first script runs on Linux x86-64 and verifies the [pinned original](../../tools/literature/regenie_qt/releases.json). Skip the original comparison if downloads or execution are unavailable. Native runs with supplied predictions need no upstream install. Place P250.xml, R038.xml and P250.xlsx under `sources` using the URLs and SHA-256 values in [verify.py](../../tools/literature/regenie_qc/verify.py). The checks use Python 3.11, NumPy, SciPy and openpyxl.

```sh
python tools/literature/regenie_qc/reference.py --out controls --allow-download
python tools/literature/regenie_qc/verify.py --java java --jar omicsmatic.jar --controls controls --inputs sources --out check
```

Inspect `checked.json`, `differences.tsv`, `studies/study-audit.tsv` and `studies/study-variants.tsv` alongside the [recorded results](regenie-qc/RESULTS.json). The [independent calculations](../../tools/literature/regenie_qc/independent.py) and [published table checks](../../tools/literature/regenie_qc/studies.py) have separate scopes.
