# Original ARACNe-AP execution

The 2016 ARACNe-AP release estimates pairwise mutual information by adaptive partitioning, screens edges at a calibrated cutoff, and optionally applies the data-processing inequality (DPI). The full workflow resamples expression profiles, builds a network per seed, and uses a Poisson test to consolidate repeated edges. The pancreatic ductal adenocarcinoma paper specifies ARACNe-AP for the CUMC, ICGC and UNC expression networks. The authors obtained their TCGA network from an R package. The paper does not identify the exact JAR or all random seeds. The project pins the executable that the cited original-method paper made available. [Pancreatic study reporting summary, page 32](https://www.nature.com/articles/s41588-026-02714-8.pdf#page=32) · [Lachmann et al. (2016)](https://doi.org/10.1093/bioinformatics/btw216) · [Author's release](https://sourceforge.net/projects/aracne-ap/files/)

## Private installation

**Each user must supply an authorized original installation and Java 8.** Review the Columbia terms and confirm the required nonprofit eligibility for internal academic or educational use. The project distributes its own adapter. The original software remains with each user. The reference file was published April 1, 2016, has 3,184,968 bytes and SHA-256 `7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1`. The authors' GitHub source tree also carries the Columbia license. [SourceForge license](https://sourceforge.net/p/aracne-ap/wiki/Home/#license) · [Original binary](https://sourceforge.net/projects/aracne-ap/files/Aracne.jar/download) · [GitHub license at the audited source commit](https://github.com/califano-lab/ARACNe-AP/blob/30967ea10494fcb42c2bfd00604c94907da5397b/LICENSE.md)

Choose a private directory you control. An eligible user who accepts the terms can install with the following commands. A pre-existing verified file can be passed directly to the CLI.

```sh
mkdir -m 700 private-aracne
python3 tools/literature/aracne/install_original.py --accept-private-academic-terms --out private-aracne/Aracne.jar
```

The qualified 2016 executable includes a legacy nested-JAR launcher. Java 11 and 21 failed to load its bundled jargs dependency. OpenJDK 8 succeeded. For Linux x86-64, the tested Eclipse Temurin JRE was 8u514-b01. The 41,870,390-byte compressed archive has SHA-256 `b3e38dc60261a548fe83d297bf6faf7880f1b84f7d48e5741f3c6f3c3021cd4d`. Unpack it into your private directory. Set `ARACNE_AP_JAR` and `ARACNE_AP_JAVA8` to absolute paths, or pass `--jar` and `--java8` per run. Launch OmicsMatic itself with its usual modern Java executable. [Temurin 8u514-b01](https://github.com/adoptium/temurin8-binaries/releases/tag/jdk8u514-b01)

## Run inference

The expression file is a plain tab-separated matrix beginning with `gene`, followed by unique sample IDs. Provide finite numerical values and one row per unique measured gene. The regulator file contains one gene ID per line, with no header. Read compressed inputs into uncompressed files before running the original executable. Choose a new output directory for each command.

```sh
java -jar omicsmatic.jar aracne-ap infer-original --expression expression.tsv --regulators regulators.txt --pvalue 1e-8 --seed 1 --out single
java -jar omicsmatic.jar aracne-ap infer-original --expression expression.tsv --regulators regulators.txt --pvalue 1e-8 --seed 1 --no-dpi --out single-mi
java -jar omicsmatic.jar aracne-ap network-original --expression expression.tsv --regulators regulators.txt --pvalue 1e-8 --seed 1 --bootstraps 100 --out consensus
```

`infer-original` runs the original threshold calibration and a single unresampled network. `network-original` calibrates once, draws one bootstrap for each successive integer seed, and consolidates. Its default is 100 bootstraps with Bonferroni correction. Set `--no-bonferroni` for the original unadjusted Poisson test. Set `--threads`, `--heap-mb`, and `--timeout-seconds` to match available resources. The timeout covers the complete run. The packaged CLI records the actual calibrated MI cutoff and its SHA-256 in `manifest.yaml`. A previous original calibration may be reused with `--calibration FILE` when its p-value and sample count match. Keep its original filename.

Successful single-run `network.tsv` contains the original `Regulator`, `Target`, and `MI` columns. The consolidated output adds `pvalue`. Private `upstream/` contains the original calibration, per-run products, and logs. Random upstream filenames can change between runs. Compare directed gene pairs and their numerical values.

**SKIP3** reports a missing prerequisite, a JAR checksum mismatch, an incompatible JVM or an inability to launch it. Supply the pinned private JAR and Java 8 and rerun in a fresh directory. **FAIL2** reports invalid options or inputs, process failures, timeouts or missing/invalid output. Check `WARNINGS.md`, correct the issue and use a new destination. A warning about zero edges means the tool finished and returned an empty network.

## Human expression validation

The original and packaged software were run independently on 25 human B-cell profiles from `bcellViper` 1.48.0. The annotation provided five cord-blood, five naive, five memory, five centroblast and five centrocyte profiles. The full panel contains 6,249 genes and 621 measured regulators. A compact panel used the 512 most variable measured genes and its selected 24 regulator names for repeated bootstrap comparisons. The archive holds 211 total profiles, including additional tissue and cell-line classes. The comparison retained the five selected observational groups. The source tree, reference generation, checksum and full readback are preserved in the project's reference manifest. [Bioconductor dataset](https://bioconductor.org/packages/bcellViper) · [Pinned reference and restore command](../viper-activity/ORIGINAL-REFERENCES.json)

Both panels use the same 25 sample IDs, MI significance setting 0.01 and first seed 11. The benchmark uses 20 bootstraps for the compact panel. The full panel assesses single-run MI and DPI on every eligible regulator-target pair. These settings qualify software behavior. The pancreatic study analysis is documented separately.

Restore the public input as specified in the linked manifest. The verification scripts require R with Biobase, Python 3.11 or newer, the private original installation and an OmicsMatic JAR containing these operations. Create new output directories through the scripts.

```sh
python3 tools/literature/aracne/original_compare.py --jar "$ARACNE_AP_JAR" --java8 "$ARACNE_AP_JAVA8" --omicsmatic omicsmatic.jar --reference bcellViper.rda --out comparison
python3 tools/literature/aracne/original_native_estimator_compare.py --qualification comparison --omicsmatic omicsmatic.jar --out native-mi
```

The first comparison checks complete direct and packaged networks, both correction choices, all twenty individual bootstrap outputs and native DPI on the upstream MI graph. The second checks the independent Java AP estimator against the original software at the identical absolute cutoff. Every gene was checked for tied expression values within samples. Use the original process adapter when exact upstream MI or bootstrap behavior is required.

### Measured results

At the seeded cutoff of 0.7573920403957021 nats, the original executable reported 869 edges on the full panel before DPI and 868 afterward. DPI removed the ZMYND11 to BCAP31 edge, whose upstream MI was 0.771717524281887. Native DPI removed the same edge from the original MI table and preserved all 868 remaining scores exactly. The compact panel produced 31 single-run edges both with and without DPI. Across the 20 compact-panel bootstraps, the original consolidation produced 69 Bonferroni-corrected edges and 1,509 uncorrected edges. Some reported p-values were exactly zero and are preserved. [All direct and packaged comparisons](ORIGINAL-RESULTS.json)

The independent native AP estimator selected 384 full-panel edges before DPI at the same absolute cutoff. Of those, 94 matched an original directed gene pair. The largest MI difference among shared pairs was 0.38437108321523317 nats. Every expression row in this comparison was internally tie-free. These differences affect which edges cross the threshold. Study replay should use the private original adapter. [All estimator comparisons](ORIGINAL-NATIVE-ESTIMATOR.json)
