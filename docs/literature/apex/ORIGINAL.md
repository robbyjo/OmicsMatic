# Original APEX cis-eQTL analysis

The `apex-qtl` original operations call APEX's C++ executable to build covariate-adjusted variant covariance, produce cohort cis-eQTL scores, combine scores across cohorts and select conditional signals. In P212 the authors used APEX for fixed-effect cis-eQTL meta-analysis and stepwise selection at P ≤ 10⁻⁵. Their subsequent all-but-one isolation used Apex2R. They did not identify the exact C++ commit or flags. [P212 article](https://doi.org/10.1016/j.ajhg.2025.09.003) · [Deposited study results](https://doi.org/10.5281/zenodo.16647432)

## Obtain the private Linux runtime

The default installer builds the original July 21, 2023 source at commit `c8ff6b38b202919c34df41bc94809e96fee857ff`. Its source archive SHA-256 is `8a84136cc13f51723920e1cf4767034dc92158b3c3634cab6b13cd1d2c505356`. An alternative restores the authors' 2021 static Linux x86-64 executable from commit `63b605e00766141693a69eee6d630ad8ec3b9de0`. Its gzip SHA-256 is `4a33245b6d16fe480bae70565618fa3837ecb4d7ca8d15ce8b5e81209f2a300f`, and its unpacked SHA-256 is `ab417f08d69fe0b67fd2b9d2ae5ba22d304aa8a0370f0b36269676b06bc69733`. The C++ project publishes compilation and execution instructions. Its source files carry a copyright and warranty notice. We found no project-wide license grant in the pinned tree. The MIT declaration under `src/R` applies to that R component. Obtain the C++ distribution directly from the authors for your permitted use. [Source and installation instructions](https://github.com/lin-lab/apex/tree/c8ff6b38b202919c34df41bc94809e96fee857ff) · [Original binary](https://github.com/lin-lab/apex/blob/63b605e00766141693a69eee6d630ad8ec3b9de0/bin/apex_Linux_x86_64.gz) · [C++ notice](https://github.com/lin-lab/apex/blob/c8ff6b38b202919c34df41bc94809e96fee857ff/src/Main.cpp)

On a Debian/Ubuntu Linux host, use Python 3.12+, GNU C++ with OpenMP, GNU make, Boost headers, the HTSlib runtime, and zlib, LZMA and Zstandard development libraries. The installer uses `apt-get download` and `dpkg-deb -x` in a temporary private directory for Eigen, HTSlib headers and standalone Rmath. It downloads the three pinned header projects and checks their SHA-256 digests. No sudo or system package change is required. For the official static executable, only the Linux x86-64 runtime, Python and network access are needed.

```sh
python3 tools/literature/apex/install_original.py --release source-2023 --directory "$HOME/tools/apex-2023"
export APEX_BIN="$HOME/tools/apex-2023/apex"

# Install the compile-free historical executable
python3 tools/literature/apex/install_original.py --release binary-2021 --directory "$HOME/tools/apex-2021"
```

Keep `apex.source.properties` beside the source-built executable. The adapter checks its source commit, source archive checksum and executable checksum. The installation also records build dependencies and the original copyright notice. The Ubuntu qualification used GCC 13.3.0, Eigen 3.4.0, HTSlib 1.19 and Rmath 4.6.2. The local compiler and libraries can change the source-built executable's digest.

## Run a two-cohort analysis

Use a coordinate-sorted, indexed genotype VCF/BCF, indexed bgzip expression BED and optional tab-delimited APEX covariate matrix. Expression and genotype sample IDs must correspond. The cohort operation generates the adjusted covariance and cis summary statistics under a common output prefix. Its `GT` default uses genotype calls. `--field DS` selects upstream dosage input. The cohort example below uses measured expression and does not request a rank transformation.

```sh
for study in A B; do
  java -jar omicsmatic-0.4.1.jar apex-qtl cohort-original \
    --vcf "$study/geno.vcf.gz" --expression "$study/expression.bed.gz" \
    --covariates "$study/cov.tsv" --field GT --window 1000000 --out "scores-$study"
done
printf 'study\tprefix\nA\tscores-A/cohort\nB\tscores-B/cohort\n' > cohorts.tsv

java -jar omicsmatic-0.4.1.jar apex-qtl marginal-original \
  --cohorts cohorts.tsv --weight ivw1 --out marginal
java -jar omicsmatic-0.4.1.jar apex-qtl stepwise-original \
  --cohorts cohorts.tsv --pvalue 1e-5 --rsq 0.7 --out conditional
```

Each output directory must be new. `store-original` accepts the genotype and covariate inputs alone. `cis-original` accepts the same inputs as `cohort-original` and produces the cis scores plus the long association table. An original marginal or conditional operation requires the cis gene table, cis score table, covariance index, covariance binary and matching tabix indexes. Preserve the optional cis long tables for a highest-position variant check.

`marginal-original` writes `meta.cis_meta.svar.tsv` with allele, gene, studies, beta, standard error and p-value. `ivw0` weights each cohort by the null residual variance. `ivw1` uses the fitted single-variant residual variance. `stepwise-original` writes `meta.cis_meta.stepwise.tsv` with signal order, joint effects, and original marginal, stepwise, joint and signal p-values. Default conditional selection uses the homogeneous model, IVW-0 and raw entry p-values. The original optional `--acat-threshold` switches entry to the upstream gene-level ACAT threshold. `--backward` uses the requested p-value for backward removal. The published P212 paper does not establish which tie rule or runtime commit produced its result.

## What the checks found

We evaluated publicly available GEUVADIS lymphoblastoid expression and genotypes in two disjoint donor sets of 223 and 222, each with 26 numeric covariates and an intercept. The benchmark covered 468 chromosome 18 variants and eight genes. For each original release, the packaged operations matched all 29 independently generated scientific products byte for byte, including the adjusted covariance binaries, CSI indexes, cis score tables and complete marginal and conditional outputs. Both releases produced 797 original cis rows per cohort. Both marginal weights produced 789 shared variant–gene estimates per release. In each of eight genes the meta table omitted its highest-position tested cis variant, despite both cohorts supplying that row. Preserve and inspect the `WARNINGS.md` file when interpreting absences. On the comparable 789 rows, the separate individual-level R analysis found maximum absolute differences below 8.5 × 10⁻⁵ for beta and 2.0 × 10⁻⁵ for standard error. [Input provenance](GEUVADIS-INPUTS.json) · [2021 independent GEUVADIS comparison](GEUVADIS-ORIGINAL-2021.json) · [2023 independent GEUVADIS comparison](GEUVADIS-ORIGINAL-2023.json)

At P = 10⁻⁵, both originals reported 13 threshold-supported signals across eight genes. Within each release, enabling backward selection preserved all 13 final rows. Twelve of the ordered lead IDs agreed between versions. The first SPIRE1 lead was `18:12610946:G:T` in 2021 and `18:12580513:G:A` in 2023. Both variants had identical ALT counts at every observed genotype across all 445 donors, with zero missing calls. Both printed beta 0.629484 and SE 0.108164. Both selected `18:12548715:T:C` second. All returned lead IDs occurred in their release's marginal table. At a stringent threshold of 10⁻¹⁰⁰, each original still returned its first lead for every gene. Every one of these eight `pval_stepwise` values exceeded the requested threshold. A returned first lead alone does not establish threshold support. The adapter preserves all original rows and warns when this occurs. [2021 packaged qualification](ORIGINAL-2021-QUALIFICATION.json) · [2023 packaged qualification](ORIGINAL-2023-QUALIFICATION.json)

The 2023 author's covariance-sign regression example yielded five signals. The dedicated backward-selection fixture retained nine signals after backward removal, versus ten under forward selection. Both frozen reference tables in the pinned source matched the backward runs byte for byte, including the original printed extremely small p-values. [Author regression definitions](https://github.com/lin-lab/apex/blob/c8ff6b38b202919c34df41bc94809e96fee857ff/tests/test_meta.cpp) · [Upstream fixture qualification](ORIGINAL-FIXTURES.json)

In the 2023 build, a VCF dosage field containing the measured integer ALT counts produced the same 797 cohort-A cis rows as the original GT field, byte for byte. Rank-normalizing both expression and residuals in the 1–1,000,000 bp region yielded 212 association rows for two genes. Capping selection at one signal yielded eight rows, and gene-level ACAT entry yielded 12. These checks use the GEUVADIS data and explicitly specified settings. [Original options qualification](ORIGINAL-OPTIONS.json)

## Reproduce the comparisons

Restore the five GEUVADIS inputs and the published hg38 P212 lead table. Supply the latter as `P212-leads.txt`. Regenerate the two partitions with `tools/literature/apex/geuvadis_inputs.py`. [Benchmark workflow](GEUVADIS.md) · [GEUVADIS object generations](../predictdb/REFERENCE-GCS.json) · [P212 object generations](STUDY-REFERENCES.json) · [Prepared input checksums](GEUVADIS-INPUTS.json)

Set `INPUTS` to the directory containing `A` and `B`. Set `JAR` to a built OmicsMatic JAR, `JAR_SHA256` to its verified SHA-256 and `APEX_BIN` to an installed runtime. Use the matching release name for each installation. The verifier runs the original directly first, then the packaged operations, and compares the cohort score, covariance, index and association outputs. Recorded data are aggregate comparisons.

```sh
python3 -B tools/literature/apex/original_geuvadis.py direct \
  --release source-2023 --apex "$APEX_BIN" --inputs "$INPUTS" --work run-2023
python3 -B tools/literature/apex/original_geuvadis.py verify \
  --release source-2023 --apex "$APEX_BIN" --inputs "$INPUTS" --work run-2023 \
  --jar "$JAR" --jar-sha256 "$JAR_SHA256" --receipt qualification-2023.json
python3 -B tools/literature/apex/original_fixtures.py \
  --apex "$APEX_BIN" --jar "$JAR" --jar-sha256 "$JAR_SHA256" \
  --work authors-fixtures --receipt authors-fixtures.json
```

**SKIP3** means a runtime, input or index is unavailable. Read the output's `WARNINGS.md`, supply the private executable and its source receipt if applicable, restore the original files and tabix indexes, and rerun to a new directory. A pinned package or dependency download can fail under local policy. Keep that analysis skipped and give the installer diagnostic to the host administrator. **FAIL2** means that input validation, execution or result validation failed. Inspect `WARNINGS.md` and any retained diagnostic for the offending file, invalid parameter, missing product or upstream error. For a scientific warning with successful execution, the original tables and logs remain in the output directory. Review terminal omissions and threshold-exceeding first signals before using the results.
