# AllelicSeries original package qualification

Two original R distributions run the COAST genotype test, the COAST-SS summary test and the conversion from genotypes to summary statistics. P204 reports AllelicSeries “1.1.2.” The historical CRAN source 0.1.1.2 is a candidate for that version. The other qualified release is CRAN 0.1.1.5. The study did not supply a binary or a source hash that establishes which build produced its published results. The separate P204 analysis documents the accessible study data. [P204](https://doi.org/10.1016/j.ajhg.2025.09.012) · [Original commands and outputs](ADAPTER.md)

| CRAN source | Matched author repository commit | Matched CRAN mirror commit | Original tests |
| --- | --- | --- | --- |
| 0.1.1.2, November 2024 | `22d98b7fa1d5acd18b1f8eafa85566390ba26b76` | `5f928beb03ec1a17a29a3620904df43bf094f868` | 135 assertions in 35 cases |
| 0.1.1.5, April 2025 | `a30cb84609ed2761bef5bd5709acc1f749ae6b3e` (tag `v1.1.5`) | `fe7d97435b9a1a8518237400da764750c7aa0f2c` | 152 assertions in 42 cases |

All 20 reusable reference generations (15,580,107 bytes) were read back in full and verified by SHA-256. Every file under the CRAN packages’ `R/` and `src/` directories matched the corresponding author commit (19 files per release). The tested libraries used R 4.6.2, RNOmni 1.0.1.2, SKAT 2.2.5 and CompQuadForm 1.4.4. AllelicSeries uses the BSD three-clause license. RNOmni uses GPL-3. The source test suites completed with all assertions passing, including original rank-deficient LD, annotation categories, inflation factors and individual-level tests. [Version and installed-library hashes](ORIGINAL-RUNTIME.json) · [Source tests](ORIGINAL-SOURCE-TESTS.json) · [Source and reference generations](ORIGINAL-REFERENCES.json)

## Source vignettes and measured-data comparison

| Input | Subjects and variants | Original calls checked |
| --- | --- | --- |
| First COAST-SS vignette simulation, seed 101 | 10,000 × 300, three annotation classes | Summary data, full COAST-SS, omitted LD and/or MAF, alternative class weights 1/4/9 |
| Second COAST-SS vignette simulation, seed 102 | 10,000 × 400, four classes | Summary data, full COAST-SS, omitted LD and/or MAF, weights 1/2/3/4 |
| First COAST genotype vignette simulation, seed 101 | 100 × 300, three classes | Direct genotype COAST, summary data and four COAST-SS settings |
| Sugiyama blood pressure backcross in R/qtl | 250 measured male mice × six markers | Direct genotype COAST, summary data, four COAST-SS settings and one run with changed annotation weights, genomic inflation factors, omnibus weights and regularization parameter |

The original CRAN HTML includes numerical results calculated when the vignettes were built. Each release reproduced all 90 printed numerical cells checked across five example outputs, including effect estimates, standard errors, annotation counts and component and omnibus P values. With the original three-class inputs, the full summary omnibus P was 4.80954 × 10⁻¹⁰. It was 5.55930 × 10⁻¹⁰ when both LD and MAF were omitted and 3.90507 × 10⁻¹¹ with weights 1/4/9. The four-class summary omnibus P was 1.71725 × 10⁻⁵. [COAST-SS vignette](https://cran.r-project.org/web/packages/AllelicSeries/vignettes/coast_ss.html) · [COAST genotype vignette](https://cran.r-project.org/web/packages/AllelicSeries/vignettes/coast.html) · [Independent oracle checks](ORIGINAL-ORACLES.json)

The original R/qtl dataset contains blood pressure in a backcross with selective genotyping. Selecting the first two most completely typed markers from each of chromosomes 1, 4 and 15 gives complete observations for all 250 mice. The benchmark codes the two backcross genotypes as 0 and 1 and groups the six microsatellites by chromosome to exercise the three-class interface. These are technical groups. They carry no implication about coding consequence or human lipid associations. An independent calculation from the measured inputs checked all six slopes, standard errors, two-sided normal P values and source-defined frequencies, all 36 Pearson LD values, and all nine allele/variant/carrier counts. The maximum slope difference was 2.47 × 10⁻¹³. The original genotype and summary omnibus P values were 2.96674 × 10⁻¹¹ and 1.19512 × 10⁻¹⁰. [Original dataset documentation](https://github.com/kbroman/qtl/blob/2eebe0e3a1a8d86cc2e45f956e136e0a92c4a673/man/hyper.Rd) · [Mouse Phenome Database](https://phenome.jax.org/projects/Sugiyama2) · [Original benchmark inputs and selection](../../../tools/literature/allelicseries/original_benchmarks.R)

**Warnings that affect interpretation.** In each release, eight summary calls warned about assuming independent variants after LD was omitted. Two calls on the 100-subject/300-variant data warned that small or negative eigenvalues triggered diagonal regularization. The customized mouse run warned that the source resets any inflation factor below one to one. The original probability tables and warning text are preserved. Supply matched-allele LD and MAF when available, review regularization and population compatibility and inspect `WARNINGS.md` before interpreting an omnibus test. [Recorded warning counts](ORIGINAL-ORACLES.json)

## Reproducing the comparisons

Use separate R libraries for the two releases. The original packages require a C++ compiler and their R dependencies, including Rcpp, RcppArmadillo, SKAT, CompQuadForm, glue and RNOmni. Testing also uses testthat, withr and jsonlite. The Python scripts use Python 3.11 or newer and requests. The permanent source inputs and benchmark summaries have generation-specific restoration commands in the reference receipt. For each file, create the relative parent directory, execute the recorded `restore` command and check its SHA-256 and byte count. The historical and newer releases assign different default variant labels in some simulations. Use the matching release’s input and LD tables together. The measured sample input tables have identical bytes in both releases. [Reference restore manifest](ORIGINAL-REFERENCES.json)

Run the following with fresh benchmark and packaged output directories. Set `TOOLS` to the directory containing the original scripts, `WORK` to an empty working directory, `ALLELICSERIES_HOME` to a path for the persistent R libraries and `JAR` to the built OmicsMatic JAR. The first command verifies/restores the original public inputs. The two source directories then contain the exact vignettes, renderings and tests used for comparison.

```sh
python3 "$TOOLS/original_references.py" --root "$WORK" --out "$WORK/source-files.json"
python3 "$TOOLS/original_install.py" --refs "$WORK/refs" \
    --prefix "$ALLELICSERIES_HOME" --out "$WORK/runtime.json"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for version in 0.1.1.2 0.1.1.5
do
    mkdir -p "$WORK/src/$version"
    tar -xzf "$WORK/refs/AllelicSeries_$version.tar.gz" -C "$WORK/src/$version"
    export R_LIBS_USER="$ALLELICSERIES_HOME/$version/library"
    source_dir="$WORK/src/$version/AllelicSeries"
    Rscript --vanilla "$TOOLS/original_tests.R" "$source_dir/tests/testthat" "$WORK/test-$version.json"
    Rscript --vanilla "$TOOLS/original_benchmarks.R" "$source_dir" "$WORK/refs" "$WORK/bench/$version"
done
python3 "$TOOLS/original_audit.py" --root "$WORK" --out "$WORK/oracles.json" \
    --source-tests "$WORK/source-tests.json"
python3 "$TOOLS/original_compare.py" --root "$WORK/bench" --runtime "$ALLELICSERIES_HOME" \
    --jar "$JAR" --scratch "$WORK/packaged" --out "$WORK/comparison.json"
```

The packaged comparison checks 48 runs with direct source calculations from the same release. The 36 summary calls, eight summary-data conversions and four individual-level genotype calls produced 100 tables. All 690,740 numeric entries and 4,568 labels passed. The maximum absolute difference was 2.17 × 10⁻¹⁹. All 48 complete original R objects passed comparison, including attributes. Of these, 44 were identical by R’s strict comparison. The other four were summary-data conversions from the 10,000-subject vignette simulations and passed a 10⁻¹³ numerical tolerance with matching attributes. [Packaged comparison](ORIGINAL-COMPARISON.json) · [Verifier](../../../tools/literature/allelicseries/original_compare.py)
