# Original SME sparse marginal epistasis test

P242 deposited the R package `sme` 0.0.1 inside the v0.0.2 supplementary release. `sme fit-original` runs its exported `sme::sme` routine. The optional `--version 0.0.3` runs the later CRAN package `smer::sme`. Both source packages carry the MIT license. The study-era source bundles HighFive 2.8.0 under the Boost Software License. [P242](https://doi.org/10.1016/j.ajhg.2025.07.004) · [Study archive](https://doi.org/10.5281/zenodo.15733563) · [Current package](https://cran.r-project.org/package=smer)

## Private installation

Set `R_LIBS` to a library containing `mvMAPIT` and any other private dependencies. The original R package imports it. The previous comparator's pinned installer can prepare mvMAPIT 2.0.3. SME additionally requires a C++ compiler, GNU make, BLAS/LAPACK, HDF5 and its R/Bioconductor dependencies. The historical source declares R ≥4.4 and the CRAN source declares R ≥4.3. Qualification used R 4.6.2 on Linux. Choose an empty destination name inside an existing writable directory.

```sh
Rscript --vanilla tools/literature/mvmapit/runtime_install.R ./mvmapit-203 2.0.3
export R_LIBS="$PWD/mvmapit-203"
Rscript --vanilla tools/literature/sme/runtime_install.R ./sme-001 0.0.1
```

Supply an optional final source-directory argument to install from local verified archives. The manifest identifies the original Zenodo ZIP member, the existing MAPIT archive, and the additional publicly available sources at exact GCS generations. Source archives may also be restored using their published upstream URLs and SHA-256 hashes. Offline setup requires compatible dependencies on the R library path. A user-supplied matching R package can be selected with `--r-library` or `SME_R_LIBRARY`. Use `--rscript` or `SME_RSCRIPT` to select the R interpreter. [Source restoration manifest](ORIGINAL-REFERENCES.json)

## Fit one quantitative trait

```sh
java -jar omicsmatic.jar sme fit-original \
    --bfile /data/study --phenotypes /data/traits.txt --trait height \
    --mask /data/partners.h5 --variants /data/focal-ids.txt \
    --blocks 10 --random-vectors 10 --threads 1 --chunk-size 3 --seed 123 \
    --version 0.0.1 --r-library ./sme-001 --out height-fit
```

The PLINK 1 BED must be SNP-major and match its BIM and FAM. Give the common prefix to `--bfile`. The original Mailman block formula requires at least 27 samples. Use two or more jackknife blocks, up to the number of background variants. Filter fixed or poorly measured markers before interpreting fitted variance components.

The phenotype file begins with `FID IID`, followed by one or more quantitative columns. Use `--trait` when multiple are available. The adapter matches FID/IID and supplies rows in FAM order. The original reader uses row order and its first phenotype column. Values of `NA` and −9 are missing to the package. An observed zero remains zero when the original centers nonzero phenotype values. The original fit interface takes one phenotype, with no separate covariate matrix. Supply a previously adjusted phenotype if your analysis protocol calls for one.

The deposited P242 test fixture has distinct FIDs, repeated FAM IIDs of 1, and a phenotype table with matching FIDs written as `1.0`, `2.0` and so on. For this verified case specify `--sample-key fid`. The adapter requires unique FIDs, first attempts a literal match, and then recognizes an integer written with a trailing decimal zero. It records the number of such matches. Repeated FIDs require an exact FID/IID join.

The optional focal list contains one BIM ID per line. Tested rows follow BIM order and use the full background of variants. The unchanged R routine uses random Gaussian trace probes and jackknife uncertainty estimates. The default seed of −1 takes the time from the upstream C++ runtime. A nonnegative explicit seed makes source comparisons reproducible. Record seed, probe count, jackknife blocks, thread count and chunk size with each fit.

## HDF5 masks and estimates

A supplied mask can contain `gxg/<j>` partner inclusions, `ld/<j>` exclusions, or both. Each dataset is a one-dimensional integer vector. Both its name `j` and partner entries are zero-based BIM row indices. The focal list uses text IDs. For every selected focal row, each present group must contain its corresponding dataset. `--gxg-group` and `--ld-group` select alternative group names. The original code ignores out-of-range partners. The wrapper reports that count. Its HDF5 normalization divisor is computed before clearing the focal bit. The no-mask route uses the full background minus the focal SNP.

- `results.tsv` contains original focal ID, one-based index, chromosome, position, one-sided upper-tail p-value, interaction PVE, variance component and standard error. Negative unconstrained method-of-moments estimates are retained.
- `components.tsv` contains VC, SE, PVE and p-value for the GRM, GxG and error components. `mask-counts.tsv` reports usable partners, the original divisor and ignored entries whenever a mask is supplied.
- `manifest.yaml` identifies source version, input hashes, selected trait and analysis settings. `runtime.tsv` identifies the actual R installation. Consult `WARNINGS.md`, `analysis-status.json` and `original.log` for missing software and numerical issues.

**SKIP3** identifies an unavailable Rscript, matching R package or compiled dependency. Restore the indicated prerequisite and retry in a new output directory. **FAIL2** identifies invalid data, a missing focal HDF5 dataset, an unsuccessful model fit or a timeout. Check the BIM order, mask indexing and sample IDs. A completed result with zero standard error or a nonfinite estimate requires review of marker variation, partner coverage and jackknife blocks.

The package controls use the study's public 200-sample alternate PLINK fixture, a separately generated quantitative phenotype, and a seven-locus mask on the authors' 200×100 test panel. They test source compatibility and numerical behavior. The study's population-level estimates and access limits are separate. [Original oracle](../../../tools/literature/sme/runtime_reference.R) · [Comparison driver](../../../tools/literature/sme/runtime_qualify.py)

Across eight controls in each released package, direct and packaged calls produced identical values in all four focal fields and all four fields for each of the three variance components. Each release contributed 43 finite focal p-values and six deliberately undefined no-partner results. The same six-locus unmasked control gave rs1 p = 0.766103 with seed 123 and p = 0.755940 with seed 124. Changing only chunk size preserved the seeded estimates. On the seven-focal author panel, the independently authored mask and the Java-generated mask gave the same final estimates, with 55 to 60 usable partners per locus. [Original comparison receipt](ORIGINAL-QUALIFICATION.json) · [Independent installer replay](ORIGINAL-INSTALLER.json)
