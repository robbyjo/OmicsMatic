# Verify the human atlas commands

All checks use synthetic matrices or public human gene identifiers. They verify the computations in [the guide](../../omics-integration.md). They do not reproduce cohort results. The [comparison record](comparison.json) includes source hashes, package versions and maximum numerical differences.

## Cell and tissue checks

Use Python 3.11 or newer, Java 17 or newer and R with the packages in the version record. From this directory, set JAR, JAVA and RSCRIPT to absolute paths. Use a new scratch directory for each invocation and leave Python assertions enabled.

```sh
mkdir fixture
(cd fixture && "$RSCRIPT" --vanilla ../reference.R)
python verify-cells.py --java "$JAVA" --jar "$JAR" --rscript "$RSCRIPT" \
  --fixtures fixture --work check --receipt cells.json
```

The fixture has 73 cells, four phenotypes and 11 features. The seven type markers exclude the other four. A directed graph includes repeated hits, self-hits and cells without outgoing edges. R computes the phenotype means with scuttle and the degrees with S4Vectors. The verifier exercises both the trusted-RDS bridge and shuffled expression TSVs, matching by cell and marker IDs with an absolute tolerance of 1e-11. The selection check compares exact ordered barcodes. It checks the 16 volcano point statistics, categories and two-panel render, without requiring identical PDF bytes or font placement.

The installed scuttle version reports that its original aggregation entry point is deprecated. The direct reference uses that entry point for source fidelity. The R runtime also reported locale, package build and plotting deprecations. Keep these visible in the runtime logs.

## Original scIB and human annotation checks

Use an isolated Python 3.11 environment with scIB 1.1.4. Install the versions in the comparison record, plus numba 0.60.0, umap-learn 0.5.7, matplotlib 3.8.4 and seaborn 0.13.2. Install matching AnnotationDbi and org.Hs.eg.db packages in R. Put Java on PATH. Run the following from an empty directory with CHECKS pointing to this folder.

```sh
python "$CHECKS/scib-fixture.py"
"$RSCRIPT" --vanilla "$CHECKS/symbols.R"
python "$CHECKS/verify-bench.py" "$JAR" "$RSCRIPT" results
```

Direct scIB calls and CLI scores use the same paired H5AD files. The comparison checks all six values within 1e-7 plus rejection of reordered cells and a missing interpreter. The synthetic 120-feature matrix is smaller than the default variable gene target. A perfect overlap score on this fixture is a small-panel control. The annotation test compares six rows with an exact R lookup, including a repeated key, a version suffix and an absent ID. Both the live lookup and replay must agree.

## Other atlas operations

See [OptBinning checks](../optbinning/README.md), [scAutoQC checks](../scautoqc/README.md) and [BayesPrism comparisons](../bayesprism/comparison.json). Each is verified separately with its own dependency set.
