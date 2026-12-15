# Reproducing the milopy numerical comparisons

These scripts construct a synthetic fixture. It has 256 cells, 16 independent sample labels, four double-precision coordinates per embedding and a 20-nearest-neighbor graph in each coordinate system. The comparison exercises default sampling, named-graph sampling, an overall condition fit, and a sample-restricted condition contrast with a numeric age covariate. Two isolated samples create neighborhoods with no observations after subsetting.

Install the two pinned Python environments and the R dependencies following the [milopy runtime guide](../../milopy-runtime.md). Set `MILO_OLD` and `MILO_NEW` to their respective Python executable paths and `JAR` to the packaged OmicsMatic JAR. Run these commands from this directory, using new output directories.

```sh
"$MILO_NEW" make_fixture.py synthetic
"$MILO_OLD" direct_milopy.py synthetic
"$MILO_NEW" direct_milopy.py synthetic
Rscript --vanilla compare_edger.R synthetic
"$MILO_OLD" compare_cli.py --data synthetic --edition 0.0.999 --python "$MILO_OLD" --jar "$JAR" --out result-old
"$MILO_NEW" compare_cli.py --data synthetic --edition 0.1.1 --python "$MILO_NEW" --jar "$JAR" --out result-new
```

`compare_cli.py` checks every membership, neighborhood center and radius, sample count, axis label, edgeR result and spatial FDR from those runs. The independent R script refits the neighborhood counts directly with edgeR and limma and checks all five edgeR columns. The overall model tests 59 neighborhoods in both versions. In the sample-restricted, named-graph analysis, 0.0.999 tests 25 of 28 neighborhoods and 0.1.1 tests 43 of 45. Both original implementations use the named graph, and they select different coordinate systems for refining its centers. Keep undefined entries for the neighborhoods with zero counts in the selected samples. The fixture was designed to expose that version difference and its consequences.
