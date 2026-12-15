# zCall array genotyping

Use `zcall calibrate` to estimate marker-specific X and Y intensity thresholds, then `zcall call` to revisit original no-calls. The native commands accept normalized intensities in a marker-major GenomeStudio report. Its first three tab-separated columns are `Name`, `Chr` and `Position`. Follow them with a `sample.GType`, `sample.X`, `sample.Y` triplet for each sample. Use AA, AB, BB and NC for calibration. [Authors’ implementation and input formats](https://github.com/jigold/zCall/tree/a911cb3c1ffdafc6c5f28e7227160556432f0687)

```sh
java -jar omicsmatic.jar zcall calibrate --report batch.tsv --z-grid 3,4,5,6,7,8,9,10 --out fit
java -jar omicsmatic.jar zcall call --report batch.tsv --thresholds fit/thresholds.tsv --out calls
```

Calibration chooses the candidate z with the highest common-site concordance, retaining the first value in a tie. For a fixed z, use `--z 7`. Weighted regression and a minimum signal intensity of 0.2 are the defaults. `fit/thresholds.tsv` contains SNP, Tx and Ty. Report calling writes A/B-coded TPED/TFAM, counts by marker, and the newly called genotypes.

To use a fitted Illumina whole-genome EGT model, export its stored parameters and supply that table to calibration. For a GTC input, supply its matching zCall-format CSV manifest with the original marker order and normalization identifiers. The optional intensity output contains original calls and normalized X/Y.

```sh
java -jar omicsmatic.jar gentrain clusters --egt model.egt --out model
java -jar omicsmatic.jar zcall calibrate --clusters model/clusters.tsv --z 7 --out fit-egt
java -jar omicsmatic.jar zcall call-gtc --gtc sample.gtc --manifest array.bpm.csv --thresholds fit-egt/thresholds.tsv --emit-intensities true --out calls-gtc
```

The optional `zcall original` adapter accepts a user-supplied Sanger zCall v0.4.5 source tree, matching PLINK tools and Python 2 runtime. Run `zcall original --help` for the required paths. [Upstream Sanger implementation](https://github.com/wtsi-npg/zCall/tree/3bba1bb640bf2505b1187f3d19a569414f02f3ec)

### Warnings and recovery

- **Unavailable threshold.** Inspect the marker’s common-homozygote sample count and intensity. A marker with both cutoffs recorded as NA retains its original no-calls.
- **SKIP3 (exit 3).** Restore the missing input or required upstream runtime identified in the status output, then retry in a new output directory.
- **FAIL2 (exit 2).** Check the named inconsistency, including marker identities, manifest order, normalization IDs, report columns or evidence for fitting the regressions. Use a new output directory on retry.

Each completed analysis writes a manifest and status file. A run with warnings also writes `WARNINGS.md`.
