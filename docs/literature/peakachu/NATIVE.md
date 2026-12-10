# Peakachu chromosome scoring

The Java command scores cis contacts in one human chromosome using a pretrained binary random forest. It implements the chromosome scorer in Peakachu 2.3. Pool the resulting per-pixel probabilities with `pool` or `pool-original` to obtain representative loops. P003 selected cutoffs by assay and also trained chromosome-held-out models. Its deposit contains resulting loop sets; its precise forests, per-pixel probabilities and individual transferred-model thresholds were unavailable. [P003 Methods](https://doi.org/10.1038/s41586-025-09890-3) · [Peakachu 2.3](https://pypi.org/project/peakachu/2.3/) · [Original scorer](https://github.com/tariks/peakachu/blob/07de9a15a40b3b78bc496d01ed389ac7f6749552/peakachu/scoreUtils.py)

## Score a chromosome

In the source model's Python environment, export a trusted joblib file once. The exporter checks the supplied SHA-256 before loading the pickle. Pickle loading can execute Python code. Obtain its expected digest from the authenticated model source or from your own training record. Java reads the resulting plain or gzip-compressed tree table directly.

```sh
python tools/literature/peakachu/export_forest.py \
  --model high-confidence.2billion.10kb.w6.pkl \
  --trusted-model-sha256 e4872336b6be101bf736c0f7f8ca5f074ed86e8eeae15a49af3059dfdd17e3d7 \
  --out hic-10kb.forest.tsv.gz

java -jar omicsmatic-0.4.1.jar peakachu score-chromosome \
  --map contacts.mcool::/resolutions/10000 --chromosome chr21 \
  --forest hic-10kb.forest.tsv.gz --resolution 10000 --weight weight \
  --lower 6 --upper 300 --minimum-prob 0.5 --out chromosome-scores

java -jar omicsmatic-0.4.1.jar peakachu pool \
  --scores chromosome-scores/scores.bedpe --resolution 10000 \
  --threshold 0.9 --out pooled-loops
```

Choose a forest trained for the assay, resolution, sequencing depth and normalization. The tree table records the feature dimension, split structure and class weights. Keep its training metadata and source digest with it. Use `--weight raw` for unbalanced counts or a named positive multiplicative column for balancing. NaN weights mask bins. The Java reader supports symmetric-upper fixed-bin Cooler v2/v3 and selected MCOOL groups. For a .hic input, first obtain or convert to a fixed-bin symmetric-upper Cooler at the required resolution and confirm the balancing weights. The original adapter also requires a Cooler input. [Original command formats](ORIGINAL.md)

The two public reference forests used in validation are also available as verified private project GCS objects. Retrieve the exact generation for the desired 10-kb Hi-C or 5-kb H3K4me3 PLAC-seq forest and verify the listed SHA-256. These portable references can be read directly by Java. [Portable reference and restore commands](PORTABLE-REFERENCES.json)

## From contacts to scores

1. Calculate a mean at each separation with more than ten valid bin pairs. Zero pixels contribute to its denominator. Fit positive means by decreasing isotonic regression with equal weight per separation. Interpolate through unobserved distances and extend the endpoints.
2. Screen raw counts using the strict Poisson survival probability `P(X > observed) < 0.01`. Divide balanced expectations by the two bins' multiplicative weights for this test. Distance bounds are inclusive and further constrained by window radius and chromosome length.
3. Require an intact odd square window, at least 10% nonzero pixels, a positive upper-left quadrant mean and a center-to-quadrant ratio above 0.1. Reproduce the source's diagonal-band trim and divide each pixel by its distance expectation. Smooth on both axes with a reflected Gaussian (sigma 1 bin, radius 4), then scale the image to [0,1]. A constant or nonfinite scaled window yields an actionable failure.
4. Flatten each window in row-major order. Cast features to float32 before comparing them with each tree's double-precision thresholds. Average the reached leaves' positive-class proportions. Retain probabilities strictly greater than the requested minimum. Peakachu 2.3 skips a batch containing only one eligible window. The Java manifest and warnings record each such batch.

`scores.bedpe` contains eight unheaded fields in genomic row/column order: chromosome, start, end, partner chromosome, partner start, partner end, forest probability and the selected matrix's center signal. The eighth field is balanced when weights were used. Coordinates are zero-based, half-open, full-resolution bins. `distance-expected.tsv` records the fitted background. The manifest records input digests, weighting, resolution, candidates, eligible windows and the number of retained pixels. An empty score file is accompanied by a warning. Missing inputs produce SKIP3; invalid inputs and unsupported conventions produce FAIL2.

Across three measured GM12878 chromosome maps, the Java and original scorers screened the same 250,029 candidates. All 42,938 retained pixels agreed in genomic order, probability and central contact signal. The 634 fitted background values differed by at most 5.21 × 10⁻¹⁷. This comparison includes raw and balanced contacts and a chromosome with more than 100,000 candidates. [Numerical comparison and recovery data](NATIVE-COMPARISON.json)

P003's separate downstream cross-platform merge is available through `peakachu study-union`. The original program's training, scoring, depth and pooling commands are listed in `peakachu --help`. [Original framework paper](https://doi.org/10.1038/s41467-020-17239-9) · [Portable forest exporter](../../../tools/literature/peakachu/export_forest.py)
