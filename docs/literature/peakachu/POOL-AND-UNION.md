# Peakachu pooling and the 4D Nucleome loop union

## Pool scored pixels

```sh
java -jar omicsmatic-0.4.1.jar peakachu pool \
  --scores scores.bedpe --resolution 10000 --threshold 0.9 --out pooled
```

Supply zero-based, half-open cis BEDPE intervals, followed by the Peakachu probability and the observed central contact signal. Use the scoring map’s bin size and weighting. The scoring command retains probabilities strictly above its minimum. Pooling retains probabilities equal to or above its threshold. For duplicate passing pixels the last passing record supplies its score and signal. The upstream algorithm finds anchor regions from the passing pixels and selects representatives using their contact signals. A chromosome with at most one first-pass seed returns no loops. Each emitted row of `pooled/loops.bedpe` has the same eight fields as the input. [Scoring and input conventions](NATIVE.md)

All eight fields and row order agreed with Peakachu 2.3 for **12,200 pooled calls across 21 runs**. Fifteen runs used human H1 or HFFc6 chromosome 21 on five measured maps at thresholds 0.80, 0.90 and 0.95. Six used raw or balanced GM12878 scores at 0.85, 0.90 and 0.95. An additional comparison of 11,286 generated input rows across 60 chromosomes with ties, plateaus and duplicate pixels produced 1,325 identical loops. These cutoffs test agreement between implementations. The paper selected cutoffs by assay. [Comparison results](NATIVE-POOL.json) · [Verification program](../../../tools/literature/peakachu/qualify_native_pool.py) · [Published methods](https://doi.org/10.1038/s41586-025-09890-3)

## Rebuild the published cross-platform union

```sh
java -jar omicsmatic-0.4.1.jar peakachu study-union \
  --manifest sources.tsv --out union-result
```

The manifest begins with two tab-separated fields, `platform` and `bedpe`. Give one component file per row, use a common genome assembly and keep the authors’ file order. Relative paths resolve beside the manifest. The first eligible call supplies representative coordinates. For a matching call from another file, each anchor midpoint must be within one fifth of the representative’s genomic separation, capped at 15,000 bp. The seventh output field lists the supporting platforms. The operation takes completed loop calls from several callers. [Original analysis files and source order](https://doi.org/10.5281/zenodo.17456776)

| Cell line | Input files | Published and Java union | Union after omitting the 5-kb Peakachu PLAC-seq file |
| --- | ---: | ---: | ---: |
| H1 | 19 | 141,365 | 131,744 |
| HFFc6 | 19 | 146,140 | 135,068 |

Both Java files were byte-identical to a fresh run of the authors’ Python union procedure. Comparison with independently released 4DN calls matched all coordinates, platform labels and record multiplicities. Removing the single named PLAC-seq component also changes which earlier or later call represents a cluster. The table measures that one input’s effect on this ordered merge. [Full comparison and input generations](STUDY-UNION.json) · [Released calls](https://doi.org/10.5281/zenodo.17451616)

**Warnings and required actions.** Review `WARNINGS.md` when a pool or union is empty. Check the map resolution and thresholds, and ensure both anchor chromosomes and coordinates use the same assembly. Supply missing files for SKIP3. Correct invalid fields or unsupported inputs for FAIL2 and rerun in a fresh output directory. To recover the study inputs, use the recorded `gs://` URI and generation with `gcloud storage cp 'gs://bucket/object#GENERATION' DESTINATION`, then verify the listed size and SHA-256. The 41 reference objects total 50,542,095 bytes. [Reference restore manifest](../maps/STUDY-REFERENCES.json)
