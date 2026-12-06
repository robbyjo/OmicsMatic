# pycisTopic for single-cell chromatin accessibility

Build the Java 21 application with `./gradlew executableJar` on Unix or `.\gradlew.bat executableJar` on Windows. The executable JAR is in `build/cli/`.

## From pseudobulk peaks to a fitted model

The consensus command takes a tab-separated manifest with the header `group` and `narrowpeak`, followed by one MACS narrowPeak file per group. Relative paths resolve beside the manifest. The chromosome sizes file has chromosome and length columns. Use the genome build and blacklist used for peak calling.

```sh
java -jar omicsmatic.jar pycistopic consensus \
  --peaks group-peaks.tsv --chromsizes hg38.chrom.sizes \
  --blacklist hg38-blacklist.v2.bed --half-width 250 \
  --python /path/to/python --out consensus-run
```

The original pycisTopic function extends MACS summits and selects groups of overlapping peaks. The command exports BED3 coordinates in `results/consensus.bed` and all returned annotation columns in `results/consensus.tsv`. The manifest records the submitted files and the result summary records the digest of each group's peak file. [Original API](https://pycistopic.readthedocs.io/en/latest/api.html) · [Original consensus comparison](ORIGINAL-CONSENSUS.json)

To fit topics, supply a sparse, coordinate-format Matrix Market file with peaks as rows and cells as columns. The region and cell files are headerless, with one entry per matrix row or column, in order. Regions can also be provided as BED3 or BED4. The command records which input regions survive filtering and preserves their original names. Gzip-compressed inputs are accepted.

```sh
java -jar omicsmatic.jar pycistopic fit \
  --matrix accessibility.mtx --regions regions.tsv --cells cells.tsv \
  --topics 12,18,24 --backend mallet --mallet /path/to/mallet \
  --python /path/to/python --iterations 500 --seed 555 --workers 1 --out models
```

Use `--backend lda` for upstream's Ray/lda sampler. Check `results/metrics.tsv` for all candidate models. Use `--select K` to record an explicit choice. Each K retains its cell and region topic weights under `results/models/K/`. Record the backend, iterations, seed and thread count along with the selected K. [Original fitting comparisons](ORIGINAL-FITTING.json)

## From topic weights to region or cell memberships

Both commands accept a tab-separated matrix of fitted probabilities with one feature ID per row and one column per named topic. The original study uses included region Otsu and cell Li thresholding. Adjust smoothing and the number of bins to match the analysis.

```sh
java -jar omicsmatic.jar pycistopic binarize \
  --matrix models/results/models/18/topic-region.tsv --target region \
  --method otsu --smooth true --nbins 100 --out region-topics

java -jar omicsmatic.jar pycistopic binarize \
  --matrix models/results/models/18/cell-topic.tsv --target cell \
  --method li --smooth true --nbins 100 --out cell-topics
```

The native Java command supports Otsu, Yen, Li and top-N selection. Specificity smoothing weights each feature by its distribution across topics. Each topic is rescaled to the unit interval for thresholding. The output `results/members.tsv` reports selected feature names and scores on the pre-rescaling scale. `results/thresholds.tsv` records the cutoff and membership count. Selection uses a strict greater-than comparison, so features tied at the cutoff can reduce the count returned by `ntop`. [Published region-specificity method](https://doi.org/10.1038/s41592-019-0367-1) · [Native comparisons](ORIGINAL-BINARIZATION.json)

`pycistopic binarize-upstream` runs the original Python API. It also supports AUCell and named manual thresholds. Use `--python /path/to/python` and inspect `--help` for the threshold-table format. [Upstream comparisons](ORIGINAL-UPSTREAM-BINARIZATION.json)

## Warnings and required actions

- **SKIP3** indicates that an input, executable, package or required runtime is unavailable. Supply the reported dependency and rerun in a fresh output directory. Native binarization requires only Java. The original commands use a private pycisTopic 2.0a0 environment. Its software agreement covers internal academic use. Check your permission before installation. [Runtime record](RUNTIME.json) · [VIB license](https://github.com/aertslab/pycisTopic/blob/dca4bb6bc03ae1fba651075334bb19324331e4e8/LICENSE.txt)
- **FAIL2** indicates invalid data, options, execution or results. Inspect the run's `WARNINGS.md` and diagnostic output. Check matrix orientation, label order, duplicate identifiers, coordinate build, and candidate topic counts. Preserve the input and use a new output path for a retry.
- For P008, the notebooks report group-specific pseudobulk peaks, MALLET model choices, and two tissue-specific analyses. The sampled donor composition determines the peaks and topics. For P094, the authors modeled accessibility in metacells and used cell-type annotation in downstream differential analysis. Record whether a new comparison uses the authors' original model, the same cell selection or a donor-specific reconstruction. [P008](https://doi.org/10.1038/s41586-025-09875-2) · [P094](https://doi.org/10.1038/s41588-026-02748-y)

The upstream software is provided by VIB. Its citation is Bravo González-Blas et al., *SCENIC+: single-cell multiomic inference of enhancers and gene regulatory networks*. [Publication](https://doi.org/10.1038/s41592-023-01938-4)

## Study evidence

P008's notebooks describe separate epithelial and mesenchymal accessibility analyses. They select 18 and 24 topics respectively and use Otsu on regions and Li on cells. The published instructions allow a donor-specific reconstruction from the study archive. Matching the original full-cohort model also requires its sampled cell identities or saved model. Detailed study-run records are retained on the authorized analysis host. [Study methods](STUDY-METHODS.md) · [Peak preparation and reference restoration](P008-PEAK-PREPARATION.md)

P094's public source describes 12 sample archives with raw multiome matrices and fragments. Reproducing its pycisTopic output requires the original metacell membership and topic probabilities or a documented reconstruction from the original donor data. Its separate Signac-linked enhancer table has a different provenance. [Published paper](https://doi.org/10.1038/s41588-026-02748-y) · [Study methods](STUDY-METHODS.md)
