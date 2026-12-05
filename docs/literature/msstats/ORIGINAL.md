# MSstats feature processing and contrasts

`msstats dda` calls the original MSstats 4.8.7 `dataProcess` and `groupComparison` functions with MSstatsConvert 1.10.5. Supply feature intensities, experimental conditions, biological subjects and individual acquisition runs. Use a consistent subject ID across all repeated measurements of the same individual. Choose the real biological unit before constructing contrasts. [MSstats package](https://bioconductor.org/packages/MSstats/) · [MSstats methods](https://doi.org/10.1021/acs.jproteome.2c00834)

The feature and contrast files use plain UTF-8 tab-separated text. The reader recognizes gzip-compressed inputs. Tabs delimit fields and line endings delimit observations. Quotation marks are literal characters. The feature header requires `ProteinName`, `PeptideSequence`, `PrecursorCharge`, `FragmentIon`, `ProductCharge`, `IsotopeLabelType`, `Condition`, `BioReplicate`, `Run` and `Intensity`. DDA inputs can use `NA` for unavailable fragment or charge values. A run belongs to one condition and biological subject. `Intensity` accepts finite nonnegative numbers and missing observations represented by an empty field, `NA` or `NaN`. The upstream functions retain responsibility for censored data and imputation.

The contrast header starts with `Label` followed by each condition once. Every row supplies one named contrast with finite coefficients of both signs summing to zero. For a liver-minus-cerebellum comparison, the weights for cerebellum and liver are −1 and +1. The default character condition mode matches ordinary TSV data. For historical R input stored as a factor, use `--condition-class factor` and list the contrast columns in the original factor level order. The worker saves the supplied representation in `results/run.json`.

```sh
java -jar omicsmatic.jar msstats dda \
  --features features.tsv.gz --contrasts contrasts.tsv \
  --normalization equalizeMedians --condition-class character \
  --rscript /usr/bin/Rscript --r-library "$MSSTATS_LIBRARY" --out analysis
```

The output preserves the original feature and protein-run tables, fitted model classes and formulas, and complete processed and fitted R objects. `comparisons.tsv` contains the upstream effect, SE, T, degrees of freedom, p-value, within-contrast Benjamini–Hochberg adjustment, issue code and available missingness fields. The two additional 95% limits use the original effect, SE and residual degrees of freedom. Select normalization according to the experimental design. The workflow supports `none`, `equalizeMedians` and `quantile`.

**Review `WARNINGS.md`, `results/models.tsv` and `results/comparisons.tsv` before interpreting findings.** A missing condition can give an infinite effect and an adjusted p-value of zero under the original routine. Inspect the original issue flag. An interpretable row requires finite effect, T and p-value, positive finite SE and residual degrees of freedom, and a clear issue flag. Review singular mixed models and convergence warnings against the experimental design and data. Use `results/fitted.rds` to examine individual fits. If all rows fail the interpretability check, the command records an unreportable fit and retains its diagnostics.

## Software standard

The distributed `DDARawData` contains six standard proteins, six mixtures and three technical injections per mixture. It has one biological replicate label. The independent comparison calls MSstats directly on the package’s original R objects, then compares the packaged feature data, protein runs, model QC, fitted model labels and all contrast fields. The benchmark covers all 15 pairwise contrasts per protein for each of the three normalization modes. The separate character-input control demonstrates how the original package encodes the intermediate `GROUP` field when a factor is serialized as text. [Released spike standard and concentration comparisons](SPIKEIN.md) · [Packaged software-standard comparison](SPIKEIN-PACKAGED.json)

## Reproducing a paired biological design

The MSstats methods paper identifies its mouse DDA example as a paired design with two conditions, six animals and two technical replicates per animal and tissue. The public MassIVE reanalysis supplies MaxQuant evidence, protein groups, a 24-run annotation, the authors’ analysis code, the recorded software environment, and published test and sample-quantification tables. Their script compares liver with cerebellum and records 3,131 proteins after conversion. Their deposited log identifies MSstats 3.18.4. This project uses MSstats 4.8.7 and its supported censoring defaults. The older script’s `cutoffCensored="minFeature"` setting does not appear in the 4.8.7 function interface. [Original data and reanalysis](https://massive.ucsd.edu/ProteoSAFe/reanalysis.jsp?task=975d3ca87d174ba69cda904a2f0c012e) · [Verified public source files](MOUSE-REFERENCES-GCS.json)

The reproducibility program runs the complete paired design and a prespecified independent-subject software control. The latter preserves each animal’s original identity and selects injection 1 from cerebellum for the first three sorted animals and liver for the last three. This changes the experimental comparison. Interpret the paper using the complete paired design. The optional private reports compare the full feature, run, contrast and missingness outputs, and compare the newer fit with both historical result tables. Retain biological results in the approved private results directory.

```sh
mkdir -p paired-work
python tools/literature/msstats/mouse_references.py paired-work/originals
python tools/literature/msstats/qualify_original.py paired-work omicsmatic.jar \
  /usr/bin/Rscript "$MSSTATS_LIBRARY"
```

For the shipped six-protein standard alone, create a fresh working directory and call `qualify_original.py` with `--spike-only`. For the separate P032 human T-cell study, the repository records the available interaction results and the inputs still needed to reproduce its artMS analysis. [P032 source audit](P032.md)
