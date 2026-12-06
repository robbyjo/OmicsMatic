# Original DeepRiPe scoring of observed human variants

`deepripe predict-original` runs the authors’ released Keras HDF5 models on fixed public human variant panels. For each permitted observation it outputs the original reference-context and alternate-context binding probabilities and their signed difference, alternate minus reference. The software model predicts RBP binding propensity in its assay context. The paper comparisons use probabilities and preserve their reported precision. [Original DeepRiPe source](https://github.com/ohlerlab/DeepRiPe/tree/278402c27f74f57bdc82c4b57d8e6d49ede647e1) · [Ghanbari and Ohler, *Genome Research*](https://doi.org/10.1101/gr.247494.118)

## Run a panel

```sh
java -jar omicsmatic.jar deepripe predict-original --panel original-mbnl1 \
  --runtime-dir "$DEEPRIPE" --out mbnl1-result

java -jar omicsmatic.jar deepripe predict-original --panel p238 \
  --runtime-dir "$DEEPRIPE" --out published-splicing-variants
```

A new output directory receives `predictions.tsv`, the runtime log, analysis status and original result manifest. Each row reports the published source ID, assembly, chromosome, one-based position, strand, both reported alleles, forward reference base, model, RBP, two probabilities and signed difference. The original Keras computations use float32. Filtering to a selection file can slightly change numerical rounding with batch layout.

With `--ids selected.tsv`, provide one column headed `id` and one complete source ID per line. The `original-mbnl1` panel accepts COSN20570016, COSN6770341, COSN28578284 and COSN5605138. The P238 IDs are the source cohort followed by `|` and the exact published exon/variant identifier. The public release manifest lists the admitted IDs and their original reference windows. A mismatched identifier, duplicated selector or unsupported panel produces exit 2. A missing runtime, changed HDF5, missing panel selection file or unavailable dependency produces exit 3. [Qualified negative controls](ORIGINAL-DIAGNOSTICS.json)

## Original notebook and published study controls

The original variant notebook uses a 150-base strand-oriented genomic sequence and a 250-by-4 region tensor filled with 0.25. We ran the actual source encoding, pybedtools extraction and two-input Keras prediction functions on its four reported human MBNL1 observations. We recovered all four saved effects to their published decimal precision. The largest difference from the printed value was 3.30 × 10⁻⁹. [Original scored-variant notebook](https://github.com/ohlerlab/DeepRiPe/blob/278402c27f74f57bdc82c4b57d8e6d49ede647e1/Notebooks/score_variants.ipynb) · [Full numerical comparison](ORIGINAL-COMPARISON.json)

The P238 implementation uses a 200-base hg19 sequence and the same 0.25 region encoding for each of ten eCLIP models. Its original worksheet contains 438 cohort/exon/variant observations with 142 model channels apiece. The source procedure passes the reference window in transcript orientation to the model, then inserts the reported second allele literally into that oriented window. On the plus strand the substitution is at zero-based index 99 and on the minus strand at index 100. Source labels and the actual forward genomic allele both matter when interpreting its two scores. [P238 study and Table S3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339621/) · [Original study comparison](ORIGINAL-COMPARISON.json)

| P238 group | Source observations | Model/RBP pairs | Independent comparison |
| --- | ---: | ---: | --- |
| Observed genomic alternate | 174 | 24,708 | All 49,416 packaged probabilities agreed with the published worksheet within 4.18 × 10⁻⁷ |
| Unchanged reference input | 83 | 11,786 | All 23,572 probabilities from a separate direct source control agreed within 5.24 × 10⁻⁷; the largest calculated float32 difference for the same input was 3.73 × 10⁻⁹ |
| Literal minus-strand insertion falls outside the published forward genomic allele pair | 181 | 25,702 | Historical worksheet values available in the separate released-table reader |

The executable P238 panel covers the 174 observed genomic changes. The authors’ distinct P154 study used sequence-only models during DeepRVAT annotation. Its release and public evidence are described in the study catalog. This original wrapper qualifies the original two-input MBNL1 and eCLIP models. [P154 study](https://doi.org/10.1038/s41588-024-01919-z)

## Restore the CPU runtime

On Linux x86-64 use a host Python 3.11 or later with micromamba. Supply the 17 original files from the reference manifest if restoring from GCS, preserving their relative source paths. Omitting `--refs` retrieves the exact pinned files directly from the original repository. The installer validates complete package archives and HDF5 weights before use. The model license is GPL-3.0. The 11 weight files contain the authors’ released parameters. [Original license](https://github.com/ohlerlab/DeepRiPe/blob/278402c27f74f57bdc82c4b57d8e6d49ede647e1/LICENSE) · [Restore commands and generation readbacks](ORIGINAL-REFERENCES.json)

```sh
python3 tools/literature/deepripe/original_install.py \
  --prefix "$DEEPRIPE" --cache /path/to/temporary-cache \
  --micromamba /path/to/micromamba --refs /path/to/restored-public-source
```

The clean installation reproduced the source notebook panel byte-for-byte. It used Python 3.6.7, Keras 2.2.4, CPU TensorFlow 1.1.0, h5py 2.9.0 and NumPy 1.16.4. The PAR-CLIP HDF5 records Keras 2.1.1 as the serializer and the eCLIP models record Keras 2.2.4. A host Python launches this isolated historical environment. The package verifies model digests before passing any HDF5 file to Keras. [Exact runtime, dependency versions and content hashes](ORIGINAL-RUNTIME.json)
