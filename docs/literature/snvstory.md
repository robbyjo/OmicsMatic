# SNVstory for human germline exomes

[R006](https://doi.org/10.1038/s41588-024-01929-x) reported the leading model labels from three continental classifiers together and used a gnomAD threshold in the study. `snvstory predict` implements the underlying inference in Java, including the seven regional classifiers. It uses the [released SNVstory code](https://github.com/nch-igm/snvstory/tree/10cbd69b4a316f5d964533ae5bdcc80b13c84759) as its reference. The paper does not pin that revision. See the [method paper](https://doi.org/10.1186/s12859-024-05703-y) for how the models were trained.

**Interpretation.** These are probabilities for the model’s reference-population labels. A score of 0.40 does not establish a 40% ancestry fraction. Treat the labels as research outputs. Never use them to assign race, determine patient eligibility or make clinical decisions. The command keeps the model scores separate and leaves cohort selection to the approved research protocol.

## Run locally

Use the JAR with a prepared single- or multi-sample germline VCF, optionally gzip compressed. Use number-only chromosomes for build 37 and `chr` prefixes for build 38, matching the source files. Select one sample with `--sample` or leave it off for all samples. Supply one VCF with a single #CHROM header and keep it unchanged during scoring. A second header or a change to the selected sample columns stops the run. Plan memory for the number of samples. The scorer streams one support vector at a time and retains the genotype matrices for each distinct feature order.

| Model option | Included classifiers |
| --- | --- |
| `continental` | gnomAD, 1000 Genomes and Simons Genome Diversity Project (SGDP) |
| `gnomad` | gnomAD continental, European and East Asian |
| `all` | All three continental classifiers, the two regional gnomAD classifiers and five regional 1000 Genomes classifiers |

```sh
java -jar omicsmatic.jar snvstory references --build 37 --models continental --out reference-list
java -jar omicsmatic.jar snvstory predict --input cohort.vcf.gz --build 37 --models continental --resources /data/resource_dir --out scored
```

The first command writes the required paths, byte sizes, SHA-256 fingerprints and original URLs to `references.tsv`. Supply the upstream `resource_dir` with those relative paths. The full set of SVM models alone is about 8.72 GB. The [resource manifest](snvstory/resources.json) includes all model inputs, both genome-build directions and three families’ original feature dictionaries for verification. Reference files are separate from the code.

If you do not have a local reference directory, the optional [streaming helper](snvstory/stream.py) uses Python’s standard library to read the public model bytes into Java. It downloads the selected files on each run. It sends no sample data to the model host and saves no reference payload. The Java process reads the VCF locally. Use an approved storage location for persistent reference bundles.

```sh
python docs/literature/snvstory/stream.py --jar omicsmatic.jar --input cohort.vcf.gz --build 38 --models gnomad --sample SAMPLE --out scored
```

For an existing approved storage pipeline, pass `--resources -` and concatenate the binary files in the exact order shown by the matching `references.tsv`. End the stream after the last byte. A checksum or length mismatch stops publication of all scores.

## Scoring and warnings

- `calls.tsv` contains the highest raw score and label per sample and model, feature count, distinct matched loci and nonzero entries. Ties follow the first class in the published order. `probabilities.tsv` includes all raw scores and the separate regional scores weighted by their corresponding continental probabilities. `references.tsv` preserves the exact inputs.
- The Java implementation uses the original feature order, build-conversion dictionaries and exact chromosome, position, reference and alternate keys. No other normalization occurs. Unmapped keys retain their original spelling. At matching loci put GT first in FORMAT. Use diploid, single-digit allele indices. Homozygous reference and fully missing calls map to zero. Unequal allele codes, including a partially missing call, map to one. Other equal allele codes map to two. Later duplicate loci replace earlier ones. Unmatched loci remain zero. Inspect the warnings and the nonzero counts before interpretation.
- For gnomAD, zero values are absent in the sparse matrix, so a tree takes its missing branch. The default `--xgb-input int64` reproduces the 64-bit NumPy integer input of the Linux container. The [1.0.2 Python binding](https://github.com/dmlc/xgboost/blob/v1.0.2/python-package/xgboost/core.py) copies equal-width arrays byte for byte. On the tested Windows NumPy version, 32-bit integers take that path into a float buffer, which can change branch decisions. `--xgb-input int32` explicitly replays this behavior for comparison. Check the manifest and keep these runs separate.
- 1000 Genomes and SGDP use the published radial-basis support-vector models. Java reads fixed numeric ranges and checks the entire stream against a pinned hash. It never calls a Python object deserializer. Pairwise probabilities use the [original libsvm coupling algorithm](https://github.com/scikit-learn/scikit-learn/blob/c6512929fbee7232949c0f18cfb28cf3b5959df9/sklearn/svm/src/libsvm/svm.cpp#L2022-L2095).
- **SKIP3** means a prerequisite was unavailable. Restore the VCF or required model paths. **FAIL2** means the request, input, transfer or calculation failed. Verify the assembly, sample identifier, VCF and model fingerprints. No overlap with a selected panel is an error. A matched panel with all-zero input produces an explicit warning. Do not interpret those scores. Check `analysis-status.json` and `WARNINGS.md`, then rerun in a fresh output folder as needed.

## Reproduce the comparison

**Reference version warning.** The upstream requirements pin scikit-learn 0.24.1. At least one released SVC model records 0.24.2. The Python comparison warns about this mismatch when loading the model. Retain the warning and the pinned model hashes when repeating the check. Agreement on the supplied synthetic examples does not establish compatibility with other versions or datasets. The Java scorer reads the numerical arrays directly.

Use a dedicated CPython 3.8 environment with the [reference dependencies](snvstory/requirements.txt). The older Python environment is needed only for this check. Check out [SNVstory at the tested revision](https://github.com/nch-igm/snvstory/tree/10cbd69b4a316f5d964533ae5bdcc80b13c84759) into a separate directory. The verifier checks the source hashes, extracts the original functions and supplies in-memory model, feature and conversion data. For the reference SVM calculation it permits only the pinned published files and the numeric classes used by that scikit-learn release. It compares unweighted and weighted probabilities, leading labels and nonzero counts on three synthetic samples.

```sh
python docs/literature/snvstory/verify.py --source /path/to/snvstory --java /path/to/java --jar omicsmatic.jar --out comparison.json
```

Use `--gnomad-only` for the two build 38 profile checks. The full check also runs all ten models with build 37 and requires a large download and several GiB of RAM beyond the largest model for the original dense scikit-learn arrays and temporary copies. The comparison covers inference and reporting. It excludes UMAP plots, training, individual study records and replication of clinical analyses.
