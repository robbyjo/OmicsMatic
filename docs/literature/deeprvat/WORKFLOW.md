# DeepRVAT gene impairment scoring

DeepRVAT summarizes the rare variants carried by a participant in a gene into a continuous score. The published ensemble uses a fixed order of 34 annotations and 30 pretrained models. A score measures the model's estimated gene impairment. Association with a phenotype requires a separate statistical test. [Original method](https://doi.org/10.1038/s41588-024-01919-z) · [Pretrained models](https://doi.org/10.5281/zenodo.12772611)

## Score prepared genotypes

```sh
java -jar omicsmatic.jar deeprvat score \
  --genotypes genotypes.h5 \
  --variants variants.parquet \
  --annotations annotations.parquet \
  --genes protein_coding_genes.parquet \
  --out impairment
```

Supply the original DeepRVAT HDF5 genotype layout and its matching Parquet files. Keep the subjects, variant IDs, gene IDs, allele definitions and annotation coding consistent across the files. The frequency cutoff defaults to MAF < 0.001 and the additional CADD filter to CADD_PHRED > 5. These are the authors’ association example settings. The model training configuration used MAF < 0.01. Use `--max-maf` and `--min-cadd` to specify different cutoffs. [Upstream input formats](https://deeprvat.readthedocs.io/en/latest/input_data.html) · [Paper software release](https://doi.org/10.5281/zenodo.12742874)

Prepare annotation values on the scale used for training. In particular, use the training means, standard deviations and projection for the six DeepSEA principal components. A new PCA fitted to the participants can change the order, scale and orientation of those features. Store the reference release and annotation settings with the input files. [Pretrained model preparation](https://deeprvat.readthedocs.io/en/latest/pretrained_models.html)

The CPU scorer uses an installed DeepRVAT environment. Select it with `--python /path/to/bin/python` or `DEEPRVAT_PYTHON`. The default is `~/.local/opt/omicsmatic/deeprvat/1.0.0/bin/python`. The released pretrained weights carry CC BY-NC 4.0 terms. [Upstream license](https://github.com/PMBio/deeprvat/blob/main/LICENSE)

To install in a new private prefix, supply a Python 3.8 interpreter and an absolute directory for the verified public download archives.

```sh
bash tools/literature/deeprvat/install_cpu.sh \
  "$HOME/.local/opt/omicsmatic/deeprvat/1.0.0" /path/to/python3.8 /path/to/downloads
```

## Read the results

| File under `results/` | Contents |
| --- | --- |
| `burdens.npy` | Float32 array indexed by participant, gene and ensemble repeat |
| `mean-burden.npy` | Float32 array indexed by participant and gene, averaged across repeats |
| `samples.tsv`, `genes.tsv`, `repeats.tsv` | Labels in the exact order of each array axis |
| `run.json` | Run dimensions, checksums and warnings |

### Choose the ensemble calculation

The paper describes six models from each of five training folds. The released archive stores 30 numbered checkpoints. When the published v1.0.0 workflow supplies all checkpoint paths at once, the loader selects repeat names by substring. Output channel `repeat_1` therefore averages the oriented predictions from checkpoints 1 and 10–19. Channel `repeat_2` averages checkpoints 2 and 20–29. Each other output channel uses one checkpoint. The final source score averages the 30 resulting channels, giving the individual checkpoints unequal weights. [Release scoring source](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py) · [Released weights](https://doi.org/10.5281/zenodo.12772611)

**Use the default `--grouping source` to reproduce that software calculation.** Choose `--grouping individual` to compute the arithmetic mean of the 30 isolated checkpoint scores. P141 describes averaging 30 models. Its reported cohort results alone cannot establish which loading path it executed. Record the grouping option with each analysis. The original data loader also pads rare alleles within each batch. Use the same sample order, input files and batch size when comparing inference routes. The release configuration splits samples into five chunks and uses batches of 16 inside each chunk. Record both `--chunks` and `--batch-size` when comparing results. [P141 methods and evidence](SOURCE-ROLES.json)

## Run the forward pass in Java

Prepare the exact padded annotation tensors using the original data loader. This step preserves sample and gene order. Use the Java scorer to run the 30 neural networks directly from the authors’ pretrained archive.

```sh
java -jar omicsmatic.jar deeprvat prepare \
  --genotypes genotypes.h5 --variants variants.parquet \
  --annotations annotations.parquet --genes protein_coding_genes.parquet \
  --out prepared
java -jar omicsmatic.jar deeprvat score-native \
  --inputs prepared/results/native-inputs \
  --models pretrained_models.zip --out impairment-java
```

For a comparison using the same forward-pass inputs, add `--export-native-inputs true` to the original `deeprvat score` command. The original score arrays and the prepared input bundle are then available together.

## Resolve a skipped or failed run

**SKIP3** means a required input, runtime or model resource was unavailable. Restore the named file or install the qualified CPU environment where permitted. **FAIL2** reports an invalid argument, incompatible input, upstream error or failed output check. Read the first message in `WARNINGS.md`, then inspect `original.log` if scoring started. Correct the cause and rerun with a new output directory. A completed output directory includes `manifest.yaml` with input and output checksums.

If the Java reader reports `only DEFLATED entries can have EXT descriptor`, update OmicsMatic and retry with the unchanged published model ZIP. The initial development commit `df4c91a6` could not read this PyTorch archive layout. The corrected reader uses the archive’s central directory to locate and verify all 300 parameter tensors. [Native model format and scoring](NATIVE.md)

The authors’ 1,000-sample input example was generated for software testing. Releases from the two human studies provide separate checks on published association statistics and prediction accuracy. Recomputing their individual gene impairment scores requires the matching authorized genotypes and annotations. [Published study comparisons](STUDIES.md) · [Original software controls](ORIGINAL-CONTROLS.md)
