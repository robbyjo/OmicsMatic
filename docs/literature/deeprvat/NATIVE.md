# Score annotated human variant sets with the published DeepRVAT models

`deeprvat score-native` calculates the gene impairment score for each sample and gene using the 30 published checkpoints. Supply the original model ZIP and a directory of annotation tensors from the original data loader. The forward pass runs entirely in Java on CPU. The authors distribute their pretrained models under CC BY-NC 4.0 and their code under MIT. [Model archive](https://doi.org/10.5281/zenodo.12772611) · [Upstream license](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/LICENSE)

```sh
java -jar omicsmatic.jar deeprvat prepare \
  --genotypes genotypes.h5 --variants variants.parquet \
  --annotations annotations.parquet --genes protein_coding_genes.parquet \
  --out prepared

java -jar omicsmatic.jar deeprvat score-native \
  --inputs prepared/results/native-inputs --models pretrained_models.zip \
  --out native-scores
```

Preparation needs the original Python runtime. An existing `deeprvat score` analysis can also export the bundle with `--export-native-inputs true`. The bundle contains the sample and gene axes, a manifest with their checksums and annotation order, and one C-order little-endian float32 NumPy array per original batch. Each array has axes sample, gene, annotation and variant slot. Copy the complete bundle to reuse it offline. Retain the originally exported batch boundaries, variant slots, feature order and zeros. [Input preparation and runtime](WORKFLOW.md)

### Which mean does the release calculate?

The authors trained six models in each of five folds. Their released archive places **one checkpoint in each of 30 numbered directories**. For each checkpoint, Java applies the trained two-layer variant embedding, takes its elementwise maximum over every variant slot and calculates the scalar gene score using the three readout layers. Ten checkpoints reverse the sign of the scalar before the sigmoid. A padded zero annotation vector can have a nonzero embedding because the trained layers have biases. Java includes it in the maximum wherever the original batch contains that padding. [Original network](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/models.py#L335-L402)

| Option | Score columns in `results/burdens.tsv` | Meaning of `mean` |
| --- | --- | --- |
| `--grouping source` (default) | `repeat_0` through `repeat_29` in numeric order | Float32 mean of the original workflow’s 30 reported repeat channels |
| `--grouping individual` | `checkpoint_0` through `checkpoint_29` in numeric order | Float32 mean of the 30 individually evaluated, orientation-corrected checkpoints |

This distinction arises from the original v1.0.0 path matching. Snakemake submits all 30 checkpoints together. The loader chooses paths containing the repeat label as a substring. Therefore `repeat_1` averages checkpoint 1 and checkpoints 10–19, and `repeat_2` averages checkpoint 2 and checkpoints 20–29. The other 28 repeat channels each contain the score of one checkpoint. The final original mean gives equal weight to repeat channels. P141 describes averaging 30 models, but its source statement alone does not identify the loader invocation. [Original Snakemake rule](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/pipelines/association_testing/burdens.snakefile#L55-L86) · [Original path matching](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py#L726-L777) · [Within-repeat score calculation](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py#L51-L87)

The unchanged 1,127,520-byte ZIP is identified by SHA-256 `ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7`. Java reads only its tensor storage bytes after verifying that hash. All 300 float32 parameter tensors are checked jointly against the original state dictionaries. No Python object deserialization is necessary in Java. The output has a row for each sample and gene in the exported order. It supplies predicted impairment scores. Testing a phenotype association needs a separate statistical model.

**Warnings and recovery.** SKIP3 identifies a missing or unreadable input. Restore the complete prepared directory, including its two axis files, and the original model archive. FAIL2 reports invalid shapes, annotation names, checksums or input settings. Correct the reported mismatch and run into a new output directory. Nonfinite scores retain their values and generate a warning. Their underlying annotation values should be checked before interpretation. [Native numerical checks](NATIVE-COMPARISON.json)
