# DeepRVAT original CPU controls

The CPU scoring implementation uses the authors’ publication-reproduction tag v1.0.0, commit `f0a2e2535e32128b67c97b48b48082e6f344a173`. The package metadata inside this tag says 0.1.0. The July software deposit and the September tag contain identical model architecture code. Their data loaders and association drivers differ. Both group checkpoint paths by the same substring rule. [Publication release](https://github.com/PMBio/deeprvat/releases/tag/v1.0.0) · [July software deposit](https://doi.org/10.5281/zenodo.12742874)

The private runtime uses Python 3.8, PyTorch 1.13.1 CPU and PyTorch Lightning 1.5.10.post0. The installer verifies the source archive, gene-impairment code, model configuration and all checkpoint files. It publishes the launcher after an original-model forward pass. The authors distribute the code under MIT and the pretrained model weights under CC BY-NC 4.0. All 30 checkpoints and the 10 empty orientation markers match the published Git release byte for byte. [Model deposit](https://doi.org/10.5281/zenodo.12772611) · [Authors’ terms](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/LICENSE)

```sh
bash tools/literature/deeprvat/install_cpu.sh \
    "$HOME/.local/opt/omicsmatic/deeprvat/1.0.0" /absolute/path/to/python3.8 /absolute/download/work
```

An incomplete install leaves its prefix available for diagnosis and prints recovery instructions. To retry, supply a new writable prefix and pass its `bin/python` to the CLI. The exact environment and restore locations are in [CPU-RUNTIME.json](CPU-RUNTIME.json), [CPU-VERSIONS.txt](CPU-VERSIONS.txt) and [REFERENCES.json](REFERENCES.json).

## Reproducing the independent example control

Restore the original software and model archives using the generation-specific commands in the reference receipt. Extract the following released members from `deeprvat.zip` into an empty work directory. All paths are relative to the archive root.

- `example/genotypes.h5`
- `example/variants.parquet`
- `example/annotations.parquet`
- `example/protein_coding_genes.parquet`
- `example/phenotypes.parquet`

Place `example/config/deeprvat_input_pretrained_models_config.yaml` from the pinned September release at the same relative path. The authors describe the example as randomly generated. Its variant coordinates, allele labels and annotations support software comparisons. The measured outputs have no observed-cohort interpretation. [Authors’ quick start](https://deeprvat.readthedocs.io/en/latest/quickstart.html)

For each control, `tools/literature/deeprvat/control_original.py` runs the unmodified `make_dataset_`, `load_models`, `compute_burdens_` and `average_burdens` functions. The first run uses all 1,000 example samples. The two smaller runs take the first 32 rows of each HDF5 dataset with the original order, dtype and padding. All controls preserve all released annotations and gene mappings.

```sh
PY="$HOME/.local/opt/omicsmatic/deeprvat/1.0.0/bin/python"
"$PY" - <<'PY'
import h5py
with h5py.File("example/genotypes.h5") as source, h5py.File("example-first32.h5", "x") as dest:
    for name, dataset in source.items():
        dest.create_dataset(name, data=dataset[:32], dtype=dataset.dtype)
PY
"$PY" control_original.py --example example --h5 example/genotypes.h5 --grouping source --out direct-full
"$PY" control_original.py --example example --h5 example/genotypes.h5 --grouping individual --out direct-full-individual
"$PY" control_original.py --example example --h5 example-first32.h5 --grouping source --out direct-small-source
"$PY" control_original.py --example example --h5 example-first32.h5 --grouping individual --out direct-small-individual
```

For comparison, point the normal Java `deeprvat score` and `deeprvat prepare` commands at the same HDF5 and Parquet files. Name the score directories `packaged-full`, `packaged-full-individual`, `packaged-small-source` and `packaged-small-individual`. For `packaged-small-source` and `packaged-full`, pass `--export-native-inputs true`. Name the preparation directory `packaged-prepare`, and use the 32-sample HDF5. Save the qualifying Java JAR as `qualified.jar`. From this working directory run the following command with the expected JAR digest. [CLI options](WORKFLOW.md)

```sh
"$PY" compare_controls.py --work . --jar-sha256 "$JAR_SHA256" --out SCORE-PACKAGED.json
```

The check compares all float32 bit patterns, gene and sample axes, repeat order, exported native tensors and output hashes. The normal score route takes its sample order directly from the HDF5. The independent run supplies the released phenotype table and aligns its rows by the same identifiers. The native preparation route writes tensors and axes without loading checkpoint objects or calling the forward model.

The original association Snakemake rule passes the full numerically ordered list of 30 checkpoints to one loader call. Because the upstream loader uses a path substring search, repeats 1 and 2 each collect 11 oriented model outputs. The remaining 28 repeats collect one each. Its final mean gives equal weight to the 30 returned channels. The `individual` option invokes the original loader on each checkpoint in isolation, so that each model receives equal weight. [Association workflow](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/pipelines/association_testing/burdens.snakefile) · [Original loader and averaging code](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py)
