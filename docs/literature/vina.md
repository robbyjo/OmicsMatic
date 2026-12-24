# AutoDock Vina on the P006 human TULP3 example

**Read WARNINGS.md and analysis-status.json before using any output.** This command checks that OmicsMatic can run the original Vina 1.1.2 executable on one fixed human example and preserve its output. The authors’ original poses and preparation settings were unavailable. Predicted scores are not measurements of affinity or evidence that a mechanism is correct.

## What the paper reported

[P006, Nature, first published 18 December 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC12222023/) describes AutoDock Vina 1.1.2 with lithocholic acid and the predicted human TULP3 structure, followed by visualization in PyMOL 2.5. See the Methods subsection on determining TULP3 binding sites and Extended Data Fig. 8f. The [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12222023.1/41586_2024_8348_MOESM20_ESM.xlsx) has tabs for panels a, d, e, h, i, j and k. It has no data tab for panel f.

The independent check uses the [AlphaFold Protein Structure Database](https://alphafold.ebi.ac.uk/entry/O75386) model AF-O75386-F1 v6 (EMBL-EBI and Google DeepMind, CC BY 4.0) and [PubChem CID 9903](https://pubchem.ncbi.nlm.nih.gov/compound/9903). The August 2025 model postdates the paper. The exact input preparation, model version, coordinates of the box and run options are choices for this software test. The command does not reproduce the published figure or run PyMOL.

## Run the check

Use a permitted Linux x86-64 environment, Java 17 or later and CPython 3.12 with pip. Substitute the path to your built JAR. Use new output paths. The first command requires permission to download the two public structures, the [upstream executable](https://github.com/forlilab/AutoDock-Vina/releases/tag/v1.1.2-boost-new) and pinned Python wheels. Review the upstream terms before using them. If installation is prohibited and inputs are unavailable, **skip the analysis**.

```sh
python3.12 tools/literature/vina/prepare.py --out reference
java -jar omicsmatic.jar vina p006 --inputs reference --executable reference/vina --out check --no-config --no-log
```

[Preparation](../../tools/literature/vina/prepare.py) checks hashes and uses a temporary installation of Meeko 0.7.1 and its dependencies. For offline preparation pass `--sources DIR` with the original `AF-O75386-F1-model_v6.pdb` and `9903.sdf`, `--binary PATH` with the pinned executable, and `--wheels DIR` with the pinned wheels. With verified prepared files, skip preparation and supply the directory containing `O75386.pdbqt` and `9903.pdbqt` plus the executable path directly. No runtime is installed by the Java command. The optional `--timeout` is in seconds, from 1 to 3600, with a default of 600.

## Decide whether the result is usable

- **Exit 3, SKIP3.** A prerequisite is unavailable. Read the diagnostic, restore the named file or use an approved Linux host. Leave the analysis skipped when that is impossible.
- **Exit 2, FAIL2.** Check the release, input hashes, permissions, timeout and diagnostics. Correct the cause before retrying in a new directory.
- **Exit 0 with completed-with-warnings.** Read the scope warning before comparing results. Discard partial output after any nonzero exit or if the final status is absent or incomplete, even if files remain.

On success, `poses.tsv` lists the mode, predicted score in kcal/mol and lower and upper RMSD bounds in ångströms. `poses.pdbqt` and `vina.log` preserve the upstream output. `runtime.tsv` and `options.tsv` identify inputs, version and options. The adapter checks the pinned bytes, version, pose records and agreement with the log.

## Independent comparison

[Validation results](vina/RESULTS.json) record the comparison with a separate upstream run. An earlier Open Babel preparation produced an aromatic bond warning. Those files were discarded from the comparison. Repeating the Meeko preparation yielded identical input bytes. The test used one CPU, seed 39695235 and a fixed 24 Å cube. See the [verifier](../../tools/literature/vina/verify.py) for all settings. The Linux checks used the unchanged production adapter classes taken from each package. The Windows checks exercised the packaged launcher and failure handling.

To compare a full JAR on Linux, run the following after preparation. This runs the executable twice and creates a new JSON report only after the comparisons pass.

```sh
python3.12 tools/literature/vina/verify.py --java "$(command -v java)" --jar omicsmatic.jar --inputs reference --executable reference/vina --out comparison.json
```

When reporting use of Vina, cite [Trott and Olson, Journal of Computational Chemistry (2010)](https://doi.org/10.1002/jcc.21334) and credit the source databases.
