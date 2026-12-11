# FragPipe proteomics workflows

Use `fragpipe` to work with FragPipe protein reports, check spectrum centroiding with the original FragPipe 24 reader, or run an installed headless workflow. The catalog covers P027, which reported FragPipe 18.0 in a human immunoprecipitation experiment, and P133, which reported a default label-free quantification workflow in human prostate cancer cells. [Paper evidence](PAPERS.md)

**The MSFragger searches for both papers were skipped.** Anyone running a search must supply their own licensed MSFragger installation. P133 also needs the authors’ target/decoy/contaminant FASTA and search settings. The file deposited as its FASTA contains submission metadata and zero protein records. The public protein report can be analyzed directly. [MSFragger setup and study requirements](../msfragger/README.md) · [P133 public deposit](https://www.ebi.ac.uk/pride/archive/projects/PXD066297)

## Extract a protein matrix

```sh
omicsmatic fragpipe protein-matrix --input combined_protein.tsv --measure maxlfq --out maxlfq
```

Select `intensity`, `unique-intensity`, `total-intensity`, `maxlfq`, `maxlfq-unique`, `maxlfq-total`, `spectral-count`, `unique-spectral-count` or `total-spectral-count`. Availability depends on the columns FragPipe exported. The native reader also accepts gzipped input. If experiment labels end in words such as `MaxLFQ` or `Total`, supply the complete list of labels, one per line, with `--samples FILE`. [Upstream report definitions](https://fragpipe.nesvilab.org/docs/tutorial_fragpipe_outputs.html)

`matrix.tsv` preserves each protein group, experiment label and reported measurement in source order, including zero and missing values. Use `protein-groups.tsv` for the selected accession, gene and indistinguishable protein identifiers. When a combined spectral count is present, `count-discrepancies.tsv` records differences or missing values. In P133 all 11,571 combined spectral counts equaled their corresponding sample sums. [Study evidence](PAPERS.md)

## Generate REPRINT interaction tables

```sh
omicsmatic fragpipe reprint --input combined_protein.tsv \
  --annotation experiment_annotation.tsv --out reprint
```

Supply the input report and a tab-separated annotation table with `sample` and `condition` columns. Use `--sample-column NAME` for a different sample column. Repeated sample labels must agree on their condition. Keep the conditions tied to the study’s actual samples. The count table uses spectral counts. The intensity table uses the razor `Intensity` and excludes groups with zero intensity in every experiment. The native implementation follows the independent PXD083610 FragPipe 22/IonQuant 1.10.27 deposited tables. Earlier Philosopher editions use different formatting and sample labels. [PRIDE PXD083610](https://www.ebi.ac.uk/pride/archive/projects/PXD083610)

## Check centroiding with FragPipe 24

```sh
omicsmatic fragpipe check-centroid-original --input run.mzML \
  --fragpipe-dir /opt/fragpipe-24.0 --out centroid-check
```

Use an mzML or mzXML spectrum file. For vendor RAW, first supply a converted spectrum file. Inspect `centroid.tsv` and any `WARNINGS.md` for the original reader’s decision. [Original runtime and validation](ORIGINAL.md)

## Run or plan an installed FragPipe workflow

```sh
omicsmatic fragpipe dry-run-original --executable /opt/fragpipe/bin/fragpipe \
  --workflow LFQ-MBR.workflow --manifest spectra.fp-manifest \
  --fasta human-target-decoy-contaminants.fasta --threads 4 --ram 12 --out plan

omicsmatic fragpipe run-original --executable /opt/fragpipe/bin/fragpipe \
  --workflow LFQ-MBR.workflow --manifest spectra.fp-manifest \
  --fasta human-target-decoy-contaminants.fasta --threads 4 --ram 12 --out analysis
```

Use the installed Linux launcher or Windows `fragpipe.bat`. You can also set `FRAGPIPE_EXECUTABLE`. Supply a fresh destination per run. The default is one thread, memory selected by FragPipe, and a 24-hour timeout adjustable using `--timeout-seconds`. Supply a FragPipe workflow with the intended validation and quantification settings. Stock templates must be linked to the actual FASTA. `--fasta` overrides `database.db-path` in the staged copy and checks that every protein record has a header and sequence. A relative database path in the saved workflow is resolved from its directory. These checks establish file structure. Database composition and historical release still require independent verification. [FragPipe headless interface](https://fragpipe.nesvilab.org/docs/tutorial_headless.html)

Each line in the headerless, tab-delimited spectrum manifest contains a spectrum path, experiment label, biological replicate and acquisition type. Preserve the original labels. FragPipe also accepts omitted trailing fields. OmicsMatic resolves relative spectrum paths from the manifest’s directory and retains an absolute-path copy in `inputs/spectra.fp-manifest`.

```text
/data/run-01.mzML	control	1	DDA
/data/run-02.mzML	treated	1	DDA
```

The adapter reads the installed launcher’s help before selecting options. FragPipe 18.0 accepts `--config-msfragger`, `--config-philosopher` and `--config-python`. FragPipe 24.0 accepts `--config-tools-folder`, `--config-diann` and `--config-python`. Supply paths appropriate for your installation, or use its preconfigured tools. The saved workflow, spectrum manifest and FASTA are left intact. [Original 18.0 command parser](https://github.com/Nesvilab/FragPipe/blob/18.0/MSFragger-GUI/src/com/dmtavt/fragpipe/FragPipeMain.java) · [Original 24.0 command parser](https://github.com/Nesvilab/FragPipe/blob/24.0/FragPipe-GUI/src/main/java/org/nesvilab/fragpipe/FragPipeMain.java)

**Read the exit status and diagnostics.**

| Outcome | Evidence and action |
| --- | --- |
| Plan, exit 0 | `manifest.yaml` records `upstream-command-plan`. Inspect the commands in `original.log`. A plan generates no validated protein result. |
| Execution, exit 0 | `manifest.yaml` records `upstream-protein-report`. The original process returned success, emitted its execution finalizer and produced at least one protein-group data row in a fresh protein report under `results/`. |
| Skipped, exit 3 | Open `WARNINGS.md` for the missing dependency or input. For the MSFragger warning, configure your own permitted runtime for the installed FragPipe edition. You can still work with an existing protein report. |
| Failed, exit 2 | Inspect `original.log`, `launcher-help.log` and any `incomplete-results/`. Correct the named workflow, format, version-specific switch or timeout and retry in a new destination. A header-only protein report is preserved for inspection. |

The setup and command-line tests exercise both releases’ missing-engine behavior. The P027 and P133 claims derive from their released methods and tables. [Original runtime checks](ORIGINAL.md) · [Paper comparisons](PAPERS.md)
