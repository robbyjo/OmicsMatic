# Recreating FragPipe Reprint reports

The native `fragpipe reprint` command converts a combined protein report into the two tab-delimited Reprint files used for affinity-purification mass spectrometry. It uses the experiment-level razor spectral counts and razor intensities. The study’s sample annotation supplies the condition printed above each sample. [FragPipe report definitions](https://fragpipe.nesvilab.org/docs/tutorial_fragpipe_outputs.html)

```sh
omicsmatic fragpipe reprint --input combined_protein.tsv \
  --annotation experiment_annotation.tsv --out reprint
```

The default annotation columns are `sample` and `condition`. Use `--sample-column NAME` when the experiment IDs are in another column. The same sample may appear on several annotation rows if its condition agrees. Sample names must match the quantitative column prefixes exactly. This allows the command to distinguish a sample name ending in “Total” from the distinct “Total Intensity” measure.

| Report | Protein metadata | Measurements |
| --- | --- | --- |
| `reprint.spc.tsv` | Accession, gene and protein length | One spectral count per experiment for every input group |
| `reprint.int.tsv` | Accession and gene | Razor intensity per experiment for groups with at least one positive intensity |

The output retains the order of protein groups and spectral-count columns in the source. Intensities follow the same sample order, even when the input columns are arranged differently. The released format prints each zero intensity as `0`. Missing intensities raise an error because the inclusion of an unmeasured group cannot be decided from zeros. Use `fragpipe protein-matrix` to retain missing measurements as supplied.

## Comparison with an independent human proteomics release

PRIDE project PXD083610 deposited the quantitative protein table, experiment annotation, two Reprint files, workflow and execution log. The log identifies FragPipe 22.0, Philosopher 5.1.1 and IonQuant 1.10.27. The control compares reports as emitted by that workflow. The earlier FragPipe 18.0 integration called Philosopher Abacus, whose writer handled labels and number formatting differently. [PXD083610](https://www.ebi.ac.uk/pride/archive/projects/PXD083610) · [FragPipe 18.0 orchestration](https://github.com/Nesvilab/FragPipe/blob/7e42070e462470a6a50f58a0d58e9b7bd1eb3bc4/MSFragger-GUI/src/com/dmtavt/fragpipe/cmd/CmdPhilosopherAbacus.java) · [Historical Abacus writer](https://github.com/Nesvilab/philosopher/blob/v4.2.2/lib/aba/pro.go)

The Java command reproduced both files byte for byte, including 85,652 spectral counts and 81,424 intensities. [Comparison and output hashes](REPRINT-QUALIFICATION.json)

All 6,118 protein groups appear in the deposited spectral-count report across 14 experiments. The intensity report contains 5,816 groups. The 302 excluded groups have zero intensity across all experiments. Users can reproduce the comparison with Python 3.11+ and the packaged OmicsMatic JAR. The restoration command reads the six original archive members over HTTP byte ranges and checks their sizes, CRCs and SHA-256 digests.

```sh
python -B tools/literature/fragpipe/reprint_study.py restore public-control
python -B tools/literature/fragpipe/reprint_study.py qualify public-control omicsmatic.jar new-comparison
```

P133 deposited a six-experiment combined protein report. Its experiments have numeric identifiers. Any Reprint grouped by treatment must supply those identifiers and a documented condition assignment from the study evidence. The authors’ exact search FASTA is unavailable in that deposit. [P133 evidence](PAPERS.md)

Using the public community SDRF condition labels, the new P133 Reprint reports contain 3,857 rows for counts and 3,742 rows for intensity. An independent projection matched all 45,594 values. To replay, run the command below with the pinned source files. [P133 comparison and exact annotation source](P133-REPRINT.json)

```sh
python -B tools/literature/fragpipe/p133_reprint.py omicsmatic.jar combined_protein.tsv PXD066297_community_annotated.sdrf.tsv new-p133
```
