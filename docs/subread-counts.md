# Counting alignments and merging featureCounts tables

The catalog links 16 papers to featureCounts. Five explicitly named its Subread distribution. A paper that names both receives one counting implementation. The command supports gene or interval counts from supplied alignments and a native Java merge of existing sample tables. [Paper catalog](literature/omics-2023-2026/README.md)

## Count alignments

Select the paper's release and specify whether the desired unit is an individual read or a paired fragment. Subread through 2.0.1 used `-p` to count fragments. Later supported releases use a separate fragment switch. OmicsMatic translates the requested unit. A paired library alone does not establish the unit used in a publication.

```sh
python3 tools/literature/subread/install.py --edition 1.5.2 \
  --allow-install --home "$HOME/.local/opt/omicsmatic/subread/1.5.2" --report install-report
java -jar omicsmatic.jar feature-counts --method count --edition 1.5.2 \
  --home "$HOME/.local/opt/omicsmatic/subread/1.5.2" --inputs samples.tsv \
  --annotation genes.gtf --library paired --unit fragments --out gene-counts
```

The tab-separated sample sheet has the columns `sample`, `alignment`, and `strand`. Supply 0 for unstranded, 1 for forward, or 2 for reverse. The 1.x profiles accept one strand setting per call. Count samples with the same setting together, then merge their upstream tables. Use `--format SAF` for a supplied interval annotation. The default release is 2.1.1. Historical Linux x86_64 releases and their archive and executable checksums are listed in the [installer manifest](../tools/literature/subread/releases.json).

**If installation is unavailable**, run on an authorized Linux x86_64 host with the selected version, or skip counting. Exit 3 and `WARNINGS.md` identify an unavailable or mismatched runtime. Exit 2 identifies invalid inputs, unsupported options, or an upstream failure. Correct the reported cause and choose a new output directory. The merge requires only Java.

## Merge published hit tables

```sh
java -jar omicsmatic.jar feature-counts --method merge --inputs tables.tsv --out merged-counts
```

The tab-separated manifest below maps each output sample to its source table and exact count column. Table paths are relative to the manifest or absolute.

```text
sample	table	column
sample_A	sample_A.counts.txt	sample_A
sample_B	sample_B.counts.txt	sample_B
```

The command aligns by gene ID, checks all six annotation fields, and preserves fractional counts. It rejects duplicate IDs, inconsistent annotation, missing genes and invalid counts. Output order follows the first table and the sample manifest.

## What the study comparisons establish

In the Smith–Magenis study, the eight original iPSC and neural progenitor hit tables contained 58,143 rows each. All 464,408 values for the 58,051 genes in the authors' combined matrix matched the Java merge. The two cell-type-specific DESeq2 raw matrices also matched. All 92 additional identifiers in the source tables were ERCC controls. The merge retains them. The deposit did not provide matching neuron hit tables or the exact original counting invocation. [Study data](https://zenodo.org/records/15391244) · [Paper](https://doi.org/10.1016/j.ajhg.2025.07.020)

The human cartilage study used featureCounts 2.0.3 for gene counts. Its public filtering notebook instead reads RSEM expected counts. The historical runtime comparison uses two public human airway alignments. Original cartilage cohort counting and downstream filtering remain unverified. [Paper](https://doi.org/10.1016/j.ajhg.2024.10.019) · [Authors' code share](https://hmgubox2.helmholtz-muenchen.de/index.php/s/Manuscript_code)

The [qualification record](literature/subread/QUALIFICATION.json) gives comparison sizes, releases and failure controls. The [reference manifest](literature/subread/REFERENCE-GCS.json) provides generation-pinned restore commands and checksums.

## Repeat the comparison

Restore the three airway files and the Zenodo archive using the reference manifest. Name the archive `paper.zip` in the comparison directory. Copy `features.gtf` and `single.bam` from `src/test/resources/org/jlinalg/sequence/htseq-native-files/` into the same directory. Place each verified runtime at `<directory>/<edition>/bin/featureCounts`. Use a fresh output path.

```sh
python3 tools/literature/subread/compare.py omicsmatic.jar comparison-inputs comparison-output \
  --editions 1.4.6 1.4.6-p4 1.5.1 1.5.2 2.0.0 2.0.1 2.0.3
```
