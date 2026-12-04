# Differential splicing with rMATS

`rmats --method fit` runs rMATS-Turbo 4.1.2 on two groups of RNA-seq BAMs, checks read use for every sample, and preserves the original statistical output. Java then selects events using the reported raw P and inclusion-level difference. The same selection can be applied directly to deposited plain or gzipped tables. [Original rMATS 4.1.2](https://github.com/Xinglab/rmats-turbo/tree/v4.1.2) · [Study methods](https://doi.org/10.1038/s41586-025-09853-8)

## Run from alignments

On Linux, install the upstream runtime in a private environment. The original license permits academic and nonprofit research use and directs commercial users to UCLA. The release and dependencies used for testing are pinned in the explicit lock file. [Upstream license](https://github.com/Xinglab/rmats-turbo/blob/v4.1.2/LICENSE) · [Linux package lock](literature/rmats/linux-64.lock)

```sh
micromamba create -y -p "$HOME/.local/opt/omicsmatic/rmats/4.1.2" -f linux-64.lock
java -jar omicsmatic.jar rmats --method fit --samples samples.tsv \
  --group1 control --group2 treated --gtf genes.gtf \
  --layout paired --strand fr-unstranded --read-length 75 --out splicing
```

The tab-separated sample sheet has header `sample<TAB>group<TAB>bam`. Give each biological sample its own unique ID and BAM. Paths resolve relative to the sample sheet. Supply exactly the two requested groups and a matching plain-text GTF. Preserve group order when interpreting the sign of the inclusion-level difference. The model compares independent groups. `--layout paired` describes paired-end reads. Matched-sample statistical modeling requires separate support.

Supply `--runtime PREFIX` for a different installation. The rMATS 4.1.2 model cutoff defaults to `--cstat 0.0001`; the separately applied paper threshold defaults to `--max-p 0.05 --min-abs-dpsi 0.05`. The command accepts `--variable-read-length true`, `--allow-clipping true`, `--novel-splice-sites true` and `--stat-threads N`. With variable read lengths, the declared length still determines the upstream effective isoform lengths. Select the layout, strandedness and read length for the actual libraries.

## Use deposited result tables

```sh
java -jar omicsmatic.jar rmats --method select --tables tables.tsv \
  --group1-size 3 --group2-size 3 --out deposited-selection
```

List ten distinct files under `event<TAB>mode<TAB>path`, one for every combination of SE, MXE, A3SS, A5SS and RI with JC and JCEC. For a single table, use the existing `rmats-results` command. The paper rule selects raw P strictly below 0.05 and absolute reported delta PSI at least 0.05. Missing values make a row unassessable. The original FDR and printed PSI vectors remain in the source records. [Single-table selection](rmats-results.md)

| Output | Contents |
|---|---|
| `results/` | Upstream event definitions, raw counts, JC and JCEC fitted tables and original summary, when fitting |
| `read-outcomes.tsv` | Used and excluded read counts for every BAM |
| `selected/` | Ten tables containing the original headers and selected rows |
| `event-summary.tsv` | Total, selected, excluded and unassessable row counts by event and mode |
| `manifest.yaml` | Input and output hashes, group sizes and thresholds |

## Warnings and required actions

- **Exit 3 skips fitting.** Read `WARNINGS.md`. Install the pinned Linux runtime where permitted and point `--runtime` at the prefix. Java selection on existing tables runs without the upstream runtime.
- **Exit 2 withholds results.** Inspect `WARNINGS.md` and `partial/external.log` when present. A BAM with zero reads used fails the fit even when upstream exits successfully. Check read lengths, paired-end settings, NH tags, chromosome names and the annotation. A missing event table or incorrect replicate count also fails the operation. Correct the inputs and use a new output directory.
- **Use one preparation thread for this build.** On the public benchmark, upstream exited with a segmentation fault at two preparation threads and completed at one. OmicsMatic fixes preparation at one thread. The `--stat-threads` option applies to statistics.
- **JC and JCEC overlap.** Report the count modes separately. Review unassessable rows before interpreting an absence of selected events.

## Qualification and paper scope

On a public human chromosome-X alignment panel with two samples in each group, all 36 top-level files from the adapter matched a separate original rMATS invocation byte for byte. The four samples contributed 351,979 reads. This test uses the nf-core project's Geuvadis benchmark. [Public inputs](https://github.com/nf-core/test-datasets/tree/8b5212b3f70754386a83c36ed6ed53295042cda2) · [Validation record](literature/rmats/QUALIFICATION.json)

For the study itself, Java selection and an independent decimal calculation agreed on every selected row in all ten deposited GSE288885 result tables. JC had 374 selected and 29 unassessable rows among 8,375. JCEC had 420 selected and 25 unassessable rows among 8,391. The original cohort’s BAM-to-model fit and the paper's FASTQ processing remain unverified. The MAJIQTL paper described compatibility with rMATS and supplied no evidence of executing it. [Deposited study data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288885) · [MAJIQTL paper](https://doi.org/10.1016/j.ajhg.2025.10.012) · [Reference recovery](literature/rmats/REFERENCE-GCS.json)
