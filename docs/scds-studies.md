# scds doublet detection

Run `scds` on the raw RNA count matrix of **one capture or independently processed sample**. The Java CXDS implementation scores co-expression of gene pairs. BCDS uses the original scds classifier trained on simulated doublets, and the hybrid method sums the separately min–max-scaled CXDS and BCDS scores. The command preserves barcode order and records the input hashes. [scds 1.18.0](https://bioconductor.uib.no/packages/3.18/bioc/html/scds.html) · [Method paper](https://doi.org/10.1093/bioinformatics/btz698)

## Score a sample

```sh
java -jar omicsmatic.jar scds --sample capture_A \
  --matrix matrix.mtx.gz --features features.tsv.gz --barcodes barcodes.tsv.gz \
  --method cxds --calls none --out capture_A_cxds
```

Use a gene-by-cell Matrix Market count matrix with matching 10x feature and barcode files. Typed feature files select `Gene Expression`. The count reader sums duplicate coordinates before binarization. CXDS selects the top 500 genes by binary-expression variance by default, with ties resolved in input order. Change this with `--ntop`, and set the expression threshold with `--bin-threshold`. A count is expressed when it exceeds that threshold. Java evaluates the upper-tail binomial probability of discordant expression for each selected pair and sums the pair weights over co-expressing cells.

Choose how to classify cells with `--calls`.

| Value | Result |
| --- | --- |
| `none` | Scores for every input barcode. The call column is `NA`. |
| A finite number | A cell is called a doublet when its requested method score is **at least** this cutoff. The output includes retained barcodes. |
| `estimate` | Original scds simulates doublets and applies its balanced-error threshold. The cutoff table and retained barcodes are saved. |

The gene selection and score are sample-dependent. A numeric cutoff supplied for one sample does not establish the same operating point in another. The `--sample` label identifies the supplied matrix. Split pooled captures before invoking the command.

## Boosted and hybrid methods

The authorized Linux host has the pinned runtime at `$HOME/.local/opt/omicsmatic/scds/1.18.0`. On another Linux x86-64 system, install it in a new user-owned directory with the public package lock. The lock fixes 154 packages, including R 4.3, scds 1.18.0 and CPU XGBoost 1.7.6.1. [Package lock](../tools/literature/scds_studies/scds-linux-64.lock)

```sh
micromamba create -y -p "$HOME/.local/opt/omicsmatic/scds/1.18.0" \
  -f tools/literature/scds_studies/scds-linux-64.lock
java -jar omicsmatic.jar scds --sample capture_A \
  --matrix matrix.mtx.gz --features features.tsv.gz --barcodes barcodes.tsv.gz \
  --method hybrid --calls estimate --seed 73 \
  --rscript "$HOME/.local/opt/omicsmatic/scds/1.18.0/bin/Rscript" --out capture_A_hybrid
```

Use `--method bcds` to run the classifier on its own. The default `--rounds tune` uses the original five-fold XGBoost cross-validation. A positive integer requests a fixed number of rounds. `--simulation-ratio` defaults to one simulated doublet per input cell, and `--seed` defaults to 1. Boosting and every estimated-call mode require the pinned R runtime. Java cross-checks CXDS scores against R whenever both are calculated.

**Outputs.** `scores.tsv` contains the sample, barcode, component scores, requested method score and doublet decision. `kept-barcodes.tsv` exists when a calling criterion was selected. `selected-genes.tsv` lists CXDS features in ranked order. An estimated call also produces `thresholds.tsv` with the original threshold criteria. The manifest records whether results were admitted.

## Study evidence

- **Multiple sclerosis, P123.** The authors used scds 1.18.0 and Scrublet 0.2.3 per PBMC sample after preprocessing. Their report leaves the scds mode, cutoff and rule for combining callers unspecified. [Nature Genetics study](https://doi.org/10.1038/s41588-026-02741-5)
- **15q duplication syndrome, P225.** The authors used scds during per-sample QC on postmortem brain nuclei alongside SoupX, library-size, feature-count and mitochondrial-read filters. They report approximately 50–80% retention after combined QC. This percentage includes several filters. They did not report the scds release or exact calling rule. The CXDS, BCDS, hybrid and call-estimation source files in the Bioconductor 3.16 and 3.18 scds branches match byte for byte. [AJHG study](https://doi.org/10.1016/j.ajhg.2024.07.002) · [Source checksums](literature/scds-studies/REFERENCE-GCS.json)
- **Independent qualification.** The comparison uses the scds cell-hashing example, the PBMC demuxlet capture `pbmc-1A-dm` and the nuclei capture `nuc-MULTI`. A separate R script runs original scds directly against the released count objects. The qualifier compares each barcode, score, threshold and call against the packaged workflow. Experimental labels are used only to evaluate ranking. Hash-negative cells are retained during fitting and omitted from the singlet-versus-doublet AUROC calculation. The two papers’ original human cohorts require controlled access. [Benchmark study](https://doi.org/10.1016/j.cels.2020.11.008) · [Public benchmark inputs](https://doi.org/10.5281/zenodo.4562782) · [Qualification](literature/scds-studies/QUALIFICATION.json)

The default tuned hybrid at seed 73 produced the following results. The 83 hash-negative cells in the cell-line sample contributed to fitting but had no binary evaluation label.

| Public capture | Cells | Labelled doublets | scds estimated doublets | AUROC |
| --- | ---: | ---: | ---: | ---: |
| Cell-hashing mixture | 2,000 | 216 | 304 | 0.660 |
| PBMC demuxlet | 3,298 | 120 | 244 | 0.826 |
| Nuclei MULTI-seq | 5,578 | 475 | 755 | 0.778 |

All estimated calls and threshold tables agreed with independent original-package runs. Native CXDS scores differed by at most 1.20 × 10⁻⁸ on these captures.

## Warnings and recovery

- **Exit 3 — skipped.** The R executable or pinned packages are unavailable. Install the lock or select the existing runtime with `--rscript`. Where installation is unavailable, record the skipped method. Native CXDS scoring with `none` or a numeric cutoff works without R.
- **Exit 2 — failed.** Inspect the console, `WARNINGS.md` and any `upstream.stderr.log`. Check raw count dimensions and identifiers, feature selection, sample size and the requested number of genes. A constant component score can make the original hybrid scaling undefined. Fix the input or settings and retry in a new directory.
- **Interpretation.** A model call can differ from an experimental label. Keep the calling mode and threshold with each barcode list. Mitochondrial RNA, hemoglobin, library size and cross-caller filtering require their own criteria.

To repeat the comparison, restore the three-object reference bundle using the exact GCS generation below. Create a new `direct` directory. For each of `chcl`, `pbmc-1A-dm` and `nuc-MULTI`, run the pinned `Rscript --vanilla tools/literature/scds_studies/reference.R REFERENCE_DIR direct SAMPLE`. Then run `python3 tools/literature/scds_studies/qualify.py --direct direct --out NEW_CHECKS --jar JAR --rscript RSCRIPT`. The reference R script loads the cell-hashing example bundled in the pinned package. [Reference recovery](literature/scds-studies/REFERENCE-GCS.json) · [Paper passages](literature/scds-studies/SOURCE-ROLES.json)
