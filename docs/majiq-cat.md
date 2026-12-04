# Compare splicing across human tissues with MAJIQ-CAT

The native `majiq-cat` command compares genes with consistently used splice events in a target tissue against events reported as inadequately represented in clinically accessible tissues. It reads the original authors' public event tables. It runs on Windows or Linux without an online portal session or a licensed MAJIQ installation. The separate `majiq` command runs the licensed software to quantify splicing from RNA sequencing. [Original method](https://doi.org/10.1038/s41436-020-0780-y) · [Archived tables](https://doi.org/10.5281/zenodo.3611492) · [MAJIQ installation](majiq.md)

```sh
java -jar omicsmatic.jar majiq-cat --consistent table_s4.txt --inadequate table_s5.txt \
  --genes panel/expressed-genes.txt --tissues figure-tissues.txt --out tissue-comparison
```

S4 defines the consistent events and S5 the inadequate events. Inputs may be gzipped. The command matches gene symbol, local splicing variation ID and junction ID. A gene counts once per target tissue if it has a consistent event there. It counts once as inadequately represented by a particular accessible tissue if at least one of those same events is inadequate there. For the all-tissue count, different events in the same gene can qualify it across different accessible tissues. Percentages use the number of selected genes with consistent events in each target tissue.

Supply one exact symbol or tissue label per line in each filter. Omit `--genes` to include all named genes. Omit `--tissues` to include all target tissues apart from the selected accessible tissues. The default accessible tissues are cultured fibroblasts, EBV-transformed lymphocytes and whole blood. Pass `--cats YOUR_LIST.txt` to change that selection. Outputs include per-tissue denominators, percentages per accessible tissue, counts affected in any and all accessible tissues, and flags for each gene in each target tissue. The manifest contains input hashes and accessible-tissue order.

## AJHG Figure S10

The historical panel in Supplementary Table S12 comprises 3,000 neurological genes and 516 silent genes. Subtraction gave exactly 2,484 distinct expressed genes. In the ten brain regions of Supplementary Figure S10, 2,202 of those symbols had at least one consistent event. An independent SQL join agreed on all 54,051 gene-by-region-by-accessible-tissue flags and all 30 percentages. [AJHG study](https://doi.org/10.1016/j.ajhg.2024.06.018) · [Source workbook](https://s3.amazonaws.com/pmc-oa-opendata/PMC11339655.1/mmc2.xlsx)

**The published percentages differ.** Fibroblasts had the lowest inadequate representation in all ten regions. Their recalculated percentages ranged from 4.97% to 13.77%. The authors reported 6–16%. Across the 30 plotted markers, computed values were 0.22–3.79 percentage points lower than the digitized values (approximately 0.14 percentage points per image pixel). The 53-tissue benchmark using all named genes also differed from the original method paper. Both comparisons and denominators are recorded. The historical portal export remains unavailable. [All 30 paired estimates](literature/majiq-cat/FIGURE-S10.tsv) · [Source benchmarks](literature/majiq-cat/QUALIFICATION.json) · [Published Figure S10](https://s3.amazonaws.com/pmc-oa-opendata/PMC11339655.1/mmc1.pdf)

## Warnings and recovery

- Review `WARNINGS.md` and `genes-without-consistent-events.txt`. For S10, 282 requested symbols had no consistent events in the selected brain regions. Preserve the supplied symbols when reproducing the paper. A percentage with zero eligible genes is reported as `NA`.
- **Exit 2 means the comparison failed.** Read the terminal error, check the S4/S5 column names, one-label-per-line filters and tissue spelling, and retry into a new output directory.
- Restore the generation-pinned public S4 and S5 tables, panel files and the comparison archive using the linked manifest. Verify the SHA-256 values before use. The archive includes the ten exact tissue labels, all 30 paired estimates and the gene-level flags. The source extractor can independently recover the panel using `python3 tools/literature/majiq_cat_panel.py NEW_PANEL_DIRECTORY`. [GCS recovery manifest](literature/majiq-cat/REFERENCE-GCS.json)
