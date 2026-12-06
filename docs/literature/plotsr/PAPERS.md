# plotsr in two genome comparison studies

Two of the 250 archived primary full texts describe applying plotsr. Both analyses draw structural annotations between adjacent genomes. We regenerated three complete chromosomes from public assemblies. On these inputs, the packaged original renderer matched every pixel of the direct original output. The native commands matched all 32 original selected records, including chromosome identities, interval coordinates and structural classes. The published figures provide a separate check on the historical analysis. [Source audit](SOURCE-ROLES.json) · [Comparison counts and errors](STUDY-COMPARISON.json) · [Command guide](WORKFLOW.md)

## P066 • Bat autosomes

The authors describe masking repetitive sequence, orienting and aligning the primary autosomal scaffolds with minimap2, calling structural variants with SyRI and visualizing them with plotsr. Figure 1e orders nine Nearctic *Myotis* species. The methods give no plotsr version. We could identify neither the final masked/oriented pair inputs nor a deposited SyRI table for the two adjacent species tested. The public supplements do contain full event records for a different comparison against the outgroup *M. myotis*. [Article and Fig. 1e](https://doi.org/10.1038/s41586-026-10932-7) · [Author code at the reviewed revision](https://github.com/sudmantlab/MyotisGenomeAssembly/tree/71c61ad5bc8ebe9cb1e8f2096b2d78e115f46c6d) · [Dryad deposit](https://doi.org/10.5061/dryad.02v6wwqfh)

**Released event counts.** Supplementary Data Table 3 contains 64,852 autosomal records across nine Nearctic queries, five structural classes and 21 observed reference scaffold labels. All 45 species-by-class totals agree with the workbook summary. All 45 totals above 10 kb agree when calculated from the larger absolute value of the deposited `Reference_size` and `Query_Size` fields. In 2,574 records at least one size differs from the absolute difference between its two coordinate fields. Using coordinate differences recovers 41 of the 45 size-filtered totals. The separate X-chromosome summary lacks an accompanying event-detail sheet. [Supplementary tables, dataset 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13626957.1/41586_2026_10932_MOESM3_ESM.zip)

**Published V25 panel.** In the figure, *M. californicus* sits directly above *M. auriculus*. Their public chromosome V25 assemblies contain 17,873,087 and 18,281,028 bp. Aligning the complete deposited sequences with minimap2 2.21 `asm5` and SyRI 1.6.3 produced 320,895 annotation rows. At a 10,000-bp rearrangement threshold plotsr displayed 16 syntenic blocks, one translocation and one inversion. The printed panel contains ten grey syntenic ribbons and two green translocations. Its ruler spans 50 Mb between two ticks. Both chromosome axes start at the zero tick. We admitted a one-to-one match only when its color class agreed and all four endpoints were within 0.02 PDF point (42,096 bp). One ribbon met that criterion, with a maximum error of 26,249 bp. Eleven printed and 17 reconstructed blocks remained unmatched. Historical masking, orientation, chaining and display settings remain unresolved. [M. californicus V25](https://www.ncbi.nlm.nih.gov/nuccore/CM150199.1) · [M. auriculus V25](https://www.ncbi.nlm.nih.gov/nuccore/CM150153.1)

## P109 • Grapevine haplotypes

The grape study reports SyRI 1.6.3 and plotsr 1.0.0 for 27 *Vitis* haplotypes and a *Muscadinia* outgroup. Figure 1c plots chromosome 1. We compared its adjacent WG haplotypes using their complete public chromosome 1 sequences, 26,563,097 and 26,238,467 bp. The reconstructed SyRI table contained 70,007 annotation rows. The original and packaged commands agreed on all four syntenic ribbons. The native and original selections also matched on the separate WG chromosome 19 alignment, with nine syntenic blocks and one duplication from 92,543 annotation rows. [Article and Fig. 1c](https://doi.org/10.1038/s41588-024-01967-5) · [Author assemblies](https://doi.org/10.5281/zenodo.10846425) · [Author repository](https://github.com/zhouyflab/GrapePan/tree/c6d68c14cf5181d8b3f36161eba63e4793b906e9)

**Published chromosome 1 panel.** The authors drew three syntenic ribbons between the WG rows. We paired these in reference order with the three reconstructed intervals at least 10 kb long. A least-squares fit to all six labeled ruler ticks yielded 10.894 PDF points per Mb. The maximum ruler residual was 0.093 point. Rounding this up to 0.10 and allowing another 0.01 point for vector rounding gave a tolerance of 10,098 bp. Eleven of twelve endpoints fell within it. The largest discrepancy was 29,562 bp at the final query endpoint. The reconstructed fourth ribbon covered 3,293 bp on the reference. Original plotsr retains short syntenic blocks at this rearrangement threshold.

**Original `-R` warning.** On the same chromosome 1 input the upstream joining option selected one syntenic block, then exited 1 with `AttributeError: 'float' object has no attribute 'split'`. It wrote no figure. For this dataset, use the standard unjoined selection to inspect the four reconstructed intervals and consult the publisher plot for the historical three. [Original source](https://github.com/schneebergerlab/plotsr/tree/ce7641710f2f76ee6c09e1502a796a17b583f06f)

## Reproduce and restore

Use the original source URLs or restore each object with the generation-qualified command in the reference receipt. Verify its byte count and SHA-256 before staging it under `$REFS` with the recorded filename. The four previously archived WG assembly and chromosome references have their original generation pins. The public receipts contain aggregate statistics. Keep alignments, PDFs and detailed geometry in the caller-selected workspace. [Verified study reference generations](STUDY-REFERENCES.json) · [Existing SyRI reference generations](../syri/REFERENCE-GCS.json)

Set `$TOOLS` to the checkout's `tools/literature/plotsr` directory, `$SYRI_ENV` to the recorded SyRI tool prefix, `$PLOTSR_PY` to the original plotsr 1.0.0 interpreter, and `$FIG_PY` to an interpreter with PyMuPDF 1.22.5 and NumPy. The alignment preparer also requires openpyxl. Supply an existing parent workspace and new output directories.

```bash
python "$TOOLS/study_prepare.py" --references "$REFS" --syri-runtime "$SYRI_ENV" --out "$WORK/prepared"
for key in bat-nearctic grape1 grape; do
    names=(WGT2T_hap1 WGT2T_hap2)
    if [ "$key" = bat-nearctic ]; then names=(mMyoCai mMyoAui); fi
    "$PLOTSR_PY" "$TOOLS/study_run.py" --jar "$OMICS_JAR" --names "${names[@]}" \
        --reference "$WORK/prepared/$key-ref.fa" --query "$WORK/prepared/$key-query.fa" \
        --syri "$WORK/prepared/$key-direct/syri.out" --out "$WORK/validated-$key"
done
cp "$WORK/prepared/bat-workbook.json" "$WORK/P066-WORKBOOK.json"
"$FIG_PY" "$TOOLS/study_figures.py" bat "$REFS/bat-main.pdf" "$WORK/validated-bat-nearctic/inspect/blocks.tsv" "$WORK/P066-FIGURE.json"
"$FIG_PY" "$TOOLS/study_figures.py" grape "$REFS/grape-main.pdf" "$WORK/validated-grape1/inspect/blocks.tsv" "$WORK/P109-FIGURE.json"
"$PLOTSR_PY" "$TOOLS/study_join.py" "$WORK/validated-grape1/genomes.txt" "$WORK/prepared/grape1-direct/syri.out" "$WORK/grape1-original-joined"
python "$TOOLS/study_summary.py" "$WORK" "$WORK/STUDY-COMPARISON.json"
```
