# NicheNet ligand activity

Use a measured receiver gene set and a species-matched ligand–target model to rank candidate ligands by how well their regulatory potential predicts membership in that set. Each ligand is evaluated individually. Its scores describe agreement with the receiver signature. Establishing a causal signal requires independent evidence. McCallum and colleagues used this approach to study astrocyte communication with microglia, neurons and endothelial cells after mouse spinal cord injury. [Study and source data](https://doi.org/10.1038/s41586-025-09887-y) · [NicheNet method](https://doi.org/10.1038/s41592-019-0667-5)

## Run the native workflow

Supply a gene-by-cell expression matrix and a headerless list of measured barcodes for each population. Use the same case-sensitive gene identifiers for expression, gene sets, model and networks. Use a fresh output directory for each command.

```shell
omicsmatic nichenet expressed --expression expression.tsv.gz --cells sender-cells.txt \
    --pct 0.1 --out sender
omicsmatic nichenet expressed --expression expression.tsv.gz --cells receiver-cells.txt \
    --pct 0.1 --out receiver
omicsmatic nichenet candidates --sender sender/expressed.txt --receiver receiver/expressed.txt \
    --enriched sender-markers.txt --lr-network ligand-receptors.tsv \
    --model ligand-target.tsv.gz --out eligible
omicsmatic nichenet activity --model ligand-target.tsv.gz --geneset receiver-markers.txt \
    --background receiver/expressed.txt --ligands eligible/candidates.txt \
    --rank-by pearson --top-ligands 20 --top-targets 250 \
    --receptors receiver/expressed.txt --lr-network ligand-receptors.tsv \
    --weighted-lr weighted-ligand-receptors.tsv --out activity
```

- **Expression.** Each row starts with a unique gene symbol, followed by one measurement for each cell in the header. A cell counts as expressing a gene when its value exceeds zero. Choose a measurement scale on which zero represents absence of detection. Genes detected in at least the requested fraction of selected cells enter `expressed.txt`. The default fraction is 0.1. Selecting cells from multiple groups pools the observations. `detection.tsv` records each numerator and denominator.
- **Sparse input.** Replace `--expression` with `--matrix-mtx matrix.mtx.gz --features features.tsv.gz --barcodes barcodes.tsv.gz` for a 10x gene-by-cell Matrix Market matrix. Duplicate coordinates are summed before counting cells. The default feature key is the symbol. Use `--feature-key id` for unique feature IDs and supply corresponding IDs for the model and lists.
- **Candidates.** The network has tab-delimited `from` and `to` columns for ligand and receptor. The receiver list is required. Use `--sender` to restrict ligands to those detected in the sender, `--enriched` to restrict them to precomputed markers, and `--model` to require a model column. Each pair appears once in `candidate-links.tsv`. The first qualifying edge determines the order of `candidates.txt`.
- **Model and response.** The wide TSV model starts with a target identifier column named `target`, `gene`, or blank. Remaining columns are unique ligand names. Each row contains the regulatory potentials for one unique target. Headerless lists contain one identifier per line. The response contains background entries outside the gene set followed by all gene-set entries. A modeled gene-set entry outside the background contributes a positive. Repeats in a gene set or background contribute repeated observations. `response.tsv` records class and model membership for each entry. Use unique lists for an unweighted comparison.
- **Activity.** `activities.tsv` reports AUROC, trapezoidal area under the precision–recall curve, that area minus the modeled positive fraction, and Pearson correlation. Tied predictions enter at the same threshold. The PR curve starts at recall zero and precision one. Ranking defaults to corrected AUPR. The example selects Pearson to examine the metric in the spinal-cord figures. Ligands with equal scores receive the same minimum rank and retain input order. A constant model column yields an undefined Pearson value shown as `NA`. Without `--top-ligands`, links are calculated for all candidates. A specified limit includes finite-score ties at its boundary.
- **Links.** For each selected ligand, the top-target cutoff is calculated across its entire model column before intersecting with the receiver gene set. All weights tied at the cutoff qualify. Results follow model row order. A ligand without a qualifying target yields a row with `NA` target and weight. Optional receptor links require all three receptor arguments. Each matching record in the weighted table contributes its original weight and order. The unweighted network supplies eligible pairs. [Original software](https://github.com/saeyslab/nichenetr/tree/f9906f3a51ddc09405a04ece9de375688e03facb) · [Released model and networks](https://doi.org/10.5281/zenodo.7074291)

## Run the original R implementation

`omicsmatic nichenet original --help` lists the options for the upstream nichenetr 2.2.0 package. Supply the same gene set, background and ligand list. This command also accepts the original model and network RDS files. Use `--rscript` and `--r-library` for a separately installed R and package library. [Original runtime and validation](ORIGINAL.md)

## What was verified

On public healthy human blood data, two cell-type comparisons supplied 41 and 35 candidate ligands. Across four choices of ranking metric, native Java reproduced every upstream rank, 485 target-link rows and 116 receptor-link rows. The largest absolute difference in any activity score was 1.34 × 10⁻¹⁵. The direct R analysis used a human model with 33,354 target genes and 1,226 ligands. The native benchmark retained every target and the union of 51 measured candidate ligand columns. [Numerical comparisons](NATIVE-COMPARISON.json) · [Tested Java and R sources](BUILD.json)

Independent counts from the measured 2,638-cell matrix confirmed detection frequencies for 11,505 genes. With a 10% threshold, 1,573 genes qualified in 342 B cells, 1,923 in 480 CD14-positive monocytes, and 1,798 when both populations were pooled. The dense and sparse B-cell inputs gave identical classifications. [Observed-data checks](NATIVE-COMPARISON.json) · [Result recovery](NATIVE-RETENTION.json)

## Interpreting the published figures

The P005 spinal-cord study releases 85 ligand rows across four comparisons. It names NicheNet without its version and omits the exact receiver-expression lists. Six of eight literal Pearson values in the Figure 2h workbook are about ten times the value suggested by the figure’s color scale. An independent comparison across 7,191 genes also found conflicting white-matter sender labels in two workbooks. Both label readings recover all eight published candidates but yield different candidate pools. The paper-specific record preserves both readings and identifies the inputs and settings for each reconstruction. [Paper audit](PAPERS.md) · [Figure 2h checks](STUDY-FIGURE.json) · [Sender-label comparison](STUDY-SENDERS.json)

For the original NicheNet methods paper, all 524 published head-and-neck tumor activity scores agreed with the historical source at numerical precision. Fourteen other public benchmark contrasts gave recomputed target AUROCs 0.000776–0.0476 away from the published values. The matching tumor analysis and the outstanding benchmark differences are documented separately. [Methods-paper comparison](REVIEW.md)

## Warnings and recovery

**Exit 3 means the analysis was skipped.** Restore the named input file or install the required R runtime and select its location. **Exit 2 means the analysis failed.** Check the reported input, flags, model dimensions and identifier matches. Activity requires both classes and at least three modeled observations. Inspect `WARNINGS.md` and `analysis-status.json` in the run directory and retry in a new directory. Completed runs can also carry warnings for unmapped genes, undefined Pearson values or empty link sets.
