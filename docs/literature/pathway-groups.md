# Pathway enrichment and grouping

[Study P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) reports Metascape enrichment of spatial and bulk expression contrasts. This Java command uses published overrepresentation and clustering methods on a measured universe and a supplied GMT release. The publication gives no exact historical server snapshot. Record the release with its SHA-256 from the manifest.

## Prepare one measured table

Include **all genes tested** in each group, one row per group and gene, with tab-separated UTF-8 columns in the order shown. Each group defines an independent comparison. Match identifiers exactly, including case.

| Profile | Columns | Selection |
| --- | --- | --- |
| `geomx` | group, gene, log2_fc, p | Raw P < 0.05, split by sign, following the study figure legends. |
| `geomx-display` | group, gene, log2_fc, p | Also require absolute log2 fold change > 0.5. This checks the authors’ display categories separately. |
| `bulk` | group, gene, log2_fc, padj | Adjusted P < 0.05 and absolute log2 fold change > 0.5. Supply precomputed adjusted values. |
| `hits` | group, gene, selected | Use 1 for a selected gene and 0 for every other measured gene. |

For the published DF minus R contrast, positive indicates higher expression in DF and negative indicates higher expression in R. A selected expression record with no direction fails the calculation. Blank probabilities and repeated gene keys also fail.

Use one line per GMT term with a unique name, a description field (possibly empty) and at least one member. Separate fields with tabs. Avoid duplicate members and the pipe delimiter in identifiers. Use `--gmt -` for a UTF-8 stream.

```sh
java -jar omicsmatic-0.4.1.jar pathway-groups enrich --profile geomx --input measured.tsv --gmt Reactome_2022.gmt --out analysis
```

## Read the results

1. Check `genes.tsv` and `summary.tsv` for selection, direction and denominator. The universe includes measured genes absent from all terms. The default maximum set size is 799 before intersection. Every remaining set counts as a test, including sets with no overlap.
2. Inspect `terms.tsv`. For a set with K measured genes in a universe of N and n selected genes, the one-sided hypergeometric probability is Pr(X ≥ observed overlap). Fold enrichment divides the observed overlap by nK/N. Zero hits yield P = 1 and a fold field of 0, including when the expectation is zero.
3. Use `q_all` for Benjamini–Hochberg correction across all tested terms per group and direction. Default filters require at least three hits, fold ≥ 1.5 and raw P ≤ 0.01. The separate `q_retained` ranks just the retained terms with a floor of 10⁻¹⁰⁰ on P, using the full number of tests as the multiplier. Unretained terms have `NA` for that field and group assignments. Review multiple testing before drawing conclusions.
4. In `groups.tsv`, each group of related terms has a representative chosen by lowest P, then greatest fold, then term name. Clustering uses hit membership across selected genes. Divide the count of disagreements by the expected count under independent membership plus 10⁻¹⁰. This gives the dissimilarity used for average linkage, with a default cut at 0.70. Equal distances prefer the previous neighbor and then GMT order among active clusters. Merges retain the larger index. Preserve input order when comparing ties.

Adjust defaults with `--max-size`, `--min-overlap`, `--min-fold`, `--max-p` and `--similarity`. The last sets minimum similarity, one minus the cut distance. For more than 6,000 retained sets per comparison, narrow the analysis before clustering. The condensed distance matrix requires quadratic memory.

**SKIP3** means a measured table or GMT file is unavailable. Restore the input and use a fresh output directory. **FAIL2** means malformed input, invalid options or a calculation error. Read the diagnostic and any `WARNINGS.md`, fix the named issue and retry. Empty results with exit 0 prompt a check of identifiers, thresholds and direction.

## Reproduce the spatial checks

[Zhou et al., Nature Communications 10, 1523 (2019)](https://doi.org/10.1038/s41467-019-09234-6) describe the method. [Public MSBio calculations](https://github.com/data2code/msbio/tree/604af374b8685d1bdd8150bd6e0da2a606711fce) informed the size filter, correction convention and numerical handling of kappa. The Java implementation independently computes these quantities. The linkage convention follows [SciPy](https://github.com/scipy/scipy/blob/v1.15.3/scipy/cluster/_hierarchy.pyx).

Use a Python environment with SciPy, NumPy and openpyxl. The [verifier](pathway-groups/verify.py) checks SHA-256 before using the public workbooks and Enrichr libraries. It joins [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/41586_2026_10954_MOESM3_ESM.xlsx) to the [authors’ workbook](https://github.com/pulmed/PLA2G2D-in-tumour-draining-lymph-nodes-regulates-anti-tumour-immunity/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/files/DSP/LMM_DFxR.xlsx) by gene, subset and contrast. Row order differs for CD68. Across 31,509 records the two selection rules yield 980 and 670 hits respectively.

```sh
python docs/literature/pathway-groups/verify.py --java JAVA_EXE --jar JAR_FILE --out NEW.json --go
```

| Public library | Raw P selection, retained terms / clusters | Display selection, retained terms / clusters |
| --- | ---: | ---: |
| Reactome 2022 | 159 / 25 | 44 / 20 |
| GO Biological Process 2023 | 147 / 57 | 142 / 50 |

Totals sum six comparisons per cell in this table. All 24 partitions matched SciPy with the supplied order. Reversing GO terms changed membership in three CD68 comparisons, including one change from 21 to 22 clusters. The checks cover gene selection and independent enrichment. The historical Metascape run and original bulk expression results remain unverified.
