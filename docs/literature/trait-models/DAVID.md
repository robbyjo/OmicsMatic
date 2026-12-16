# DAVID enrichment and saved report checks

Use `david chart` to test gene–term enrichment, `david cluster` to group terms by gene membership or `david rescore` to recompute statistics from counts. The first two need a defined background, a matching gene identifier system and a dated annotation table. The third works with published margins. The two `*-original` readers run the Bioconductor client locally on saved exports. **None of these checks submitted gene lists or reran the historical DAVID server.**

## Warnings and recovery

| Result | Action |
| --- | --- |
| **Skipped · exit 3** | Restore a missing input, or install the compatible RDAVIDWebService runtime below and pass its `Rscript`. If installation is prohibited, leave that analysis skipped. Both missing-input and absent-runtime checks returned 3. |
| **Failed · exit 2** | Malformed chart and cluster reports failed. Check the tab-separated headers, field count and grouping against the original export. Use a new output directory. |
| **Completed with warnings · exit 0** | Read `WARNINGS.md` and `analysis-status.json`. Empty reports, restored terminal separators and a nonnumeric reported probability were tested. An empty table or an `NA` probability does not establish absence of enrichment. |
| **Incomplete family** | Partial reports keep recalculated multiple-testing corrections as `NA`. Use `--complete-family true` only when every positive-hit term for each category is present. Published adjusted values remain available through the original readers. |

## Apply the commands

Use one resolved identifier per line for `genes.txt` and `background.txt`. Supply a tab-separated table with `category`, `term` and `gene` for chart and cluster. For rescore use `category`, `term`, `count`, `list_total`, `pop_hits` and `pop_total`. Enter the validated number of mapped genes for `--mapped-total` when available. This denominator is separate from category-specific annotation coverage.

```bash
java -jar "$JAR" david chart --genes genes.txt --background background.txt \
  --annotations annotations.tsv --out chart
java -jar "$JAR" david cluster --genes genes.txt --background background.txt \
  --annotations annotations.tsv --out clusters
java -jar "$JAR" david rescore --input margins.tsv --out rescored
java -jar "$JAR" david read-chart-original --input exported-chart.txt \
  --rscript "$RSCRIPT" --out imported-chart
java -jar "$JAR" david read-clusters-original --input exported-clusters.txt \
  --rscript "$RSCRIPT" --out imported-clusters
```

## What the papers support

### [P098 · Group 4 medulloblastoma](https://doi.org/10.1038/s41588-026-02745-1)

[Tables 5 and 6](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02745-1/MediaObjects/41588_2026_2745_MOESM4_ESM.xlsx) contain 666 submitted symbols and 370 biological-process term occurrences across 53 clusters. The original client read a report reconstructed from the deposited fields. Java rescored 362 distinct terms while retaining all 370 assigned memberships. These checks preserve the authors’ grouping. Historical cluster discovery remains unverified.

**Four cluster scores disagree.** At tolerance 10⁻¹⁰, 49 reported scores equal the negative mean log₁₀ of member probabilities, following the [DAVID definition](https://davidbioinformatics.nih.gov/documentation/tools/tech-clustering.html). Ranks 1, 6, 8 and 10 differ. For example, rank 1 gives 25.7305 from the reported probabilities versus 28.0924 in the workbook. The ten [Figure 2j](https://www.nature.com/articles/s41588-026-02745-1.pdf) bars agree with the workbook within 0.001. The figure supports the reported scores without resolving their provenance.

**The exact historical annotation release remains uncertain.** The article names DAVID 6.8. Its [retired GO snapshot](https://davidbioinformatics.nih.gov/documentation/tools/kbUpdate.html) dates to April 2016. Table 6 contains [GO:0140694](https://www.ebi.ac.uk/QuickGO/term/GO:0140694), introduced in August 2021. EASE probabilities agree within 10⁻⁷ log₁₀ units for 183 of 370 term occurrences, corresponding to 179 of 362 distinct terms. Keep those discrepancies visible when interpreting imported scores.

For an independent sensitivity check we used direct biological-process annotations from `org.Hs.eg.db` 3.23.1. Exact unique symbol matching resolved 613 of 666 symbols. Of those, 561 had direct annotations. The annotated background contained 18,842 genes. All 2,619 positive-hit terms and 5,850 query memberships were checked independently. The cutoff of at least three hits and EASE ≤ 0.01 retained 62 terms. Eight of 1,891 pairwise comparisons passed the grouping criteria, producing one three-term cluster. Direct annotations and a newer background address a different question from the paper’s all-level GO analysis.

### [P103 · developmental-disorder genes](https://doi.org/10.1038/s41588-025-02400-1)

[Supplementary Table 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/41588_2025_2400_MOESM3_ESM.xlsx) joins 1,055 terms across four groups. It provides 1,678 scored rows and 2,542 zero-count cells without reported probabilities. We preserved the blanks. The offline reader reproduced 21,814 deposited fields and Java reproduced all 1,678 reported fold enrichments.

| Group | Scored biological process | Scored molecular function | Mapped denominator inferred from percentages |
| --- | ---: | ---: | ---: |
| Known in literature | 936 | 40 | 2,230 |
| Known in cohort | 409 | 24 | 280 |
| Novel de novo | 135 | 22 | 124 |
| Novel whole exome | 95 | 17 | 203 |

For the known literature group, a deposited Benjamini value below 0.05 and at least 10% representation selects 49 biological-process and nine molecular-function terms. A separate boundary check gives the same 58 terms at either 223 or 224 genes. The denominator 124 inferred from the novel de novo percentages differs from the 123 distinct symbols visible in that group’s reported terms.

**The deposited probabilities vary in how well they agree with a recalculation.** Of 1,678, 1,144 match the reduced upper tail, 114 match the reduced point mass and 420 match neither at relative tolerance 10⁻⁸. The exact annotation release, full testing families and the [Figure 6d](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/PMC12695638.1.pdf) aggregation and bootstrap inputs remain unresolved. All eight bars were measured directly from the PDF. A sensitivity calculation using the log₁₀ ratio of mean term frequencies differed from the bars.

### [R020 · human neural organoids](https://doi.org/10.1038/s41586-024-08172-8)

Extended Data Fig. 8i compares enrichment for up- and downregulated genes with and without covariates. It shows terms passing raw P < 0.05 in both corresponding sets. The [authors’ cortical notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig3_DE_to_primary/single_cell_cortical_DE_to_primary.ipynb) reads four external charts. Its saved preview at zero-based cell 271 contains complete count margins for the first five covariate-adjusted upregulated rows. We read only the notebook text and saved outputs.

The displayed percentages imply 121 mapped genes, of which 66 were counted in this category. On all five rows, the Java EASE probability, fold enrichment and percentage matched the printed precision. Gene lists are abbreviated. These 15 checks do not verify the four complete charts, term selection across models or plotted effects. Those require the original chart files, submitted gene lists, background and matching annotation release.

## Independent checks

The [aggregate results](DAVID-RESULTS.json) record the scope and input hashes. For each of 2,045 rescored term rows across these three studies, an independent calculation used integer binomial coefficients to check the Fisher upper tail, EASE upper tail and probability at the reduced boundary. It rounds only the final ratios. All 6,135 probabilities agreed with Java at relative tolerance 10⁻⁸ and an absolute floor of 10⁻³⁰⁰. Comparisons to historical publication values are reported separately above.

For P098 and P103, base R provided an additional check and RDAVIDWebService 1.28.0 supplied the original chart and cluster constructors. The package checks also include four archived DAVID example reports, the published fuzzy clustering example and seven reader diagnostics. The study cases, examples and missing-runtime check ran on both final JARs.

## Reproduce the checks

Use a private analysis directory. Set `REPO` to the absolute repository path, `JAR` to the selected OmicsMatic JAR and `SHA` to its expected SHA-256. Use Java 21, Python 3.12 with PyMuPDF 1.26.7 and the historical R 4.0.5 client. Keep Python assertions enabled. The [Linux x86-64 lock](../../../tools/literature/david/rdavidwebservice-linux-64.lock) supports installation into a fresh environment where permitted.

```bash
set -eu
umask 077
S="$REPO/tools/literature"
D="$S/trait_models"
micromamba create -y --prefix "$PWD/rdavid" --file "$S/david/rdavidwebservice-linux-64.lock"
RSCRIPT="$PWD/rdavid/bin/Rscript"
"$RSCRIPT" --vanilla -e 'print(packageVersion("RDAVIDWebService"))'
mkdir -p inputs/P098 inputs/P103 inputs/ORIGINAL
```

Place the unmodified files below in `inputs`. Check the [recorded digests](DAVID-RESULTS.json) before using them. The [Bioconductor source](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.12/bioc/src/contrib/RDAVIDWebService_1.28.0.tar.gz) supplies two chart and two cluster examples. Extract each matching `.tab.tar.gz` from `RDAVIDWebService/inst/files` into `inputs/ORIGINAL` to obtain the four plain reports. Preserve their original encoding and separators.

| File | Source |
| --- | --- |
| `P098/supp.xlsx` | [Supplementary workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02745-1/MediaObjects/41588_2026_2745_MOESM4_ESM.xlsx) |
| `P098/paper.pdf` | [Publisher PDF](https://www.nature.com/articles/s41588-026-02745-1.pdf) |
| `P103/41588_2025_2400_MOESM3_ESM.xlsx` | [Supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/41588_2025_2400_MOESM3_ESM.xlsx) |
| `P103/PMC12695638.1.pdf` | [Article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/PMC12695638.1.pdf) |
| `ORIGINAL/functionalAnnotationChartReport{1,2}.tab` and `ORIGINAL/termClusterReport{1,2}.tab` | RDAVIDWebService example files |
| `ORIGINAL/DAVID_clustering_example.doc` | [DAVID worked example](https://davidbioinformatics.nih.gov/helps/DAVID_clustering_example.doc) |

For the newer annotation sensitivity check, set `SQLITE` to the extracted `org.Hs.eg.sqlite` from [org.Hs.eg.db 3.23.1](https://bioconductor.org/packages/3.23/data/annotation/html/org.Hs.eg.db.html). Use the pinned database and source symbol digests in the results file. The provenance command requests public annotation history only. If the live metadata changes, compare its dates and digest to the qualified copy before interpreting the result.

```bash
python3 "$S/david_p098_extract.py" inputs/P098/supp.xlsx source-tables
python3 "$S/david_p098_provenance.py" source-tables/terms.tsv \
  inputs/P098-ANNOTATION ontology.json --fetch
python3 "$S/david_native_human.py" prepare --sqlite "$SQLITE" \
  --symbols source-tables/genes.txt --release "org.Hs.eg.db 3.23.1" \
  --output inputs/NATIVE-HUMAN
python3 "$D/david_replay.py" --inputs inputs --jar "$JAR" --expected-sha256 "$SHA" \
  --rscript "$RSCRIPT" --out replay
python3 "$D/david_integer.py" replay
python3 "$D/david_r020.py" --fetch --jar "$JAR" --expected-sha256 "$SHA" --out r020
```

The last command reads the pinned notebook into memory without executing cells. For offline use replace `--fetch` there with `--notebook /path/to/single_cell_cortical_DE_to_primary.ipynb`. Read `replay/integer-check.json` and `r020/summary.json` for the independent checks. The per-study folders hold the saved term fields, independent R results, chart comparisons and diagnostic logs.
