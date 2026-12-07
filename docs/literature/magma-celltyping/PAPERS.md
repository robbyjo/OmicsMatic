# P035 · Cell-type enrichment across psychiatric factors

Grotzinger and colleagues studied GWAS summary statistics for 14 psychiatric disorders. They used MAGMA.Celltyping 2.0.15 to test whether genes expressed preferentially in brain cell populations carried stronger genome-wide association signals for psychiatric factors. The published cell-type tables show the schizophrenia/bipolar (SB), internalizing (Int) and hierarchical p-factor. The authors analyzed GWAS factor association signals and excluded the Q-SNP heterogeneity statistics from this step. [Paper and methods](https://doi.org/10.1038/s41586-025-09820-3) · [PGC v1 factor releases](https://doi.org/10.6084/m9.figshare.30359017.v1)

The 75 released fetal comparisons are available in full. The original Polioudakis labels were recovered for all 33,976 cells. A fresh fit still requires the full expression matrix or the authors’ cell-type reference. [Fetal source audit and recovery](FETAL.md)

## What the original supplementary tables establish

Each entry supplies a separately FDR-adjusted MAGMA P value, a separately FDR-adjusted expression-weighted cell-type enrichment (EWCE) P value and their reported arithmetic mean. EWCE compared selected genes to 100,000 permuted gene lists. MAGMA used genome-wide gene associations and a European 1000 Genomes LD reference. The paper describes correcting within dataset and brain region. Its table footnotes specify two-sided tests. The combined quantity is a descriptive average of adjusted P values. [Tables 48 and 49 in the original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx)

| Original table | Atlas cell-type entries | Factor comparisons | MAGMA below 0.05 | EWCE below 0.05 | Both below 0.05 | Published average below 0.05 |
|---|---:|---:|---:|---:|---:|---:|
| 48 · fetal | 25 | 75 | 43 | 13 | 13 | 19 |
| 49 · adult | 45 | 135 | 54 | 5 | 4 | 4 |

The two source tabs are named `Suppl. Table 48` and `Supp. Table 49`. All 210 factor-specific keys are unique and have values for both methods. The native averaging command reproduced all 210 decisions at 0.05 from the separately published values. The largest absolute differences from the authors’ rounded averages were 0.00065 in fetal and 0.00069 in adult entries. The workbook itself gives genomic and clinical context for all cell populations. [Source table audit](STUDY-TABLES.json) · [MAGMA inputs](STUDY-MAGMA.tsv) · [EWCE inputs](STUDY-EWCE.tsv) · [Published averages](STUDY-PUBLISHED.tsv) · [Packaged native comparison](NATIVE-STUDY.json)

## Independent gene-level analysis of the six public factor GWAS

We ran original MAGMA 1.10 with the source factor association P values, strand-aware boundaries of 35 kb upstream and 10 kb downstream using NCBI37.3, and the 503-person European 1000 Genomes reference. The archived inputs include the original GWAS, publications, coordinate file and LD archive. The PGC README supplies the implied factor sample sizes for downstream analyses. [PGC data and README](https://doi.org/10.6084/m9.figshare.30359017.v1) · [European reference panel](https://zenodo.org/records/24716621) · [NCBI37.3 gene definitions](https://github.com/cadeleeuw/MAGMA/blob/dbaa4ff9e17853a1a82131666e5a1549b28a9baf/auxiliary/NCBI37.3.gene.loc)

| Genetic factor | Implied sample size in PGC release | Genes passing 0.05/17,393 |
|---|---:|---:|
| Compulsive | 54,100 | 45 |
| Schizophrenia/bipolar | 127,202 | 430 |
| Neurodevelopmental | 84,760 | 4 |
| Internalizing | 1,637,337 | 351 |
| Substance use | 313,395 | 55 |
| Hierarchical p | 2,168,621 | 521 |

All six GWAS files had the same 2,795,800 unique variant IDs in the same order. Every rsID matched its GRCh37 chromosome and position in the original European reference. MAGMA tested 17,393 genes for each factor. The table counts genes passing a Bonferroni threshold separately within each factor. The twelve full gene association and gene LD files were compressed, read back, and matched to their originals in the authorized private analysis directory. [Gene runs](STUDY-GENES.json) · [All-variant build and gene audit](STUDY-GENE-AUDIT.json) · [Private file locations and checksums](STUDY-RETENTION.json)

**Original MAGMA sample-size display.** The gene files record the supplied sample sizes. For 16,681 genes in the linear cell-type regressions, MAGMA 1.10 printed 92,477 for Internalizing and 108,808 for p. Both match the rounded result of adding the per-gene sample sizes in a signed 32-bit accumulator and dividing by the gene count. SB correctly printed 127,202. In a diagnostic copy for each of these three factors, we retained the original gene Z scores and LD entries and changed only the uniform sample-size field to 5,000. MAGMA printed 5,000 for each control. Every regression row and every other output line remained byte-identical across these 30 fits. Use the PGC README and `.genes.out` to identify factor N. [Controlled three-factor comparison](STUDY-N-HEADER.json)

## Reanalysis of adult non-neuronal cells

Table 49 includes ten non-neuronal superclusters from the Siletti adult-human brain atlas, pooled across brain regions. The authors of that atlas released mean expression by cluster, a typed cluster taxonomy, and the number of cells in each cluster. We joined all 461 original cluster IDs to the taxonomy, checked their cell counts, and recovered all ten Table 49 non-neuronal labels. They cover 79 clusters and 888,263 of the original 3,369,219 cells. Oligodendrocytes account for 490,246 cells, astrocytes for 155,025 and committed oligodendrocyte precursors for 4,720. [Original atlas data and cluster taxonomy](https://github.com/linnarsson-lab/adult-human-brain/tree/2b5aa12dffb8cc1bcb3979c409cb6ac907546b2e) · [Cell counts and preparation](STUDY-SILETTI.json)

We weighted cluster means by cell count within each supercluster, then divided each gene’s supercluster means by their sum to calculate specificity across the ten cell types. Of 59,480 expression features, we excluded 1,175 rows with ambiguous or blank symbols and 12,010 with zero expression across the selected cells. MAGMA.Celltyping’s historical map retained 21,435 Entrez genes from the 46,295 remaining unique positive-expression symbols. From this observed expression matrix, the packaged Java command and original MAGMA.Celltyping 2.0.15/EWCE 1.16.0 produced byte-identical 40-bin covariates and top-decile marker sets. [Native preparation](STUDY-SILETTI.json) · [Independent original R verification](STUDY-SILETTI-R.json)

The reanalysis used three models for each factor. The historical linear wrapper tests for a positive association with specificity. The two-sided sensitivity uses the table footnotes’ stated direction. The original unconditioned top-decile wrapper tests competitive enrichment of the marker set. MAGMA applies its internal gene size, gene density, inverse minor-allele count and the logarithms of all three. The linear regressions used 16,681 genes with both gene results and specificity. For the reported three factors we applied Benjamini–Hochberg correction over the 30 tested factor–cell combinations.

| Two-sided Siletti analysis | Published adjusted P | Reanalysis adjusted P |
|---|---:|---:|
| Oligodendrocyte precursor · SB | 3.32 × 10⁻¹⁵ | 6.03 × 10⁻¹¹ |
| Oligodendrocyte precursor · Internalizing | 3.19 × 10⁻⁸ | 2.05 × 10⁻⁴ |
| Oligodendrocyte precursor · p-factor | 1.40 × 10⁻¹¹ | 1.31 × 10⁻⁶ |
| Microglia · SB | 0.000619 | 0.520 |
| Microglia · Internalizing | 0.00883 | 0.986 |
| Microglia · p-factor | 0.000442 | 0.607 |

Fourteen of the 30 original MAGMA adjusted P values were below 0.05. The two-sided reanalysis found 15 below 0.05 and reproduced eight of the original 14. Six were significant only in the published results and seven only in the reanalysis. The source-default positive-direction regression shared eight original calls, and the marker-set analysis shared three. Oligodendrocyte precursors met the threshold for all three factors in the original and the two-sided fits. The original microglial associations failed to reach the threshold in the new fits. [All factor, cell, model and FDR-family results](STUDY-ASSOCIATIONS.tsv) · [Summary agreement](STUDY-ASSOCIATIONS.json)

**Interpretation limit.** The authors’ exact cell-type data objects, expression filtering and grouping scripts were unavailable. The public spreadsheet gives adjusted P values without raw test statistics or regression coefficients. We could compare the published decisions with a new run using the original factors, source atlas observations and package settings. The study’s exact MAGMA inputs, FDR family and EWCE permutations would be required to recreate all five reported atlases from source.

## Reproduction and recovery

The reference receipt contains 17 immutable GCS generations covering 1,335,122,276 bytes. It includes the upstream URL, exact length, SHA-256, GCS checksums, complete generation readback and a per-file restore command. Source MD5 checks are included where released. The reusable references are under `gs://fhs-data/joehanes/omicsmatic/references/magma-celltyping/p035-v1/`. [Reference inventory and restore commands](STUDY-REFERENCES.json)

Run from a fresh study directory. Supply the historical MAGMA 1.10 binary, the packaged Java JAR and the upstream gene map as described in the native command guide. Python 3.11 or newer, NumPy 2.2.6, h5py 3.14.0 and openpyxl 3.1.5 support the analysis scripts. The R comparison takes an R library containing the historical package and EWCE. [Native commands and map export](NATIVE.md) · [Original R runtime](ADAPTER.md)

```sh
study=/path/to/OmicsMatic/tools/literature/magma-celltyping
python3 "$study/study_inputs.py" --refs refs --out sources.json
python3 "$study/study_tables.py" --book refs/41586_2025_9820_MOESM3_ESM.xlsx --out tables
python3 "$study/study_genes.py" --refs refs --work genes --magma "$MAGMA" --out genes.json
python3 "$study/study_siletti.py" --refs refs --paper tables/STUDY-MAGMA.tsv --gene-map gene-map.tsv --jar "$JAR" --work siletti --out siletti.json
Rscript --vanilla "$study/study_siletti_check.R" "$RLIB" siletti/specificity.tsv siletti/prepared siletti-r.json
python3 "$study/study_associations.py" --genes genes --prepared siletti/prepared --magma "$MAGMA" --paper tables/STUDY-MAGMA.tsv --work associations --out associations.json --table associations.tsv
python3 "$study/study_n_header.py" --genes genes --prepared siletti/prepared --magma "$MAGMA" --models associations --work n-control --out n-header.json
python3 "$study/study_gene_audit.py" --refs refs --genes genes --out gene-audit.json
```
