# P035 · Expression-weighted cell-type enrichment across psychiatric factors

Grotzinger and colleagues used EWCE 1.16.0 to ask whether genes mapped from psychiatric factor loci had unusually high expression specificity in brain cell populations. They compared each list with 100,000 random gene sets of the same size. The paper reports false-discovery-rate (FDR) adjustment across cell types and gene lists within a dataset and brain region. [Article and methods](https://doi.org/10.1038/s41586-025-09820-3) · [Original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx)

## Target genes and published results

The gene assignments are in **Supplementary Tables 46 and 47**. The Methods text also points to Tables 40 and 41, which contain cross-disorder GWAS locus results. Table 46 contains 715 distinct fetal gene labels and Table 47 contains 572 distinct adult labels, matching the paper’s reported totals. These lists include genes assigned by direct promoter/exon overlap or via eQTL or chromatin contacts with variants overlapping stage-specific regulatory regions. The authors filtered on positive expression in the corresponding tissue. [Recovered variant-to-gene membership counts and source Ensembl IDs](STUDY-TARGETS.tsv) · [Per-factor source counts](STUDY-INPUTS.json)

| Published factor | Fetal target labels | Adult target labels | Adult symbols found in reconstructed atlas |
|---|---:|---:|---:|
| Schizophrenia/bipolar (SB, F2) | 281 | 230 | 191 |
| Internalizing (Int, F4) | 220 | 199 | 173 |
| Hierarchical p-factor | 180 | 136 | 125 |
| SB heterogeneity (F2_Q) | 56 | 38 | 31 |
| Internalizing heterogeneity (F4_Q) | 88 | 71 | 66 |

**Two source gene symbols became Excel dates.** Stable Ensembl IDs in the same records resolve the fetal date entries to MARCHF5 and SEPTIN3. Three adult F4 rows store 3 September 2023 for ENSG00000100167, which the source expression atlas labels SEPTIN3. The primary tests preserve the date as a literal source value and report it as unmatched. A separate adult F4 sensitivity restores SEPTIN3 from its Ensembl ID and includes 174 matched genes. The exact raw cells, record counts, source factor and atlas symbol are retained. [Typed source audit](STUDY-INPUTS.json)

Tables 48 (fetal) and 49 (adult) give EWCE- and MAGMA-adjusted probabilities separately. Of the 210 printed factor–cell combinations, 13 of 75 fetal and 5 of 135 adult EWCE values are below 0.05. The original tables contain the three factors, while the two heterogeneity lists also have published target genes. The complete set used in each original FDR correction is unspecified. The mean of the two methods’ adjusted P values used in the main text has its own separate implementation and audit. [All 210 EWCE values](../magma-celltyping/STUDY-EWCE.tsv) · [Published mean audit](../magma-celltyping/PAPERS.md)

## Reanalysis of the ten adult Siletti non-neuronal groups

The ten non-neuronal superclusters in Table 49 cover 888,263 nuclei in 79 of the Siletti atlas’s 461 clusters. We recovered their measured gene-expression profiles by weighting the original cluster means by their cell counts. Within each gene, each supercluster’s mean was divided by the sum of the ten means. This yielded 46,295 unambiguously named, expressed genes. The reconstructed specificity matrix has SHA-256 `b47e5f0e50b27b37cb3677a31841b474550f692d36d26c28eacd428cf80b3842`. [Siletti original data](https://github.com/linnarsson-lab/adult-human-brain/tree/2b5aa12dffb8cc1bcb3979c409cb6ac907546b2e) · [Cell counts and expression preparation](../magma-celltyping/STUDY-SILETTI.json)

The authors describe random background genes and equal set sizes. The exact background and seed were unavailable. We tested all 46,295 expressed symbols and, separately, the historical package’s default human HomoloGene background. That default returns 19,129 genes, of which 17,182 have expression in the reconstructed matrix. An explicit background, one R core, the Mersenne-Twister generator with rejection sampling, seed 1, and 100,000 draws per list make each comparison reproducible. The three tissue-factor lists were tested intact. Additional runs tested the two source heterogeneity lists, the original spreadsheet date sensitivity and the two non-hierarchical factor lists with p-factor genes removed. The paper explicitly describes removal of overlapping p-factor genes in the GO analysis. [Exact reported lists, retained and unmatched symbols](STUDY-INPUTS.json) · [Generation-pinned background](STUDY-REFERENCES.json)

**The source package and the table footnotes describe different tails.** EWCE 1.16.0 counts the fraction of random sums at least as large as the observed specificity sum. A probability of zero means zero exceedances among 100,000 random lists. The supplementary footnotes call the EWCE P values two-sided. The comparison preserves the original executable’s upper-tail test. The primary analysis disables gene length/GC matching, uses the already prepared human symbols, and resets the seed for each list. Only a source analysis script or the original permutations could establish how the paper handled these settings. [Original package](https://bioconductor.posit.co/packages/3.21/bioc/html/EWCE.html) · [Paper methods and original tables](https://doi.org/10.1038/s41586-025-09820-3)

| Published EWCE association | Published FDR | All expressed genes, raw P / FDR | Historical default background, raw P / FDR |
|---|---:|---:|---:|
| Internalizing · Bergmann glia | 0.0384 | 0.10957 / 0.41089 | 0.08927 / 0.44635 |
| p-factor · oligodendrocyte precursors | 0 | 0.04492 / 0.19251 | 0.00004 / 0.00120 |

The FDR columns use Benjamini–Hochberg over all 30 displayed factor–cell combinations. With the historical default background, the p-factor precursor association crossed 0.05 and was supported by four bootstrap exceedances. The Internalizing association with Bergmann glia remained above 0.05. With the larger background, neither published association crossed 0.05 and five other cell–factor combinations did. The analyses use the original public target assignments and atlas measurements. The original cell-type objects, background list, permutations, and exact hypothesis families would be needed to reproduce all five atlases. [All cell-specific comparisons](STUDY-RESULTS.tsv)

The original R package and packaged Java implementation returned identical empirical P values for all 110 list–cell combinations. Across eleven analyses with 100,000 draws each, 10,997,257 of 11,000,000 cell-specific bootstrap sums matched exactly. The largest absolute difference was 7.11 × 10⁻¹⁵. An independent calculation also verified the native grouped adjustment across 170 tests in five reanalysis families. Including the two heterogeneity lists changed the number of significant associations among the original 30 comparisons from five to four. Correcting the adult spreadsheet date or removing p-factor genes from the other two lists left those five significance calls unchanged. The full R replicate tables and per-list results are retained on the private analysis host. [Full numerical comparison and family definitions](STUDY-COMPARISON.json) · [Private output inventory and checksums](STUDY-RETENTION.json)

## Reproduction

The analysis used openpyxl 3.1.5, h5py 3.14.0, NumPy 2.2.6, R 4.6.2, EWCE 1.16.0, orthogene 1.18.1 and homologene 1.4.68.19.3.27. Four previously archived P035 sources were re-read from their pinned GCS generations. The historical human background is a fifth verified object. The receipt supplies a restore command and complete SHA-256 per object. [Sources, generations and restoration](STUDY-REFERENCES.json)

```sh
study=/path/to/OmicsMatic/tools/literature/ewce
paper=/path/to/OmicsMatic/docs/literature/magma-celltyping/STUDY-EWCE.tsv
OPENBLAS_NUM_THREADS=2 python3 "$study/study_prepare.py" --refs refs --paper "$paper" --work inputs --targets targets.tsv --out prepared.json
Rscript --vanilla "$study/study_background.R" "$RLIB" inputs/homologene-background.txt background.json
for case in adult_F2 adult_F4 adult_Hier adult_F2_Q adult_F4_Q adult_F4_ensembl_date_sensitivity adult_F2_minus_Hier_sensitivity adult_F4_minus_Hier_sensitivity
do
  Rscript --vanilla "$study/study_original.R" "$RLIB" inputs "$case" 100000 1 "original/$case"
done
for case in adult_F2 adult_F4 adult_Hier
do
  Rscript --vanilla "$study/study_original.R" "$RLIB" inputs "$case" 100000 1 "default/$case" inputs/homologene-background.txt
done
python3 "$study/study_packaged.py" --jar "$JAR" --inputs inputs --work native --jobs 3
python3 "$study/study_compare.py" --jar "$JAR" --paper "$paper" --original original --default default --java native --work correction --out comparison.json --table results.tsv
```
