# P190. MAJIQTL in the GTEx splicing study

Wang and colleagues used MAJIQTL to test human cis-splicing associations and control error across variants and splice junctions within a gene. MAJIQ supplied splice-event measurements. Of 250 checksum-verified papers, P190 alone names MAJIQTL. P181 and P223 mention MAJIQ separately. The study gives a repository URL without a numeric release. [Article](https://doi.org/10.1016/j.ajhg.2025.10.012) · [Frozen source locators](STUDY-SOURCE-ROLES.json) · [Source revision](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/)

## Historical analysis and available inputs

Supplemental Note S1.1 gives the sample sizes as cerebellum 196, heart left ventricle 330, whole blood 667, lung 447 and liver 181. The authors used GRCh38 and Ensembl release 94 and excluded samples below RNA integrity number 6. Their weighted discovery comparison used ordinary least squares on rank-inverse-normalized splicing measurements, cis variants within 100 kb of the gene, normalized splice-site distance and junction missingness. The separate beta-binomial model estimates effects from junction counts. The README recommends an FDR adjustment for each weighting parameter, followed by selection of the setting with most discoveries. [Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12626415/) · [Supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12626415.2/mmc1.pdf) · [README](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/README.md)

The repository's one aggregate output contains 8 lead/locus fields, an unweighted empirical P and 15 weighted P columns. The file covers chromosome 22. Its tissue label and shard history are unspecified. The paper describes a Snakemake workflow, but the inspected revision contains no Snakefile or .smk file. The released example also lists genotype and phenotype inputs and a fitted weight model. This comparison uses publicly distributed aggregate statistics. Recreating the five full study analyses would require their filtered inputs and intermediate associations. [Source](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/src/sqtl/) · [Four pinned public references and restore commands](STUDY-REFERENCES.json)

## Chromosome 22

The deposit contains **385 rows and 353 gene labels**. Thirty-two labels each occur twice at the same locus and strand. All 32 pairs share the same eight lead and locus fields. Thirteen are identical over all 24 fields. The other 19 differ in one to sixteen of the empirical P columns. Across all rows, the unweighted and λ = 0 columns are identical, and every empirical P is on a 0.001 grid. The README concatenates shards and gives no rule for resolving repeated genes. The default CLI rejects duplicate labels. The explicit row mode below adjusts all 385 submitted hypotheses and separately counts distinct significant gene labels. Empirical P values of zero retain their source values.

~~~sh
java -jar "$JAR" majiqtl sgene-fdr \
  --input raw/gtex_v8_sqtl_chr22_norm.gene.txt.gz \
  --duplicate-genes rows --fdr .05 --out chr22-row-fdr
~~~

| Weight | Rows significant at FDR 0.05 | Distinct significant genes |
|---|---:|---:|
| Unweighted | 197 | 179 |
| λ = 0 | 197 | 179 |
| λ = 5 | 224 | 207 |
| λ = 7.5 | 228 | 211 |
| λ = 10 | 226 | 208 |

At λ = 7.5, removing exact duplicate rows before BH yields 214 passing rows and 210 genes. Keeping only the first or last record per gene yields 211 or 209 discoveries, respectively. Each sensitivity changes the family of hypotheses. [R calculations for all slopes, three FDR cutoffs and four record policies](STUDY-CHR22-SENSITIVITY.tsv)

The qualified Java distribution matched base R on every raw P, every row identity and all 18,480 decisions across FDR cutoffs 0.01, 0.05 and 0.10. The maximum absolute difference in BH-adjusted P was 5.56 × 10⁻¹⁶ across the 6,160 unique row–column positions. All 48 per-cutoff summary rows and optimal-slope indicators agreed. The default mode rejected duplicate gene labels and withheld the scientific table. [Packaged comparison](STUDY-QUALIFICATION.json)

## What the figures establish

The whole-genome cerebellum result in Figure 3A reports **12% more sGenes** at FDR 0.05 for λ = 5 versus the unweighted 100-kb test. Four labeled y-axis ticks place the two colored points at approximately 5,759 and 5,161 sGenes, a gain of 11.6%. Two pixels represent about 12 sGenes. Both colors were measured at all ten plotted FDR thresholds. The released chromosome 22 table has a different hypothesis family and optimum. [Figure measurements](STUDY-FIGURES.json)

Figure 1A compares splicing representations within the standard QTL analysis. The four stacked categories indicate annotated events, de novo events, intron retention and isoforms. Calibrated vector bar heights imply approximately 6,236 / 4,592 / 5,154 / 8,330 / 3,460 total genes in the five tissues ordered above. The corresponding LeafCutter bars are approximately 3,198 / 2,964 / 3,210 / 5,004 / 2,002. Figure S9 prints exact counts in ten Venn diagrams. Including retention and isoform events gives 3,466 / 2,442 / 3,472 / 4,713 / 1,249 shared sGenes and eGenes. All thirty printed intersection counts were recovered. For each pair of diagrams the eGene total agrees. [Source measurements and S9 labels](STUDY-FIGURES.json)

On page 6 the Methods display sets the composite-null P to the **maximum of 1 and** a two-sided normal tail. That expression is always at least 1, inconsistent with the stated reduction to the ordinary zero-threshold Wald P or the significance threshold on Supplement page 40. The released beta-binomial function computes the ordinary two-sided Wald P and has no threshold argument. The early within-gene test inequality also points below the critical value, while the Figure 3 explanation and the implemented exceedance rule point above it. Implementations of the cited statistical interpretation require distinct labeling. [Article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12626415.2/PMC12626415.2.pdf) · [Beta-binomial source](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/src/sqtl/models/bb_reg.py)

## Comparison with public GTEx v8 splice-QTL statistics

Each tissue provides a separate comparison of statistical methods on GTEx. Donor independence is unestablished. The external comparison uses version-stripped Ensembl IDs and exact chromosome, position, reference allele, alternate allele and GRCh38 build. The strict junction comparisons require both printed endpoints. The receipt includes a nine-cell ±1 endpoint sensitivity and results for all 385 submitted rows. The public example carries p-values rather than directional effect estimates.

| GTEx v8 tissue | Official significant chr22 genes | Shared among the 211 λ = 7.5 genes | Passing source rows with matched gene and variant | Also matching both endpoints |
|---|---:|---:|---:|---:|
| Brain cerebellum | 105 | 91 | 64 | 22 |
| Heart left ventricle | 72 | 53 | 39 | 13 |
| Whole blood | 123 | 72 | 46 | 13 |
| Lung | 146 | 95 | 63 | 18 |
| Liver | 44 | 31 | 24 | 8 |

The official GTEx LeafCutter whole-genome tables contain 2,786 / 2,357 / 3,013 / 4,774 / 1,485 distinct genes at their reported q ≤ 0.05 in the same order. These counts differ from the Figure 1A LeafCutter bars. The cause of each difference cannot be isolated from the two sets of summaries. [Cross-study counts and definitions](STUDY-GTEX.json) · [GTEx open-access inventory](https://gtexportal.org/api/v2/dataset/openAccessFilesMetadata?project_id=adult-gtex)

## Reproduction

Use the four generation-specific restore commands in the reference manifest with an empty raw directory. The R oracle uses stats::p.adjust. The PDF extraction used PyMuPDF 1.26.1. Set PROJECT to the checkout and JAR to the qualified distribution.

~~~sh
S="$PROJECT/tools/literature/majiqtl"
SRC=raw/gtex_v8_sqtl_chr22_norm.gene.txt.gz
Rscript --vanilla "$S/study_bh.R" "$SRC" bh
python3 "$S/study_compare.py" --jar "$JAR" --source "$SRC" --r-dir bh \
  --work native-study --out STUDY-QUALIFICATION.json
python3 "$S/study_figures.py" --article raw/P190.pdf \
  --supplement raw/supplement.pdf --out STUDY-FIGURES.json
python3 "$S/study_gtex.py" --genes "$SRC" --adjusted bh/R-adjusted.tsv \
  --gtex raw/GTEx_Analysis_v8_sQTL.tar --out STUDY-GTEX.json
~~~
