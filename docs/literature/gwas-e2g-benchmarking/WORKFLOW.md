# Benchmarking enhancer–gene links against human GWAS data

The `gwas-e2g-benchmark` command evaluates enhancer–gene predictions using two independent outcomes. Variant overlap asks how often predicted enhancers contain fine-mapped variants compared with common background variants. Gene linking asks whether top-ranked genes agree with an independent coding-variant reference for the same trait and credible set. These five native Java operations implement evaluation from the prepared inputs of GWAS_E2G_benchmarking v1.0. The separate scE2G model produces prediction scores. [Sheth et al., Nature Genetics](https://doi.org/10.1038/s41588-026-02695-8) · [Original evaluation pipeline](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/tree/c43bee694c6abfa1cf54477fc433ba8e370ded18) · [Study analysis release](https://doi.org/10.5281/zenodo.18320688)

**Missing data and recovery.** A missing or unreadable input returns exit 3 (`SKIP3`). Supply the named file, check read access and rerun with a new output directory. Invalid input, a malformed option or a destination that already exists returns exit 2 (`FAIL2`). The diagnostic identifies the problem on stderr and, where an output directory can be created, in `WARNINGS.md`. For the authors’ exact enrichment analysis, obtain authorized access to the version-1 common-variant BED and record its checksum. The anonymous download returned HTTP 403. A substitute background changes the scientific comparison. [Authors’ background record](https://www.synapse.org/Synapse:syn52264319)

## From prediction files to evaluation

Use the same genome build, biosample and trait definitions for the variant and prediction inputs. P153 used GRCh38 and a strict fine-mapping PIP greater than 0.1 for distal variants. Preserve the authors’ separate sample and trait group memberships. The pipeline prepares variant and enhancer intersections, combined GWAS variants, thresholded prediction statistics, and a score-threshold span. The Java commands below start at those original evaluation inputs. The benchmark release supplies 94 trait files, a gene-evaluation table and a TSS BED. The operating points in the study’s fine-grained results are **0.177 for scE2G Multiome and 0.174 for ATAC**. The example configuration in the software release uses different values. [Input preparation rules](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/tree/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/rules) · [Study grouping and score audit](../sce2g/GWAS-BENCHMARK.md)

Run each line from the directory containing the indicated inputs. Replace `omicsmatic.jar` with the path to the built OmicsMatic CLI JAR. Each command writes `results.tsv` and a manifest in a new output directory. Input tables can be plain or gzip-compressed. The example background count, 9,746,610, comes from the archived human blood benchmark. Use the count for your own background in other analyses.

```sh
java -jar omicsmatic.jar gwas-e2g-benchmark overlap --variants variants.tsv --samples fixed-samples.tsv --background-count 9746610 --method scE2G_multiome --out fixed-results
java -jar omicsmatic.jar gwas-e2g-benchmark curve --variants variants.tsv --samples curve-samples.tsv --thresholds thresholds.tsv --biosample PBMC_B --background-count 9746610 --method scE2G_multiome --out curve-results
java -jar omicsmatic.jar gwas-e2g-benchmark link --genes UKBiobank.ABCGene.anyabc.tsv --intersections pbmc-b.gwas-predictions.tsv --method scE2G_multiome --biosample PBMC_B --pred-genes 2 --pops-genes 2 --out link-results
java -jar omicsmatic.jar gwas-e2g-benchmark baseline --genes UKBiobank.ABCGene.anyabc.tsv --tss tss.bed --pops-genes 2 --out baseline-results
java -jar omicsmatic.jar gwas-e2g-benchmark pool --type curve --input selected-curve-strata.tsv --out pooled-results
```

### Variant overlap and recall curves

Both operations require a tab-separated merged variant table with `chr`, `start`, `end` and `trait`. Multiple annotations at a coordinate count once per trait. A trait with no qualifying overlap produces no row. Nonempty scored inputs can yield a valid empty curve when all scores fall below the cutoffs. Header-only GWAS intersections against a nonempty merged table produce FAIL2, matching the original join failure. The default significance level is 0.05. Change it with `--alpha`. Supply comma-separated grouped trait labels with `--trait-groups` when applicable.

| Input | Required tab-separated fields | What it represents |
| --- | --- | --- |
| Fixed sample manifest | `biosample`, `overlaps`, `bpEnhancers`, `nCommonVariantsOverlappingEnhancers`, `biosampleGroup` | One row per evaluated biosample or precomputed group. Supply its thresholded intersection file, covered enhancer bases, original background overlap count and TRUE/FALSE group flag. |
| Curve sample manifest | `biosample`, `overlaps`, `backgroundOverlaps` | One row per component biosample. The command combines their original, scored intersections into the named evaluation group. |
| GWAS intersections | `varChr`, `varStart`, `varEnd`, `trait` | Curve mode additionally needs `predScore`. Extra original BEDTools output columns are accepted by name. |
| Background intersections | `varChr`, `varStart`, `varEnd`, `predScore` | Each coordinate counts once per threshold across all selected biosamples. |
| Score span | `threshold` | One inclusive cutoff per row. Repeated thresholds retain their original multiplicity. |

Paths in both sample manifests can be absolute or relative to the manifest. In curve mode, taking the maximum score per coordinate across all links gives the original “any score at least the threshold” decision. Recall divides the number of overlapping GWAS coordinates by the number evaluated for the trait. Enrichment divides recall by the corresponding common-background fraction. [Fixed-threshold script](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/blob/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/scripts/variant_overlap/calculate_thresholded_enrichment_recall.R) · [Curve script](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/blob/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/scripts/variant_overlap/calculate_enrichment_recall_curve.R)

### Credible-set gene linking and baselines

The silver-standard table has `Disease`, `CredibleSet`, `TargetGene`, `truth` and `POPS.Score`. The baseline also reads `PromoterDistanceToBestSNP` and filters its gene universe against column four of the original eight-column, headerless TSS BED. Gene linking reads `trait`, `CredibleSet`, `TargetGene` and `predScore` from the intersection table. Each trait and credible set retains its own rankings. The original software uses full intersections for individual biosamples and thresholded, gene-retaining intersections for biosample groups. For a precombined group use `--group true` and supply that group’s intersection file.

The default evaluates genes with minimum rank at most two, including ties. The command reports both the enhancer predictions and their intersection with top-ranked PoPS genes. The baseline evaluates PoPS and proximity. `rankings.tsv` allows inspection of individual predictions. A credible-set count, a count of predicted gene pairs and a count of correct predictions have different denominators. [Original gene evaluation scripts](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/tree/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/scripts/gene_linking)

### Pooling and uncertainty

Pool a single comparison at a time. Select the study’s component biosample–trait rows and retain repeated observations when the released design includes them. For one of the archived `*.values.tsv.gz` curve tables, exclude rows already labeled `all_matched` in both `trait` and `biosample`. Including them would count the published aggregate twice. Use `--type overlap`, `curve`, `link` or `baseline`. Fixed overlap and baseline group by method. Curves additionally group by numeric threshold and linking additionally groups by `intersectPoPS`. Methods must have distinct identifiers within the comparison. Pooling sums the component counts and recalculates ratios and intervals. It never averages per-stratum percentages. The original per-stratum output columns give the required input counts.

The source uses the strict hypergeometric upper tail for enrichment and places only its GWAS variance term under the square root in the log-enrichment standard error. For precision and recall it estimates the standard error with (successes + 2)/(total + 4) and centers the interval on the observed, unadjusted rate. Bounds can therefore extend outside [0, 1]. These details matter when comparing to the article’s “Wilson” caption. Curve pooling applies Bonferroni adjustment across methods at each threshold. [Original statistics](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/blob/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/scripts/helpful_math.R) · [Plot grouping rules](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/tree/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/scripts/visualization)

## Comparing against the study

The published fine-grained blood, coarse blood and two K562/GM12878 comparisons include per-stratum counts and separate pooled rows. The plotting script first pools the full comparison. It then filters component rows and pooled rows separately by recall, significance, GWAS denominator and background overlap fraction. The downloadable figure tables contain the surviving rows. The replay below verifies their hashes, pools every visible component in Java, and independently sums each count. It then tests the statistics against the released pooled counts. The difference table records each affected method and threshold. An unexplained numerical difference exits nonzero. [Source plotting filters](https://github.com/EngreitzLab/GWAS_E2G_benchmarking/blob/c43bee694c6abfa1cf54477fc433ba8e370ded18/workflow/scripts/visualization/plot_enrichment_recall_curves.R#L95-L118) [Replay program](../../../tools/literature/gwas-e2g-benchmarking/p153_pooled.py) · [Study archive](https://github.com/anderssonlab/scE2G_analysis/tree/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/3.Benchmarking/GWAS)

```sh
python tools/literature/gwas-e2g-benchmarking/p153_pooled.py --jar omicsmatic.jar --work new-p153-comparison
```

### Validation results

Running the original Snakemake workflow against the complete released PBMC B-cell Multiome map produced a whole-genome gene-linking comparison and a chromosome 22 overlap control. The latter used 134,553 eligible observations from an independent European 1000 Genomes reference. Java matched all 186 per-trait gene-linking and baseline rows, 50 fixed overlap rows, 1,435 curve rows and 54 pooled results. The packaged build also passed 12 regression tests and 11 command-line checks. [Original per-trait comparison](ORIGINAL-COMPARISON.json) · [Original pooling comparison](ORIGINAL-POOLING.json) · [Expected failures and empty results](ORIGINAL-LIMITS.json) · [Java build](BUILD.json)

| Released comparison | Visible component rows | Published pooled points | Points with all four counts recoverable from visible rows | Points with all statistics recoverable from published counts |
| --- | ---: | ---: | ---: | ---: |
| Fine-grained blood | 5,109 | 401 | 227 | 396 |
| Coarse blood | 1,097 | 554 | 546 | 553 |
| K562/GM12878 overlap comparison | 1,009 | 509 | 498 | 504 |
| K562/GM12878 linking comparison, variant curve | 548 | 548 | 548 | 547 |
| **Total** | **7,763** | **2,012** | **1,819** | **2,000** |

For the other 193 published points, the sum of visible component counts is smaller than the released aggregate. Ten component-only method/threshold combinations have no published aggregate. Given the archived pooled counts, every raw probability, recall, enrichment and confidence interval matched. Only 12 adjusted probabilities required more tests in their Bonferroni family than were visible at the threshold. For example, the fine-grained blood table displays four contributing methods at zero for this comparison, whereas its adjusted probabilities use eight tests. [Full numerical comparison](P153-POOLED.json) · [All 215 method/threshold differences](P153-POOL-DIFFERENCES.tsv)

The paper reports 24.2% Multiome gene-linking recall, whereas the released fine-grained comparison gives 167/645, or 25.89%. With PoPS, the release gives 83/645, or 12.87%, consistent with the printed 12.9%. The paper’s 15,648 input variants and the pooled 12,035 fine-grained variant–biosample observations have different denominators. At the published operating points, summing each distinct curve stratum once gives one fewer background overlap for Multiome and ten fewer for ATAC than the respective fixed-threshold table. The archived curve contains repeated observations. Keep the curve and fixed-threshold results labeled separately. [Source and figure audit](P153-SOURCE.json) · [Original two-model comparison](../sce2g/P153-AGGREGATE.json)
