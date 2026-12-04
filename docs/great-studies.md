# GREAT peak assignment and region enrichment

OmicsMatic implements GREAT’s computational regulatory domains, peak-to-gene assignment and enrichment against an explicit background BED in Java. The commands run offline with assembly-matched reference files. The study comparison uses GREAT v4 TSS tables for mm9 and hg38. [GREAT methods](https://doi.org/10.1038/nbt.1630) · [Original domain rules](https://great-help.atlassian.net/wiki/spaces/GREAT/pages/655443) · [Statistics](https://great-help.atlassian.net/wiki/spaces/GREAT/pages/655456)

## Assign peaks to genes

```sh
java -jar omicsmatic.jar great domains --assembly mm9 --sizes mm9.chrom.sizes \
  --tss mm9.tss --rule oneClosest --max-extension 1000000 --out mouse-domains
java -jar omicsmatic.jar great associate --assembly mm9 --sizes mm9.chrom.sizes \
  --domains mouse-domains/domains.bed --regions summits.bed --out mouse-genes
```

The sizes file has chromosome and length. The TSS table has four fields in the original GREAT order: chromosome, TSS coordinate, strand and gene identifier. Use the canonical TSS chosen for the study. The rule also accepts `twoClosest` and `basalPlusExtension`. The default basal region spans 5,000 bases upstream and 1,000 downstream. The default maximum extension is 1 Mb. All regions and domains are BED half-open intervals.

The emitted domain file has chromosome, start, end, gene, TSS and strand. You can pass an existing assembly-matched six-column domain file that includes curated exceptions. The association table reports each region’s left median, each assigned gene and the signed distance from its TSS. Positive distance is downstream on the gene’s strand. An unassigned region has `NONE` and `NA`. Supply one-base summit intervals when the scientific input is a summit. A peak interval uses its own midpoint. [GREAT domain and input formats](https://great-help.atlassian.net/wiki/spaces/GREAT/pages/655452/File%2BFormats) · [Study reference files](literature/great-studies/REFERENCE-GCS.json)

## Test marker peaks against a background

```sh
java -jar omicsmatic.jar great enrich --assembly hg38 --sizes hg38.chrom.sizes \
  --domains hg38-domains.bed --background all-merged.bed --foreground markers.bed \
  --gmt go-biological-process.gmt --out marker-go
java -jar omicsmatic.jar great test-counts --assembly hg38 \
  --counts study-counts.tsv --out published-counts
```

Every foreground BED record must occur in the background with the same optional fields. The tool counts each peak once per term, even when its midpoint falls in multiple genes’ domains. The GMT gene identifiers must match the domain file. Each GMT row has a term, a description and its annotated genes. The output gives foreground and background hits, expected hits, fold enrichment, region coverage, the upper-tail hypergeometric probability and its natural logarithm. The BH correction covers all terms supplied in that run. Use a complete, versioned collection with the study’s term filters when comparing adjusted probabilities. The `--assembly` label records the requested build. The sizes file enforces coordinate bounds. [Original explicit-background test](https://great-help.atlassian.net/wiki/spaces/GREAT/pages/655456/Statistics)

To check a published table, provide tab-separated columns `group`, `term`, `background`, `foreground`, `background_hits` and `foreground_hits`. The count replay reports raw probabilities and leaves adjusted values unavailable because a published subset may omit most tested terms.

## Evidence from the two studies

- **Mouse ChIP (P013).** The authors selected the nearest-gene rule in mm9 with a 1,000-kb cap, then intersected peak-associated genes with differentially expressed genes. Across mm9 and hg38, the native output matched the original C program byte for byte for all three domain rules. On 104,509 mouse H3K27ac peaks from a dataset cited in P013, all assignments and signed distances agreed with an independent BEDTools calculation, including the 1,750 peaks outside any computed domain. This comparison used deposited peak intervals. Reproducing the paper’s exact TF-summit/DEG intersection requires its original summit and expression lists. [Nature study](https://doi.org/10.1038/s41586-024-08333-9) · [Mouse peak data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2587555)
- **Human liver (P187).** The authors used GO Biological Process and a merged-peak background. Table S2 contains 17,147 markers across six cell types. Table S3 reports 100 terms across five. Each reported fold enrichment implies **254,979 background peaks** when combined with the reported hits and the corresponding Table S2 foreground size. Using this inferred denominator reproduces all 100 raw probabilities, fold enrichments and region-set coverages to their printed precision. The maximum relative difference for raw p-values was 4.62 × 10⁻⁷. [AJHG study](https://doi.org/10.1016/j.ajhg.2025.11.009) · [Tables S2 and S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx)
- **Full-depth sensitivity comparison.** The public GEO file contains 306,706 peaks. Only 239 of the 516 NK-T marker coordinates match it exactly. With those 239 records as foreground and the complete public BED as background, the Java counts agreed with BEDTools for all 5,343 Enrichr GO Biological Process 2025 terms. Raw and BH-adjusted probabilities agreed with R. The paper describes downsampling hepatocytes before recalling peaks for marker analysis. The exact historical 254,979-member background and full GO test family remain unverified. [GEO deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875) · [Qualification results](literature/great-studies/QUALIFICATION.json)

## Warnings and recovery

**Exit 2 indicates failure.** The command prints the cause and leaves the requested result directory unpublished. Check the assembly, interval bounds, identifier namespace, foreground membership and input headers, then retry with a new output directory. Zero background hits yield undefined fold and term coverage. Peaks outside all selected domains remain in the background denominator.

**Preserve the study’s background and ontology.** The difference between 254,979 and 306,706 affects raw probabilities. The selected Table S3 rows are insufficient to reconstruct the original multiple-testing correction. A switch to full-depth data or a newer GO collection should be recorded in the analysis output.

**To repeat the comparisons**, restore the archive at the exact GCS generation recorded below. The bundle includes only peak, gene, ontology and aggregate comparison inputs. The record also lists the original C archive, the pinned UCSC Kent core source and checksums. Build `createRegulatoryDomains.c` and `regdom.c` against the Kent library following GREAT’s source README. With the original tool, BEDTools, R and Java available, run:

```sh
python3 tools/literature/great_studies/qualify.py --data restored-reference \
  --out new-checks --jar omicsmatic.jar --great-domains /path/to/createRegulatoryDomains
```

The reference comparison used BEDTools 2.31.1 and R 4.6.2. The Java commands themselves require neither package. [Verified sources and recovery information](literature/great-studies/REFERENCE-GCS.json) · [Paper methods and paragraph hashes](literature/great-studies/SOURCE-ROLES.json)
