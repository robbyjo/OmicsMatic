# Build binary SNP annotations for stratified LD score regression

`ldsc-tools make-annot` turns BED regions or gene sets into binary annotations in the order of a PLINK BIM. It runs entirely in Java. The same command can prepare many named annotations in a single pass over a chromosome. Use the separate [annotation tests](ldsc-annotations.md) for fitted models.

**Verify the assembly and the SNP boundary convention first.** The command records your build declaration. It cannot detect mixed assemblies or perform liftover. A different rule at a single interval edge changed 517 assignments in the public comparison below.

## Start with one chromosome

```sh
java -jar omicsmatic.jar ldsc-tools make-annot --bimfile ref.1.bim --genome-build GRCh37 --bed-file peaks.bed.gz --name Peaks --out peaks1
java -jar omicsmatic.jar ldsc-tools make-annot --bimfile ref.1.bim --genome-build GRCh37 --gene-set-file selected.txt --gene-coord-file coords.tsv --windowsize 100000 --name Module --out genes1
java -jar omicsmatic.jar ldsc-tools make-annot --bimfile ref.1.bim --genome-build GRCh37 --annotations tracks.tsv --gene-coord-file coords.tsv --include-base true --coordinate cm --out joint1
```

Replace the JAR and input paths with your own. Use a new output directory for each run. All inputs accept UTF-8 text or gzip with a `.gz`, `.bgz` or `.bgzf` suffix. A single track defaults to the label `ANNOT`. For several tracks use literal tabs in `tracks.tsv` and put a dot in each unused field.

```tsv
annotation	bed	gene_set	window
Peaks	peaks.bed.gz	.	.
Module	.	selected.txt	100000
```

Paths inside the manifest are relative to its directory. The shared `--gene-coord-file` path is relative to the working directory. Order is significant. Names may contain ASCII letters, numbers, underscore, dot and hyphen and must start with a letter, digit or underscore. Use unique names ignoring case and avoid output header names. Optional `--include-base true` adds a first, all-ones column called `base`. Supply the study's actual baseline covariates separately.

| Input | Required interpretation |
| --- | --- |
| BIM | Six whitespace-separated fields CHR SNP CM BP A1 A2, one autosome 1–22, unique literal SNP IDs, nondecreasing positive BP. One output row per input marker. Accepts 1 and chr1. Alleles are carried by the panel and do not determine membership. |
| BED | At least three fields. Each row covers the entire zero-based half-open interval. Extra fields are ignored, including strand, scores and BED12 blocks. Flatten split features first if only blocks count. |
| Gene set | One unique ID per line without a header. Match gene IDs exactly, including versions. |
| Gene coordinates | Whitespace table with unique column names including `GENE CHR START END`. One-based closed bounds. All loci of each selected gene contribute. A flank of *w* bases produces `[max(0, START − 1 − w), END + w)`. Use an explicit nonnegative integer window, including zero. |

Supply GRCh37 or GRCh38. Only rows on the BIM chromosome contribute. Inspect the on-chromosome counts for contig naming errors. The program sorts and unions overlapping and adjacent spans per annotation before testing SNPs. Repeated input intervals never increase a SNP's weight. Multiple annotations may overlap. Coordinates, including padded ends, must fit a signed 32-bit integer.

## Choose the SNP rule

| Option | BED interval [a,b) includes a marker at one-based position p when |
| --- | --- |
| `--snp-convention one-base` (default) | a < p ≤ b. The SNP covers [p−1,p) as in [LDSC make_annot.py](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/make_annot.py). |
| `--snp-convention p023-point` | a ≤ p ≤ b. This emulates the [P023 zero-width BED comparison](../../tools/literature/macs3-hmmratac/study_ldsc_overlap.py). Available for BED tracks only. |

For a BED row from 2 to 4, the default includes BP 3 and 4. The study option includes BP 2 as well. The default matches the merged binary path on the original controls. A position-only join in the upstream script can expand rows for coincident hits. Java retains distinct IDs at a repeated BP exactly once each and warns. The command does not implement the upstream unmerged path, weighted intervals or continuous annotations.

## Check outputs before computing LD scores

1. Check the exit code and `analysis-status.json`. **SKIP3** means a required file was unavailable. Restore the indicated input or correct access. **FAIL2** means an input, option or operation failed. Check stderr and `WARNINGS.md` when created. Fix the named issue and rerun in a fresh directory. Neither status supplies usable annotation tables.
2. Check `coverage.tsv` for the source interval count, chromosome count, union size and variant hits. A constant column can make downstream models unidentifiable. Review `gene-audit.tsv` for genes missing from the lookup or present on another chromosome. `intervals.bed` lists the unions grouped by annotation. `manifest.yaml` records input hashes, the chosen rule and the number of negative cM rows. Keep manifests private if inputs have sensitive paths.
3. `thin.annot.gz` has only the annotation columns. `reference.annot.gz` has CHR BP SNP CM followed by those columns. Use the identical BIM and marker order. Both contain **all input SNPs**.
4. For the [native LD-score calculator](../../examples/ldsc-reference/binary-annotations/request.json), set `reference_table` to the generated `reference.tsv`, choose `annotation_mode` = `binary` and list annotation names in exact order. Set `coordinate_units` to match the command and specify the matching window in the score request. Supply the matching genotype files, sample settings and provenance.

```sh
java -cp omicsmatic.jar org.jlinalg.cli.LdscReferenceCli --request request.json
```

The default `--coordinate bp` uses BIM BP. The `cm` option requires finite nondecreasing genetic map values. Signed map origins are preserved. Check a constant map before using distance windows. The `retained-index` option writes a literal placeholder for `coordinate_units` = `retained-snp-index`. The scorer assigns indices after genotype filtering.

**Keep the scoring population separate.** For overlap regression, use annotations and frequencies for the scorer's retained rows in `filter-audit.tsv`. Check totals against `reference.l2.M` and `reference.l2.M_5_50`. A GWAS merge, a print list or a frequency cutoff alone can select a different population. In the synthetic example 35 BIM rows yield 30 retained and 28 common markers. The verification script checks all 140 input membership values, 120 LD scores and 32 overlap entries in the [end-to-end check](../../tools/literature/ldsc_make_annot/score.py).

## Paper evidence and controls

The [catalog](catalog-20261224-r2/tool-uses.tsv) records 56 LDSC observations in 47 papers. These nine applications motivated the interval and gene-set options.

| Papers | Annotation used to partition heritability |
| --- | --- |
| [P023](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893915/) and [P046](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668669/) | Open chromatin and interacting regulatory regions |
| [P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) and [P182](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639091/) | Windows around sQTL-associated genes and osteoarthritis coexpression modules |
| [P092](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/), [P187](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) and [R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) | Cell-type and topic-specific accessible regions |
| [P151](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447110/) and [P153](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447104/) | Promoter contacts and predicted nonpromoter enhancers |

We compared five 301-SNP outputs against the unmodified [CBIIT script](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/make_annot.py) using BEDTools 2.31.1. The uncompressed thin files matched byte for byte for BED and gene flanks of 0, 1, 10 and 100,000 bases. To regenerate the expected hashes, use `fixture` from the checker in an empty folder, pass `--bimfile x.bim --annot-file rows` to the original script, then add either `--bed-file x.bed` or `--gene-set-file genes --gene-coord-file coords --windowsize N`. Hash the plain `rows` file after each run.

For P023 the public [authors’ BED](https://doi.org/10.5281/zenodo.17174974) and European 1000 Genomes BIMs covered 9,997,231 markers. Java reproduced the [previous independent counts](macs3-hmmratac/STUDY-LDSC-K562.json) on every autosome under both definitions. The default selected 341,281 and the study option selected 341,798. An independent count of unmerged starts and ends confirmed all 19,994,462 ordered assignments, including the 517 boundary differences. The panel contained 1,035 negative cM entries. No GWAS cohort was reanalysed or heritability enrichment refitted. See [results and input versions](ldsc-make-annot/RESULTS.json).

Run the checker with Python 3.11+ from a checkout containing the example and its evidence archive. The optional `--p023` directory must contain the 22 BIMs and K562 BED with the names and hashes in the [reference manifest](macs3-hmmratac/STUDY-LDSC-REFERENCES.json). Omit this argument to run just the synthetic and scoring comparisons.

```sh
python -B tools/literature/ldsc_make_annot/check.py --java /path/to/java --jar /path/to/omicsmatic.jar --out new-checks --p023 /path/to/references
python -B tools/literature/ldsc_make_annot/points.py --p023 /path/to/references --checks new-checks/checks.json
```
