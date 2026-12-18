# P027 CLAPAnalysis adaptation for paired RIP-seq

**Check the reference and the input gene set before using a result.** The [paper](https://doi.org/10.1038/s41586-025-09853-8) describes an adaptation of [CLAPAnalysis](https://github.com/GuttmanLab/CLAPAnalysis/blob/137af77ecf80d79a40461649fffc910c8605fcc8/clap_pipeline/Snakefile). This command runs the five reported tools in sequence with the paper's STAR settings. The authors' modified Snakefile, exact structural RNA panel and initial gene filter were unavailable. Treat the output as a reconstruction.

**The public gene scores differ from Supplementary Table 3.** With all deposited genes, 173 pass both cutoffs. Among 86 unambiguously matched supplement rows, the reconstructed and published decisions agree on 54. Read the comparison below before interpreting scores. No adjusted P values or biological target claims are produced.

## Choose the starting point

* Use `align` for matching, gzip-compressed, four-line FASTQ mates on Linux. Skip alignment if the required versions or installation permissions are unavailable.
* Use `windows` for a complete BAM and matching BED4 file. The output includes zero-coverage windows.
* Use `enrich` for the eight released tables or eight consistently constructed native tables. This command needs only Java 17 or later.

Each run requires a new output path. Read stderr, `WARNINGS.md`, `analysis-status.json` and `summary.tsv`. Setup failures may have only stderr.

| Status | Required action |
| --- | --- |
| SKIP3, exit 3 | Supply the missing file, index or compatible runtime. If installation is prohibited, skip the affected analysis. |
| FAIL2, exit 2 | Check mate order, headers, coordinates, exit diagnostics and disk space. Fix the issue and choose a fresh destination. |
| NO_RESULT, exit 0 | No eligible reads or no window overlaps. Check filtering, reference build and chromosome names. |
| WARNING | Check the documented assumptions. A successful run can still differ from the paper. |

## Paired-read workflow

Use Linux x86_64, Java 17+, Python 3.11+ with pip, Perl, gzip including zcat, SAMtools and fonts for FastQC. The validation used SAMtools 1.19.2. Inspect [runtime sources and checksums](clapanalysis/runtimes.json). The installer requires explicit download permission. Choose a new directory in a writable parent. Keep temporary and installation paths free of shell metacharacters and spaces for the upstream wrappers.

```sh
python3 docs/literature/clapanalysis/install.py --allow-download --prefix runtime
```

Supply a Bowtie 2 index prefix for structural RNA and an annotated STAR genome directory. For the bounded check put the three Ensembl files and both complete ENA mates in `inputs` under [these names](clapanalysis/sources.json). The control uses WBcel235 release 113, a 149-base junction overhang and the Ensembl rRNA, snRNA, snoRNA and tRNA transcripts. A separate 45S precursor sequence and reporter contig are absent. For production, supply indexes matching your analysis.

```sh
python3 docs/literature/clapanalysis/prepare.py indices --inputs inputs --runtime runtime --out refs
python3 docs/literature/clapanalysis/prepare.py pairs --inputs inputs --runtime runtime --out prefix
java -Xmx4g -jar omicsmatic-0.4.1.jar clapanalysis align --r1 prefix/R1.fastq.gz --r2 prefix/R2.fastq.gz --runtime runtime --star-index refs/star --repeat-index refs/bt/rna --threads 1 --out aligned
java -Xmx4g -jar omicsmatic-0.4.1.jar clapanalysis windows --bam aligned/unique.bam --genes refs/genes.bed --out windows
```

The prefix is the first 100,000 pairs in ENA run SRR34482470, corresponding to [GSM9101493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9101493). For a full library, supply the original mate files directly to `align`. Allow space for FASTQ copies, alignments and sort files.

1. Verify mate identifiers and record lengths. Trim Galore 0.6.2 runs paired with quality 20, Cutadapt 4.9 and FastQC 0.11.8. Cutadapt is a validation choice.
2. Align trimmed pairs to the structural panel with Bowtie 2.5.1. Following the upstream Snakefile, retain reads with flag 4, name-sort and discard singletons when converting to paired FASTQ. Both mates must remain.
3. Run STAR 2.7.9a with local ends, minimum match and score of 100, canonical intron filtering, unique alignment, BySJout filtering and unmapped records retained within SAM. The annotated index supplies splice junctions. Coordinate-sort, remove duplicates using Picard 2.18.7 and index the output. The distributed Picard JAR identifies itself as 2.18.7-SNAPSHOT.
4. Inspect `unique.bam`, `unique.bam.bai`, `duplicates.txt`, `star-summary.tsv`, both FastQC reports and the stage logs. Final alignment `output_rows` counts primary mapped nonduplicate records. Unmapped records may remain in BAM.

The native counter expects a tab-separated, headerless BED4 file in zero-based half-open coordinates, unique gene IDs and matching BAM sequence names. It constructs ascending, unstranded 100-base windows clipped at the gene end. Each primary mapped nonduplicate read counts once per overlapping window, with mates counted separately. Only aligned blocks contribute. Skips and deletions contribute no bases. A read can count in multiple windows and overlapping genes. These are implementation choices where the study is silent.

## Eight-library enrichment

Use all eight tab-separated files from [GSE288885](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288885). Coordinates, identifiers and row order must match across libraries. GEO uses the original ten fields including `window_label` and `num_overlap`. Native `windows.tsv` has chrom, start, end, gene and reads. Use the same format in every file.

```sh
java -Xmx4g -jar omicsmatic-0.4.1.jar clapanalysis enrich --nt-input1 inputs/GSM9101487_notag_input_r1_window_coverage.txt.gz --nt-input2 inputs/GSM9101488_notag_input_r2_window_coverage.txt.gz --tag-input1 inputs/GSM9101489_AKAP17_input_r1_window_coverage.txt.gz --tag-input2 inputs/GSM9101490_AKAP17_input_r2_window_coverage.txt.gz --nt-ip1 inputs/GSM9101491_notag_ip_r1_window_coverage.txt.gz --nt-ip2 inputs/GSM9101492_notag_ip_r2_window_coverage.txt.gz --tag-ip1 inputs/GSM9101493_AKAP17_ip_r1_window_coverage.txt.gz --tag-ip2 inputs/GSM9101494_AKAP17_ip_r2_window_coverage.txt.gz --out genes
```

The [authors' code](https://github.com/loz104/SOS-splicing/blob/ac7ab29c702ad4598906b53a77f292d93bc2d724/RIP_seq_targets.R) begins with a filtered table that is undefined in the script. This implementation sums each gene's window overlaps for each supplied library, adds one per gene and calculates size factors for four independent input/IP pairs. It uses the median of the log ratios as in the DESeq2 calculation. The paper describes total-read normalization. These approaches can disagree. Do not use the sum of overlapping window counts as the number of sequenced reads.

`size-factors.tsv` reports each input/IP factor pair. In `enrichment.tsv`, IP enrichment is the normalized IP count divided by normalized input. Divide the mean of the two tagged enrichments by the mean of the two no-tag enrichments. Within each group, subtract the absolute log2 enrichment difference from one and floor at zero. Multiply those two terms for reproducibility. The final score is the fold change times reproducibility. The `passes` flag requires fold change strictly above 2 and reproducibility strictly above 0.55. It does not test statistical significance. The separate limma analysis takes an undefined table.

## Independent checks

Both Java packages and independent R code used all 712,244 windows per library and 46,905 genes. All 375,240 integer count values, eight size factors and cutoff decisions agreed. The maximum absolute score error was below 3e-13. The R checker requires data.table and verifies the supplied author script. Use Python 3.11+ and openpyxl for the supplement. Supply the files in [sources.json](clapanalysis/sources.json) and [supplement.json](clapanalysis/supplement.json).

```sh
python3 -I -B docs/literature/clapanalysis/verify.py --jar omicsmatic-0.4.1.jar --inputs inputs --out study-check.json
python3 -I -B docs/literature/clapanalysis/supplement.py --inputs inputs --scores genes/enrichment.tsv --out table3-check.json
```

The supplement contains 87 rows with log2 fold change above 1. Only 23 also exceed 0.55 reproducibility. The published replicate enrichments reproduce the listed log2 fold changes within 1e-13 and reproducibility within 2e-9. Matching used 69 Ensembl names and 17 additional NCBI aliases. The reporter labels `Tc1::Ngfp` and `Tc1_Ngfp` remain distinct. None of the 86 matched genes reproduced all four reported enrichments within 1e-6 when normalized over all genes. The maximum absolute difference in log2 fold change was 0.517. The exact cause is unresolved. Do not interpret these scores as a reproduction of the paper's target list.

For the separate Linux comparison, install BEDTools 2.31.1 and prepare the same runtime, references and paired prefix as above. The direct comparison invokes upstream tools and uses BEDTools on separate aligned blocks. Compare SAM records without header paths and check every window count and coordinate against Java. See [study identity and input hashes](clapanalysis/study.json).

```sh
bash docs/literature/clapanalysis/reference.sh direct
python3 -I -B docs/literature/clapanalysis/verify.py --linux --jar omicsmatic-0.4.1.jar --inputs . --out linux-check.json
```

In the 100,000-pair check, 97,936 pairs survived trimming and 14,167 had both mates unaligned to the structural panel. After mapping and duplicate removal, 17,499 primary mapped reads remained and 17,402 of them contributed 41,903 overlaps across a table of 724,929 windows from 46,926 annotated genes. This Ensembl window set differs from the authors' deposited window universe. Do not combine them as replicates.
