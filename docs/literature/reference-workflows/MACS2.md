# MACS2 and human chromatin peak comparisons

The December 15 catalog records 32 uses under two labels. The broader MACS entry spans 25 papers and the MACS2 entry spans five, with four papers in both. Across their union of 26 papers, 22 describe MACS2 or its outputs and six describe MACS3. P023 and P133 each report both generations. MACS iQ View is a separate microscopy product.

## Choosing the command

- `macs2 callpeak-original` runs the installed MACS2 executable. Specify the expected release and preserve the paper's input format, genome size, treatment and control assignment, duplicate policy and thresholds. The adapter supports single-end tags, alignments, paired fragments and file lists. The measured validation below covers particular releases and settings.
- `archr reproducible-peaks` combines prepared replicate summit files in Java. It checks support, group ranks, reference sequence, exclusion regions and retention caps. Use the original replicate membership to interpret any result.
- `macs3 filterdup`, `macs3 hmmratac` and `macs3 hmmratac-decode` target specific MACS3 3.0.3 operations. A study using MACS3 callpeak, MACS2 bdgpeakcall or existing transcription-factor scores requires separate evaluation.

**Check the runtime first.** A missing executable or version mismatch returns SKIP3. Install the specified release where permitted or supply its path, then retry with a new output directory. If installation is unavailable, record a skipped run. For FAIL2, check the input format, paths, version, control choice and diagnostic before rerunning. A valid empty peak set can complete with a warning. Inspect the status report, `WARNINGS.md` and upstream output before interpreting it.

## Independent numerical checks

The [aggregate checks](MACS2-VALIDATION.json) distinguish among direct executable agreement, comparison to retained ArchR output and overlap with a published study. Each input represents measured human data except for two declared boundary controls in the ArchR panel.

| Input | MACS2 release | Comparison |
|---|---|---|
| [Upstream human chromosome 22 CTCF files](https://github.com/macs3-project/MACS/tree/00f489c1555dd15e3713a03f9357a33cbcef24b1/test) | 2.2.7.1 and 2.2.9.1 | Single-end narrow and broad calls yielded 719 and 922 peaks. Paired BAM calls yielded 685 and 748. Paired BEDPE yielded the same 685 narrow peaks. |
| [GM12878 H3K27ac](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM733771) | 2.2.7.1 and 2.2.9.1 | Two replicates and their matched inputs yielded 61 and 70 peaks in the 2 Mb chromosome 22 interval. |
| [One liver well](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8979151) | 2.2.5, 2.2.6, 2.2.7.1, 2.2.9 and 2.2.9.1 | The 375,676 qualifying fragment rows yielded 751,352 endpoint tags. Each release returned 174 narrow peaks. |
| [Six liver cell groups](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875) | 2.2.7.1 | Reconstructed six regional profiles at two effective genome sizes and compared each one with the published consensus. |

The 19 treatment and control or single-well comparisons checked each output file against a direct call, including summit or gapped peak files, normalized signal tracks when requested, and data rows from the spreadsheet-style report. Paths and timestamps in the comment header were excluded. The 12 additional liver comparisons checked both peak and summit files.

### Recheck the public CTCF examples

With Python 3.11 or later, Java, and MACS2 installed, set `JAR` and `MACS2` to your package and executable paths. Run from the repository root.

```sh
python3 tools/literature/reference_workflows/macs2_ctcf.py \
  --jar "$JAR" --executable "$MACS2" --version 2.2.7.1 \
  --inputs ctcf-files --download --out ctcf-check
```

The [comparison script](../../../tools/literature/reference_workflows/macs2_ctcf.py) retrieves missing files only with `--download`. It verifies all six files against the [pinned manifest](../../../tools/literature/reference_workflows/macs2_ctcf.json) before executing any comparison. Pass the folder of matching files without that flag to work offline. Select 2.2.9.1 and a fresh output directory for the second executable. Read `comparison.json` for each checked product. A release mismatch, failed comparison or incorrect checksum requires correction before interpreting the result.

### How closely did the liver profiles agree with the article?

[P187](https://doi.org/10.1016/j.ajhg.2025.11.009) released 306,706 distinct autosomal intervals. The regional check covered GRCh38 chromosome 22 positions 30,000,000 through 31,000,000 in zero-based, half-open coordinates. Counts below give the number of published intervals that overlapped at least one reconstructed peak. The two genome-size settings illustrate the effect of different background assumptions.

| Cell group | Published intervals | Covered using 1,020,000 | Covered using hs |
|---|---:|---:|---:|
| Hepatocytes | 154 | 90 | 122 |
| Kupffer | 77 | 52 | 60 |
| Liver sinusoidal endothelial | 90 | 62 | 70 |
| Mesenchymal | 76 | 58 | 68 |
| NK/T | 50 | 36 | 37 |
| Cholangiocytes | 73 | 53 | 57 |

**Interpretation limits.** The authors identify a February 2016 caller. The historical executable and the original filtered donor BAMs were unavailable. The check used 2.2.7.1 on endpoints reconstructed from eight released wells. Agreement between two runs of this release establishes adapter fidelity. The regional overlap figures measure agreement with the deposited intervals and leave the original full-genome analysis unresolved.

### Reproducible peaks

The ArchR comparison used archived direct ArchR 1.0.3 groups and unions from two measured GM12878 histone marks, each with two replicates. The Java results agreed across the 12 columns in row order, including scores, ranks, source identifiers, GC content and missing support. All 20 output file hashes also agreed with the earlier Java comparison. The bulk-control group count of one is a technical cap input. It does not estimate cell numbers.

| Setting | Group rows | Union rows |
|---|---:|---:|
| Two-replicate support | 50 | 40 |
| Shorter windows, one masked summit and a cap of six | 12 | 11 |
| One replicate alone | 39 | 39 |
| Four single-replicate groups | 154 | 73 |
| H3K27ac with two extra boundary and N controls | 30 | 30 |

To use the command with original summit tables, prepare a TSV with headers `group`, `replicate`, `cells` and `summits`. Supply the same total number of distinct cells on every row in a group. Retain empty replicate files when they are part of the design. Resolve paths relative to the roster. For each replicate supply a five-column, one-base MACS2 summit BED.

```sh
java -jar "$JAR" archr reproducible-peaks --roster groups.tsv \
  --build hg19 --fasta hg19.fa --fai hg19.fa.fai \
  --blacklist hg19-mask.bed --out consensus
```

### MACS3 duplicate filtering

[P023](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893915/) used the MACS3 branch of the family. For a distinct technical check, we compared native `macs3 filterdup` with original MACS3 3.0.3 on chromosome 22 CTCF files. Both BAMPE and BEDPE supplied 49,622 fragments. Automatic duplicate filtering retained 49,617 in each format, while keeping all fragments retained 49,622. The sorted intervals and their multiplicities agreed for each of the four comparisons. This control addresses duplicate filtering only. It does not evaluate the P023 HMMRATAC peak calls or imply general MACS3 callpeak support.

After running the CTCF comparison, use the same directory for the following native check.

```sh
java -jar "$JAR" macs3 filterdup --input ctcf-files/CTCF_PE_ChIP_chr22_50k.bedpe.gz \
  --format BEDPE --keep-dup auto --gsize hs --out checked-duplicates
```

[R045](https://doi.org/10.1038/s41586-025-09083-y) released a final brain peak set. It lacks the original per-replicate summit inputs needed to reconstruct reproducibility and support. Similarly, comparing [R021](https://doi.org/10.1038/s41586-024-08189-z) requires the exact ArchR pseudobulks and inputs, and [R002](https://doi.org/10.1038/s41588-024-01872-x) requires aligned treatment and control membership. The GM12878 validation isolates the ranking and selection operation. It does not establish study-level replication for those papers.

## Study index

The table combines the two labels in the [December 15 catalog](../catalog-20261215/tool-uses.tsv). Each linked number points to one article, supplementary file or released code location. Version strings and the original operation description are retained in the catalog. MACS3 callpeak, the earlier MACS2 2.1 series, study-specific processing and downstream interpretation remain outside this adapter comparison.

| Study | Reported use | Evidence |
|---|---|---|
| P003 | MACS3 CUT&RUN peaks and P-value tracks for SPIN-state comparisons | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12804090/) |
| P007 | MACS3 ATAC and CUT&Tag peaks on paired human alignments | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668659/) |
| P008 | MACS2 in pycisTopic for cell-type pseudobulk ATAC peaks and consensus | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893920/) |
| P011 | MACS2 END-seq peaks on BED tags | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645644/) |
| P013 | MACS2 narrow and broad ChIP peaks and broad input for the Hi-C workflow | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/) · [2](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11798873/fullTextXML) |
| P020 | MACS2 ChIP peaks using input controls before differential analysis | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/) |
| P023 | MACS3 duplicate removal and HMMRATAC, plus existing MACS2 score reuse | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893915/) |
| P032 | MACS2 for pooled CXXC1 and MED12 ChIP comparisons | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) |
| P044 | MACS2 ATAC calls after strand offsets | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11711094/) |
| P046 | MACS2 H3K4me3 anchor peaks and high-scoring peaks for cell-type analyses | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668669/) · [2](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13668669/fullTextXML) |
| P051 | MACS2 via Signac CallPeaks by annotated hub | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) |
| P092 | MACS2 via ArchR, then cell-type peak reproducibility and merging | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/) |
| P102 | MACS2 ATAC and histone peaks on accession-specific genomes | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549052/) |
| P110 | MACS3 broad ChIP peaks with species-dependent genome sizes | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/) |
| P133 | MACS3 ChIP peaks and a separate MACS2 paired-fragment ATAC analysis | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695660/) |
| P138 | MACS2 on individual and merged embryo replicates | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553301/) |
| P153 | Previously called MACS2 regions for overlap with ABC candidate elements | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447104/) |
| P155 | MACS2 on combined ChIP replicates alongside input sequencing | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/) |
| P163 | MACS2 bdgpeakcall on normalized CUT&Tag bedGraph | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525197/) |
| P171 | MACS3 paired ChIP comparisons against input controls | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447107/) |
| P187 | MACS2 on merged donor pseudobulk alignments, grouped by liver cell type | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) |
| P215 | MACS2 ATAC peaks from filtered and shifted alignments | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480806/) |
| P223 | MACS2 ATAC peaks after alignment filtering and duplicate marking | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339655/) |
| R002 | MACS2 pooled and per-individual histone calls and subsequent quantitative coverage | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387194/) · [2](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11387194/fullTextXML) · [3](https://raw.githubusercontent.com/bfairkun/ChromatinSplicingQTLs/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/rules/PeakCalling.smk#L1-L33) · [4](https://raw.githubusercontent.com/bfairkun/ChromatinSplicingQTLs/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/rules/PeakCalling.smk#L35-L55) |
| R021 | MACS2-derived group peaks and fragment counts for joint RNA and chromatin analysis | [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) · [2](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11578895/fullTextXML) |
| R045 | MACS2 on cell-type pseudobulk replicates for a human brain atlas | [1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12267058.1/PMC12267058.1.xml) |
