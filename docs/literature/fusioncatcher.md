# FusionCatcher 0.99.7c human reports

**Check the report revision before using the transcript count.** The archived summary says 25 transcripts. The final table from the same release contains 20. Both contain 17 gene pairs. The original filter converts the [earlier table](https://github.com/ndaniel/fusioncatcher/blob/fa492e7ac41bccbed6f5ce98046535d5f05328d5/test/final-list_candidate-fusion-genes.txt) into the exact [later table](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/test/final-list_candidate-fusion-genes.txt). Its [saved summary](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/test/summary_candidate_fusions.txt) matches the earlier input. The only differing line is 23. This establishes how to reproduce the discrepancy. It does not establish how the authors generated the files.

The [R006 AML supplement, page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7) lists FusionCatcher 0.99.7c among seven fusion callers. It appears in 47 of the 49 displayed workbook groups. See [fusion reports](fusion-reports.md) for the counting rules. These groups cannot establish participant counts or study eligibility.

The native Java commands cover prepared evidence and existing human reports. Skip discovery from reads, alignments, sequence annotation, effect prediction and participant-level replication. No external caller, aligner or Python installation is needed for these commands. Use Java 17 or later and one sample per invocation.

## Start with a final report

Supply a 16-column tab-delimited file with the [release header](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/test/final-list_candidate-fusion-genes.txt#L1). Use the original order. Inputs can be compressed with gzip if they have a `.gz` suffix. The following examples use the control filenames in [sources.json](fusioncatcher/sources.json). Replace them with the corresponding files from your sample. Choose a fresh output directory each time.

```sh
java -jar omicsmatic-0.4.1.jar fusioncatcher summarize --input release.tsv --expected-summary original-summary.txt --out reported
java -jar omicsmatic-0.4.1.jar fusioncatcher filter --input early.tsv --expected-summary original-summary.txt --out filtered
```

* **summarize** preserves every row. It writes `final-list_candidate-fusion-genes.txt`, `summary_candidate_fusions.txt`, `pairs.tsv` and `summary.tsv`. The optional comparison checks lines, ignoring newline conventions. Differences are recorded by line number in `summary-differences.tsv` and flagged in `WARNINGS.md`. The supplied summary remains unchanged.
* **filter** runs the [20-base filter](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/bin/filter-wiggle.py#L125-L161) before summarizing. See `decisions.tsv` for the first earlier retained row that suppressed a candidate. Both coordinates must be within 20 bases inclusive on matching chromosomes and strands. The earlier row must have at least as many spanning pairs and at least as many unique reads. A later description containing the literal lowercase text `exon-exon` bypasses suppression. The release concatenates the ordered gene IDs without a separator. A warning identifies collisions between different ID pairs.
* The [summary algorithm](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/bin/build_summary.py#L117-L218) uppercases ASCII symbols and counts unordered gene pairs. It displays the first orientation seen. Transcripts are distinct ordered symbols and junction coordinates. Reverse orientations count separately. Self-pairs are reciprocal. The four flags aggregate across rows for a pair and can overlap. Literal substring rules include the historical spelling `conjoing` and match `known` inside `unknown`. Inspect source labels before interpreting them. Optional organism-mapping text is outside this human candidate summary.

To compare with other callers, point a [fusion-reports manifest](fusion-reports.md) at the final 16-column output. A single input supplies at most one vote per unordered pair.

## Start with prepared method reports

For the [original evidence merge](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/bin/merge_reports.py#L283-L440), use a tab-separated Bowtie report and the matching candidate list. Supply all evidence routes used by your analysis. The example starts with a long report and then consolidates it.

```sh
java -jar omicsmatic-0.4.1.jar fusioncatcher merge --bowtie bowtie.tsv --candidates candidates.tsv --ambiguous ambiguous.tsv --star support.tsv --long-report --out long
java -jar omicsmatic-0.4.1.jar fusioncatcher squish --input long/merged.tsv --out reduced
```

| File | Required fields in input order |
|---|---|
| `--bowtie` | Header and 13 columns. Two symbols, two gene IDs, two exon IDs, two points, spanning pairs, unique reads, longest anchor, method and sequence. |
| `--candidates` | Header and at least seven columns. Two gene IDs, spanning pairs, two symbols, description and status. Only `further_analysis` rows qualify, ignoring case. |
| `--ambiguous` | Optional, headerless. Two gene IDs and common mapping read count. Missing counts default to zero. |
| `--blat`, `--star`, `--bowtie2`, `--bwa`, `--spotlight` | Optional, named support columns from the [release reader](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/bin/merge_reports.py#L51-L109). Method names identify the source of existing reports. |

Positions use `chromosome:position:strand` in the merged and final reports. Use integer coordinates and + or - strands. In supplementary method reports, strand 1 maps to + and other nonempty values to -. Candidate and common-read lookups use unordered gene IDs and the last qualifying entry. A missing qualifying candidate is an error.

Supplementary evidence passes with at least two unique reads **or** an anchor of at least 40, followed by a two-pair minimum. Use the settings from your original run. The standalone script defaults can be overridden with `--anchor2`, `--supporting-reads-star` and `--supporting-pairs-star`, replacing `star` with the route name. Setting either read or anchor minimum to zero permits every nonnegative row through the first test. The pair minimum still applies.

The stable ordering is descending pairs, ascending symbols, descending unique reads, descending anchor and ascending method. The default merge also consolidates rows with identical ordered points and gene IDs. It preserves the leading evidence, joins distinct sorted methods and fills missing exon IDs from the last eligible donor. Locus names and distance labels follow the release rules. Use `--long-report` to preserve separate rows. Review `decisions.tsv` for threshold exclusions and consolidation.

**Stop at the 15-column intermediate if annotations are unavailable.** The [original pipeline](https://github.com/ndaniel/fusioncatcher/blob/fb29aba0439a60691483ba1991f270373a99f2c4/bin/fusioncatcher.py#L11597-L11669) adds readthrough labels, exon information and predicted effects before filtering. Supply a genuine annotated 16-column report for that operation.

## Diagnostics and replay

Read `analysis-status.json` and `WARNINGS.md`. For SKIP3 restore missing files or skip. For FAIL2 check inputs, option names and output paths, then use a new destination. NO_RESULT means a completed run with no retained rows. Inspect the input, criteria and decision log. A summary mismatch is a warning even when the analysis completes. Check the file revision and optional sections.

The [offline verifier](fusioncatcher/verify.py) needs Python 3.11 or later, Java and the four files listed under `files` in [sources.json](fusioncatcher/sources.json). Save them under the indicated keys in a directory named `controls`. It generates the synthetic method inputs, checks the release and earlier summary, and compares the resulting reports to SHA-256 hashes from the original scripts run with CPython 2.7.18.

```sh
python docs/literature/fusioncatcher/verify.py --inputs controls --jar omicsmatic-0.4.1.jar --out verified.json
```

The 13 original outputs cover three filters, six summaries and four evidence merges. A separate consolidation of the 720-row long report reproduces the 156-row default result. Adjusted thresholds yield 162 rows. The independent [EnFusion example](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/test_data/test/fusioncatcher/final-list_candidate-fusion-genes.txt) has 355 transcripts across 150 pairs, including 38 reciprocal, 62 known, 41 questionable and 28 readthrough pairs. These controls are independent of the R006 participants.
