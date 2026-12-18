# ChIP peak and MUC5AC VNTR motifs

Run `chip-motifs --help` with the OmicsMatic JAR. Use new output directories. The native commands need Java 17 or later. The original tools require private Linux installations.

**Check WARNINGS.md and analysis-status.json first.** SKIP3 means a dependency or input is unavailable. Restore it only when allowed, otherwise skip the analysis. FAIL2 means check arguments, inputs, release, logs, permissions and timeout before retrying. NO_RESULT is a valid empty finding. A successful ChIP run can have zero DREME motifs. Check the combined summary and the separate DREME count. Keep outputs private as upstream files may contain sequences. No private programs, motif databases or primary data are distributed here.

## Reproduce the paper settings that are known

[P013 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/#Par110) use 200 bp around each summit and a 1 kb upstream shift, excluding blacklist intersections. Use the same assembly throughout.

```sh
java -jar "$JAR" chip-motifs peaks --peaks sample.narrowPeak --sizes chrom.sizes --blacklist blacklist.bed.gz --out paired
java -jar "$JAR" chip-motifs chip --runtime "$OLD" --primary primary.fa --control control.fa --background background.bfile --database jaspar.meme --out chip
java -jar "$JAR" chip-motifs dreme --runtime "$OLD" --primary chip/reports/seqs-centered --control chip/reports/control-centered --out dreme
```

Use BED half-open coordinates. The summit is column 2 plus the zero-based column 10 offset. Shift toward smaller coordinates on either strand. Remove the pair if either window is out of bounds or masked. Inspect pairs.tsv and counts.tsv. Extract primary.fa and control.fa from foreground.bed and background.bed in order, with the same BED4 identifiers. Check the assembly and correct pairing yourself. The ChIP adapter checks unique names, equal counts and lengths. Compare centered counts in the manifest. Masked windows may drop out independently, so standalone DREME allows different group sizes. Supply uncompressed FASTAs containing A/C/G/T/N. Supply the appropriate Markov background and JASPAR CORE database in MEME format. The precise database revision and Markov order are uncertain.

Use the [4.12.0 distribution](https://meme-suite.org/meme/meme-software/4.12.0/meme_4.12.0.tar.gz) as a compatible interpretation. The paper does not identify the exact release. [5.3.0 replaced DREME with STREME](https://meme-suite.org/meme/doc/release-notes.html). The ChIP command sets `-nmeme 600 -meme-mod zoops -meme-minw 6 -meme-maxw 18 -meme-maxsize 50000000 -dreme-e 0.00001 -dreme-m 20`. The 600 limits sequences sent to MEME. The historical suite centers 100 bp for MEME and DREME and retains the 200 bp windows for CentriMo. Standalone dreme uses those already centered sequences and the same thresholds. The pipeline runs the suite's own subsidiary programs. Check reports/progress_log.txt and reports/summary.tsv for pipeline results. motifs.tsv summarizes DREME only in both cases. A nonzero stage status fails the analysis even if the main script exits successfully.

[P235](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) describes STREME 5.5.4 on intronic MUC5AC VNTRs. H3 means haplogroup 3. Supply the groups and explicitly select widths between 3 and 30. Widths, exact contrast, full sequence inputs and study output are unconfirmed. Do not infer widths from the note or present a sensitivity run as a reproduction.

```sh
java -jar "$JAR" chip-motifs streme --runtime "$NEW" --primary H3.fa --control other.fa --minw "$MIN" --maxw "$MAX" --out streme
java -jar "$JAR" chip-motifs vntr --words words.tsv --sequences tracts.fa --groups groups.tsv --out audit
```

For STREME, motifs.tsv preserves reported test values and marks absent holdout statistics NA. Inspect reports/streme.xml and upstream.log. For the independent literal-word audit, transcribe all five words in [Note S1, p. 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc1.pdf#page=2) as TSV with headers `id` and `word`. The note calls them 24-mers but prints 30 bases each. Join line wraps. Java verifies the complete unordered list by SHA-256. Supply full unambiguous tracts of at least 30 bases and an exact TSV mapping of FASTA first-token identifiers with headers `id` and `group`. Include both H3 and non-H3. sequences.tsv counts overlapping matches on both strands. summary.tsv records record-level prevalence and exclusivity in the supplied set. It does not establish genotyping accuracy.

## Private runtime

Review [the license](https://meme-suite.org/meme/doc/copyright.html) first. Use a private, isolated Linux environment and trusted files. The legacy release requires end-of-life Python 2.7. Install the build toolchain, Perl with XML::Simple, XML::LibXSLT and Log::Log4perl, Python 3 with tar extraction filters, zlib, libxml2, libxslt development files and xsltproc. Optional logo conversion requires a working Ghostscript or ImageMagick installation. Missing PNGs do not invalidate numeric results. Keep the runtime dependencies on PATH and PERL5LIB as appropriate.

```sh
python3 docs/literature/chip-motifs/prepare.py --release 4.12.0 --prefix "$OLD" --accept-academic --download
python3 docs/literature/chip-motifs/prepare.py --release 5.5.4 --prefix "$NEW" --accept-academic --download
```

Replace --download with --archive FILE for a verified offline build. Use --attest-existing only to confirm an unmodified installation from that exact archive. The receipt binds the archive and selected executables. Keep the whole installation trusted and unchanged. The CLI never installs tools automatically. Use --timeout SECONDS to change the 86400 second limit.

## Check the installation

```sh
python3 docs/literature/chip-motifs/verify.py --jar "$JAR" --old "$OLD" --new "$NEW" --archive meme_4.12.0.tar.gz --out private-check
```

The verifier uses Klf1-200.s in release order. It takes bases [150,350) of records 1 through 100 and [0,200) of the next 100 for a software control. The controls are independent windows, outside the study. It uses the bundled JASPAR CORE 2014 vertebrate file and an order-zero background derived from the controls. The historical pipeline centered 85 records per group. Its summary and centered FASTAs matched direct execution byte for byte. DREME gave no discoveries there. On the separately supplied 169-record Klf1-200-100.s and shuffled control it returned two. STREME used 8 to 15 bases for this control and returned four motifs. The verifier compares IDs, widths and P and E values with the original XML. Keep the reports private.

The native BED check on the [GSM723015](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM723015) mouse control retained 38,997 of 39,076 pairs after 5 boundary and 74 blacklist exclusions. The word transcription control compared each of five complete printed words against the entire list. Neither check establishes original cohort results.
