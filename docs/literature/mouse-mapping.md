# Mouse assembly placement and EU-seq alignment

Use `mouse-mapping --help` in the OmicsMatic JAR. Use a fresh output directory for each command. These operations cover the mapping steps from [P164](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597820/#Sec16) and [P113](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695661/).

**Read WARNINGS.md and analysis-status.json before using output.** SKIP3 means restore the missing files or executable if permitted, otherwise skip. FAIL2 means check inputs, installed versions, permissions and step logs before retrying. NO_RESULT preserves zero calls, including ties and unmapped queries in the audit as appropriate. Check memory and disk capacity before building or using learned indexes. Keep input data and indexes private.

## Installing the original releases

On Linux x86-64, use Python 3 with tar data filters, CMake, a C++17 compiler, GSL and zlib development files. The installer never uses system package management. Download only when permitted.

```sh
python3 docs/literature/mouse-mapping/prepare.py --tool mashmap --prefix "$MASH" --download
python3 docs/literature/mouse-mapping/prepare.py --tool bwa-meme --prefix "$BWA" --download
```

For offline use replace --download with --archive FILE. Only attest a private installation you trust using --attest-existing with its archive. The project checks the exact archive and executable receipts. It does not install software automatically. Runtime commands accept --threads N (default 2) and --timeout SECONDS per stage (default 86400).

## P164 chromosome placement

```sh
java -jar "$JAR" mouse-mapping mashmap --queries unplaced.fa --targets chromosomes.fa --runtime "$MASH" --out placed
java -jar "$JAR" mouse-mapping summarize --queries unplaced.fa --targets chromosomes.fa --paf placed/map.paf --out audit
```

Use one target record per chromosome scaffold and unique first-token FASTA names. Supply assemblies from the same strain. The [original MashMap 3.1.1](https://github.com/marbl/MashMap/releases/tag/v3.1.1) workflow applies `--pi 95 -f one-to-one`, retaining its native filtering and approximate mappings. Keep the default PAF tags. The version can retain estimates below 95% and emit a block length different from either span after clipping. Do not discard such records or treat column 10 as a sequence match count.

The paper summed alignment lengths without specifying which field. Java ranks by summed column 11 for each query and chromosome. scores.tsv includes summed spans and interval unions on both axes to show overlap and clipping sensitivity. Repeated PAF rows contribute repeatedly to sums and are counted separately. All tied maxima remain marked. queries.tsv includes UNMAPPED queries. The original Hi-C evidence and manual placement decisions are separate.

## P113 EU-seq

```sh
java -jar "$JAR" mouse-mapping index --reference mm10.fa --runtime "$BWA" --out mm10-index
java -jar "$JAR" mouse-mapping align --index mm10-index --reads trimmed.fq.gz --mask rRNA-tRNA.bed --runtime "$BWA" --out eu
java -jar "$JAR" mouse-mapping filter --sam eu/aligned.sam --mask rRNA-tRNA.bed --out independent
```

Supply pretrimmed FASTQ, optionally with --reads2 for matched mates. **Each read must be at most 301 bases.** The adapter rejects longer reads to avoid truncation by the pinned reader. Choose an aligner that supports the full read length instead. The [original BWA-MEME 1.0.4](https://github.com/kaist-ina/BWA-MEME/releases/tag/v1.0.4) uses a learned suffix array with P-RMI training. The workflow selects memory mode 1, `-7` for learned seeding and `-Y` to soft clip supplementary alignments. The study did not specify the memory mode. Verify model loading in align.log. Reuse the index with its original installation.

Filtering keeps SAM records of mapping quality at least 10 and then removes hits overlapping the supplied combined rRNA/tRNA BED, using an unstranded, unsplit reference span. Mask coordinates must match the reference. Without --mask this exclusion is skipped with a warning. Inspect counts.tsv, aligned.sam and filtered.sam. Subsequent gene-body counting, RNA normalization and differential analysis are separate operations.


## Reproduce the software comparisons

Use plain Linux command lines in an empty directory. Set `JAR`, `MASH` and `BWA` to absolute paths, `D` to the directory containing [the scripts](mouse-mapping/verify.py), and make both private bin directories available on PATH. The verifier requires the operation recorded in the manifest and the raw output for each adapter comparison. It writes a new JSON file only on success.

### P164

Download the original compressed GenBank FASTAs for [C57BL/6J](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_964188535.1/) and [CAST/EiJ](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_964188545.1/) as `c57.fa.gz` and `cast.fa.gz`. Use the [original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597820.1/41588_2025_2367_MOESM3_ESM.xlsx) as `P164.xlsx`. The [study script](mouse-mapping/study.py) requires openpyxl and verifies all three source hashes. For each of 19 autosomes per strain, it takes the first run of exactly 100 Ns ending within the ST13 upper boundary. If this gap starts at or beyond the ST13 lower boundary, the sequence before the gap is the query and the remaining sequence after the gap is its chromosomal target. Other chromosomes remain intact as targets. See selection.tsv for the exact coordinates and decisions.

```sh
for s in c57 cast
do
  python3 "$D/study.py" --strain "$s" --genome "$s.fa.gz" --supplement P164.xlsx --out "$s"
  mashmap -r "$s/targets.fa" -q "$s/queries.fa" --pi 95 -f one-to-one -t 2 -o "$s-direct.paf"
  java -jar "$JAR" mouse-mapping mashmap --runtime "$MASH" --targets "$s/targets.fa" --queries "$s/queries.fa" --out "$s-map"
  python3 "$D/verify.py" placement --operation mashmap --direct "$s-direct.paf" --selection "$s/selection.tsv" --result "$s-map" --out "$s-check.json"
done
```

Compare `summarize` on the same PAF with `--operation summarize`. The verifier compares the multiset of raw mappings for the adapter, then calculates all five length scores, ranking flags, ties and query totals independently.

| Final assembly | Held-out queries | PAF rows | Query–target pairs | Top target agrees with deposit | Top set changes across length definitions |
| --- | ---: | ---: | ---: | ---: | ---: |
| C57BL/6J | 10 | 2,231 | 98 | 1 | 0 |
| CAST/EiJ | 13 | 2,476 | 183 | 0 | 3 |

**Do not infer chromosome placement accuracy from these figures.** The comparisons use terminal segments of final deposited assemblies. The original unplaced queries, pre-curation scaffolds and Hi-C support were unavailable for this test. The poor agreement with deposited locations makes these score-only assignments unsuitable for replacing the final placements.

### P113

The control uses the first 100,000 four-line records of [SRR28464538](https://www.ebi.ac.uk/ena/browser/view/SRR28464538), a single-end mouse ESC control from [GSM8170899](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8170899). Verify the complete [ENA FASTQ](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR284/038/SRR28464538/SRR28464538.fastq.gz) first (1,430,402,157 compressed bytes, MD5 `d74c2892b8848219dbd2cac6a90f4572`). The uncompressed prefix SHA-256 is `7c0c512666f9d6132163b624caeb90d04ec368fa2c547499c80727d5f5e2ab2f`. Use [UCSC mm10 chromosome 1](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/chromosomes/chr1.fa.gz) and the [mm10 RepeatMasker table](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz). The 448 chr1 rRNA and tRNA records form an explicit proxy for the exclusion mask. No trimming was applied to this raw test subset. Whole-genome mapping quality, gene counts and biological conclusions cannot be inferred from this control.

**Memory warning.** With a 64 GiB virtual-memory limit, the trainer failed and the adapter withheld the index. Training the single chromosome at a 160 GiB limit succeeded in the direct comparison. Check available RAM, job limits and scratch space before running. Increase resources only if permitted, otherwise skip training and use a compatible previously verified index. Keep each index with its runtime receipt.

```sh
gzip -dc SRR28464538.fastq.gz | head -n 400000 | gzip -n > observed.fq.gz
gzip -dc chr1.fa.gz > chr1.fa
gzip -dc rmsk.txt.gz | awk -F '\t' '$6=="chr1" && ($12=="rRNA" || $12=="tRNA") {print $6"\t"$7"\t"$8}' > mask.bed
mkdir direct
cp chr1.fa direct/ref.fa
(
  cd direct
  bwa-meme_mode1 index -a meme ref.fa -t 2
  bwa-meme-train-prmi --threads 1 --data-path . ref.fa.suffixarray_uint64 ref.fa.suffixarray_uint64 pwl,linear,linear_spline 268435456
)
bwa-meme_mode1 mem -7 -Y -t 2 -o direct.sam direct/ref.fa observed.fq.gz
java -jar "$JAR" mouse-mapping index --reference chr1.fa --runtime "$BWA" --threads 2 --out learned
python3 "$D/verify.py" index --direct direct --result learned --out index-check.json
java -jar "$JAR" mouse-mapping align --runtime "$BWA" --index learned --reads observed.fq.gz --mask mask.bed --out comparison
python3 "$D/verify.py" eu --operation align --direct direct.sam --result comparison --mask mask.bed --samtools "$SAMTOOLS" --bedtools "$BEDTOOLS" --out alignment-check.json
```

Use absolute executable paths for [SAMtools 1.4](https://github.com/samtools/samtools/releases/tag/1.4) and BEDTools 2.31.1. Compare the native filter separately with `--operation filter`. The check preserves the order and content of every SAM alignment record, omitting only headers that include run-specific paths. Of 100,120 records including 120 supplementary records, 92,197 fell below MAPQ 10 and 511 more overlapped the mask. The remaining 7,412 matched the original utilities in order and content.
