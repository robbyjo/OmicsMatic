# ChIP_Zwart 0.1.2 and the P020 paired-end ChIP-seq analysis

**Check the read names, reference, tool versions and thresholds before interpreting output.**
The [Nature Methods section](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/)
reports BWA 0.5.10, Picard 2.19.0, MACS2 2.1.2, deepTools 2.5.3 and q < 0.01.
The [0.1.2 release](https://github.com/sebastian-gregoricchio/ChIP_Zwart/tree/381b294ae510425e4b540062f10d84c3f80a28e7)
uses different versions. The [GSE260484 records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260484)
say q < 0.001 and describe excluding overlapping peaks. The released workflow subtracts
blacklisted bases, which can split a peak or leave a shortened interval.
Preserve these differences when comparing results.

**SKIP3** means a prerequisite is unavailable. Supply the readable inputs, indexed
reference and pinned Linux environment if permitted. Otherwise skip this analysis.
**FAIL2** means invalid inputs, a version mismatch, a failed rule or a failed comparison.
Check stderr, `WARNINGS.md`, `analysis-status.json` and any `chip-zwart.log` before retrying
in a new output directory. Failed workflow runs discard partial results. Argument and
output-path errors can occur before a status file exists. Logs and paths can identify
local samples. Keep them private.

## Inspect supplied calls in Java

```sh
java -jar "$JAR" chip-zwart peaks --directory calls --out audit --no-config --no-log
```

Supply one directory containing plain or gzip-compressed `.narrowPeak` files.
Read `peaks.tsv` by file and `summary.tsv` for totals. A row is a supplied interval.
The ninth column is −log10(q). The two strict comparisons are >2 and >3.
Keep original scores above 1,000 and inspect out-of-range summit offsets.
A merged width measures the union of intervals within a file. A sum over libraries
can count the same bases repeatedly. Deposited intervals cannot recover pre-subtraction
FRiP, the exact original command or a differential binding test.

```sh
java -jar "$JAR" chip-zwart qc --bam marked.bam --sample T000001 \
  --peaks raw.narrowPeak --mode narrow --blacklist mask.bed \
  --out raw-qc --no-config --no-log
```

Use complete BAM data and the original newline-terminated MACS2 calls with zero-based,
half-open intervals. Use `--mode broad` with broadPeak. The Java check follows
[the paired-end QC rules](https://github.com/sebastian-gregoricchio/ChIP_Zwart/blob/381b294ae510425e4b540062f10d84c3f80a28e7/workflow/peakcalling.snakefile#L1022-L1098).
FRiP counts mapped alignments overlapping raw peaks divided by all mapped alignments
in the provided BAM, including marked duplicates. Each alignment counts at most once.
Genome coverage sums raw widths over 2,945,849,067. The reported values have three
and five decimal places respectively. Inspect `all_samples_FRiP_report.tsv` and the
subtracted `peaks_chr.*Peak`. The workflow adds chr for short contig names except MT
and carries original metadata onto the fragments, including the original summit offset.

## Run both upstream workflows

Use a private Linux x86-64 directory, micromamba, Python 3.11+, Java 17+ for the CLI,
Bash, bc, mawk and standard system utilities. Use paths without spaces or shell
metacharacters and avoid the substring `gz` in the working directory. The release
uses that substring when deriving the BWA reference name. Plan for the full FASTA,
indexes, staged read copies, intermediate alignments and output.

```sh
D=docs/literature/chip-zwart
python3 "$D/install.py" --micromamba /path/to/micromamba --out runtime --allow-download
gzip -dc inputs/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz > genome.fa
runtime/bin/samtools faidx genome.fa
runtime/bin/bwa index genome.fa
gzip -dc inputs/hg38-blacklist.v2.bed.gz | sed 's/^chr//' > mask.bed
```

The installer verifies the release archive and 235 package digests from
[linux-64.lock](chip-zwart/linux-64.lock). For an offline installation set
`MAMBA_ROOT_PREFIX` to a populated cache, supply `--archive upstream.tar.gz`
and omit `--allow-download`. Keep the private runtime separate from system Python
and Java. The lock uses Python 3.8.19 and OpenJDK 11 for the upstream programs.
Restore the exact reference or build new indexes together. The adapter checks contig
names and lengths, records hashes and requires unprefixed GRCh38 chromosomes.
Matching lengths alone cannot prove that an index belongs to an assembly.

Use a tab-separated sample sheet. Relative paths start at the sheet's directory.
Repeat a shared input with the same ID and mate files. Each target occurs once.
Use one UMI convention across all gzip-compressed FASTQs.

```tsv
target_id	input_id	mode	target_r1	target_r2	input_r1	input_r2
GSM8118205	GSM8118225	narrow	ena/SRR28152562_1.fastq.gz	ena/SRR28152562_2.fastq.gz	ena/SRR28152542_1.fastq.gz	ena/SRR28152542_2.fastq.gz
```

* `--umi present` expects a terminal colon and ACGTN tag in the first read-name token
  before an optional mate suffix. The upstream UMI rule expects that colon.
* `--umi ena` restores paired Illumina names from the second token after a run.spot
  identifier. It expects instrument, run, flow cell, lane, tile, x, y and tag with
  colon separators and /1 or /2. Confirm the suffix really is a molecular tag.
* `--umi absent` keeps the original read names and selects the non-UMI branch.
  A run.spot wrapper can hide the instrument coordinates from duplicate marking.

```sh
java -jar "$JAR" chip-zwart run --samples samples.tsv --umi ena \
  --runtime runtime --genome genome.fa --blacklist mask.bed \
  --out results --no-config --no-log
```

The one-core adapter binds the hg38 FASTA and blacklist paths in private copies of
the pinned rules. It uses Cutadapt 4.2, BWA 0.7.17, MAPQ ≥20, GATK 4.3.0.0
duplicate marking and MACS2 2.2.7.1 BAMPE with q = 0.01 and all duplicates retained.
It supplies the filtered BAMs directly to peak calling and produces raw and RPGC
50-base tracks with deepTools 3.5.1. With multiple targets, it requests the upstream
raw merge before QC creates extra files matching the merge wildcard. The default
timeout for both workflows together is 86,400 seconds. Set `--timeout-seconds`
to change it. Inspect `id-map.tsv` for aliases, read counts and input hashes,
`DNAmapping/02_BAM`, `peakcalling/04_Called_peaks` and `native-qc`.
The adapter checks the Java QC report and subtracted calls against the upstream bytes.
The YAML files record temporary paths used for this invocation.

## Reproduce the P020 checks

See [the source manifest](chip-zwart/sources.json) for the DOI, release commit,
reference versions, ENA accessions, sizes and digests. Put the listed files in
`inputs` with their recorded names. The ENA report may reorder its 70 rows.
Compare the records by accession. Check each FASTQ against its published MD5.
The full GEO check uses the deposited archive and SOFT metadata. It checks the 66
processed target files independently and accounts for all four controls.

```sh
python3 "$D/verify_peaks.py" --java "$(command -v java)" --jar "$JAR" \
  --archive inputs/GSE260484_RAW.tar --soft inputs/GSE260484_family.soft.gz --out study.json
python3 "$D/verify.py" prepare --inputs inputs --pairs 1000000 --out prepared
python3 "$D/verify.py" direct --prepared prepared --runtime runtime --genome genome.fa --out direct
java -jar "$JAR" chip-zwart run --samples prepared/samples.tsv --umi ena \
  --runtime runtime --genome genome.fa --blacklist prepared/mask.bed --out paired --no-config --no-log
python3 "$D/verify.py" compare --prepared prepared --runtime runtime --direct direct \
  --result paired --out comparison.json
```

The paired check takes the first million pairs from TMX c-JUN replicate 3 and
the matched TMX input, chosen by compressed size. It compares header-free alignment
records, sampled RX tags against read names, four signal tracks, raw calls,
subtracted calls and FRiP with a separate invocation of the original workflows.
The test assumes the terminal nine bases encode the UMI. These FASTQ reads have
54 bases per mate. The paper describes 51. Ensembl release 112 and the Boyle Lab
hg38 v2 blacklist are explicit reference choices. The original laboratory indexes
are unavailable here. The prefix is a software comparison and can be biased by
read order. It cannot establish study-wide reproducibility or biological effects.
Broad and multi-target modes need separate study checks. Replicate averaging,
DiffBind testing and ChIPseeker annotation are independent downstream steps.
