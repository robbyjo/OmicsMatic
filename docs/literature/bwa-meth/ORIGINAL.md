# BWA-meth on measured human bisulfite reads

The repository accompanying P174 pins BWA-meth 0.2.2, BWA 0.7.17, SAMtools/HTSlib 1.11, Python 3.8.8 and toolshed 0.4.6. The qualification restored 31 exact Conda builds from that environment. After installation, the entire BWA-meth program body matched both the tagged upstream source and the authors' Bioconda build. The historical script is MIT-licensed. The independent human benchmark used GM12878 WGBS data from ENCODE. P174 describes enzymatic methylation sequencing in blood and provides an eight-thread alignment command. [Study pipeline environment](https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/blob/bf4280b304215de76843e9d646c92d1e1fa6d106/envs/nf.yaml) · [Program identity](ORIGINAL-SOURCE.json) · [Runtime](ORIGINAL-RUNTIME.json) · [31 dependency builds](ORIGINAL-PACKAGES.json)

## Running a directional library

```sh
java -jar omicsmatic-0.4.1.jar bwa-meth index \
  --reference GRCh38.fa --bwameth "$HOME/.local/opt/omicsmatic/bwa-meth/0.2.2/bin/bwameth.py" --out grch38-index

java -jar omicsmatic-0.4.1.jar bwa-meth align \
  --index grch38-index --read1 sample_R1.fastq.gz --read2 sample_R2.fastq.gz \
  --threads 8 --sort-bam true \
  --bwameth "$HOME/.local/opt/omicsmatic/bwa-meth/0.2.2/bin/bwameth.py" --out sample-align
```

The aligner performs in silico conversion, uses BWA-MEM, and restores reads against the input reference. `alignment.sam` preserves original alignment fields and strand tags. The sort option adds `alignment.bam`. For a single-end sample, supply its first read file. For an interleaved sample, supply one file with `--interleaved true`. Pair identifiers must satisfy the historical upstream reader's first-five-lines check. `--set-as-failed f` and `--set-as-failed r` flag alignments on the specified conversion strand. Extracting methylation calls and marking duplicate reads are subsequent steps. [Original release documentation](https://github.com/brentp/bwa-meth/blob/eb91baf0ebccf7a5b1ef17b6aae3c560a5776829/README.md)

**Read orientation warning.** For unmapped records also carrying the reverse-strand bit, the original 0.2.2 code writes the original as-sequenced bases and retains BWA's oriented quality string. Decoding sequence and quality assuming identical FLAG semantics can mispair bases and qualities. Recover these reads from the original FASTQ. This behavior affected 277 of the 50,000 primary human input reads and 26 primary records in the upstream tutorial. Every audited primary quality string had the expected SAM orientation. [Source recovery branch](https://github.com/brentp/bwa-meth/blob/eb91baf0ebccf7a5b1ef17b6aae3c560a5776829/bwameth.py#L375-L412) · [Original read and quality checks](ORIGINAL-INDEPENDENT.json)

**Reference name warning.** In this original release, contig identifiers containing a colon can be truncated in the SAM header. Lowercase leading `f` or `r` can also disappear from alignment names. In an independent alias control, all 388 mapped records were attributed to an all-N decoy. The packaged index and align commands reject these identifier forms. Rename the reference and associated annotations consistently, then rebuild. [Contig-name controls](ORIGINAL-CONTIG-NAMES.json)

A missing executable, interpreter or 0.2.2 environment produces exit code 3 with installation guidance. A modified index produces exit code 2 with recovery instructions. Read `WARNINGS.md` for the action recorded by the command. [Release diagnostic checks](ORIGINAL-DIAGNOSTICS.json)

## Independent comparisons

| Data | Results |
| --- | --- |
| Complete upstream example | Running the study-locked environment produced 92,801 alignment records, 92,759 mapped records and 91,775 properly paired records. The release README reports 92,791, 92,723 and 92,276 respectively. Its version of BWA and generating environment are unspecified. |
| ENCODE GM12878 biological replicate 2 | The first 25,000 matched pairs from ENCFF585BXF and ENCFF851HAT were selected in deposited order. Runs against the entire 46,709,983-base GRCh38 chromosome 21 tested paired-end input, single-end input, both strand-failure settings and a 2,000-pair interleaved subset. The restricted reference changes multimapping and apparent mapping yield. |
| Independently deposited human GEM alignments | 512 distinct primary query names were recovered from ENCFF205TUV at deposited MAPQ ≥30 and realigned within the first 300 kb of GRCh38 chromosome 1. BWA-meth mapped 388. Of these, 363 matched reference start and strand exactly and 347 also matched CIGAR. Among 302 BWA-meth MAPQ ≥30 queries, 294 matched the original start and strand. The selection and target region condition these figures. |

The packaged comparison covers three reference preparations and indexes, six converted FASTQ streams and eight complete alignment profiles. It checks every SAM and BAM alignment field and optional tag and compares the scientific headers. SAM program command lines record run-specific absolute paths. The public report records counts, input hashes and methods. The eight profiles produced 319,240 SAM records and the same number of records in their sorted BAMs. The privately retained scientific archive holds the reads and per-read alignments. [Upstream example](https://github.com/brentp/bwa-meth/tree/eb91baf0ebccf7a5b1ef17b6aae3c560a5776829/example) · [ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR890UQO/) · [Published GEM alignment](https://www.encodeproject.org/files/ENCFF205TUV/) · [Complete comparison](ORIGINAL-COMPARISON.json) · [Independent numerical checks](ORIGINAL-INDEPENDENT.json)

## Restoration

Use the listed GCS generations to restore reusable public references. The open-access original release includes its source and tutorial fixture. Use system Python 3.12 for the recovery and verification scripts. The restored BWA-meth executable uses its own study-pinned Python 3.8.8. In a fresh Linux directory, run `original_install.py WORK PREFIX`, `original_source.py WORK`, `original_human.py WORK`, `original_published_locus.py WORK` and `original_direct.py WORK`. Supply the qualified JAR to `original_packaged.py WORK JAR NEW_LABEL`. The helpers default to the user-private runtime path shown above. Run `original_evaluation.py WORK` to reproduce the comparison with the release README and deposited GEM alignments. [Verified reusable references](ORIGINAL-REFERENCES.json) · [Raw data selection](ORIGINAL-HUMAN.json) · [Deposited alignment selection](ORIGINAL-LOCUS-REFERENCE.json) · [Private scientific recovery](ORIGINAL-RETENTION.json)
