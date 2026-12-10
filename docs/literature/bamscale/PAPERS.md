# Strand-specific END-seq coverage in P011

The Nature study *MMEJ repair of breaks at TA repeats maintains ecDNA and cancer fitness* reports using BAMscale to generate reads-per-million (RPM) coverage tracks. The frozen corpus contains one such attribution, in paragraph 61 of P011's END-seq analysis methods. The paper gives no BAMscale version, flags, bin width or strand convention. [Paper](https://doi.org/10.1038/s41586-026-11048-8) · [Full-corpus source audit](STUDY-SOURCE-ROLES.json)

The authors' public Snakefile supplies a second, directly testable definition of their strand tracks. It retains alignments with MAPQ of at least 3, removes reads overlapping their hg19 blacklist, and excludes haplotype, random, unplaced and mitochondrial contigs by name. BEDTools converts each remaining alignment into a BED6 span. The script counts records **across both strands after filtering**, uses one factor of one million divided by that count, runs `genomecov -bg` for each strand, and converts the results to bigWig. Both strand tracks contain positive coverage values. [Pinned Snakefile](https://github.com/Gang-Zhen/ENDseq/blob/11d67b12d0700c3a367454540d3570cc4bf15bcd/ENDseq_pipeline_pub/Snakefile) · [Author annotations](https://github.com/Gang-Zhen/ENDseq/tree/11d67b12d0700c3a367454540d3570cc4bf15bcd/ENDseq_pipeline_pub/anno_files)

## Run the analysis

```sh
java -jar omicsmatic-0.4.1.jar bamscale endseq --mode author \
  --bam aligned.sorted.bam --blacklist hg19.BLACKLISTED.MERGED.bed --out author-tracks
```

Use `--region chr8:127433703-129010006` to report the stated ecDNA locus as a zero-based, half-open interval. This restricts the output and keeps the denominator from the whole input library. The command writes `positive.bw`, `negative.bw` and `summary.tsv`. The summary gives the MAPQ threshold, excluded and retained counts, and normalization factor. Supply the paper's blacklist to reproduce its exclusion rule.

For the original BAMscale release, use an indexed, coordinate-sorted BAM and explicitly select the normalization. The upstream operation also writes a log2 track. Java `--mode bamscale` computes the two strand tracks for single-end input. BAMscale 0.0.9 assigns single-end strand labels in the reverse orientation to the BED6 workflow and has different CIGAR, bin and filtering rules. Choose the command corresponding to the track definition you want. [Upstream commands and warnings](ORIGINAL.md)

## Human cell-line comparison

The public vehicle-control COLO320DM sample SRR39990697 contains 47,856,302 single-end reads. The bounded benchmark uses the first 250,000 complete reads in accession order. Its RPM denominator is the number of alignments retained from those reads. The separate whole-library analysis uses the complete retained-read count. [SRA run](https://www.ebi.ac.uk/ena/browser/view/SRR39990697) · [BioProject](https://www.ebi.ac.uk/ena/browser/view/PRJNA1507177)

Trimmomatic 0.39 uses the authors' single-end TruSeq3 adapter, quality filters and 32-base minimum. The paper reports Bowtie2 2.2.5.1. This reconstruction uses the published 2.2.5 executable, `-N 1 -L 25`, and the archived 84-contig hg19 index. Independent BAM and BED6 filtering tests whether the retained alignments match. BEDTools 2.31.1 then generates the comparison signal for each strand. The authors' historical BAMscale invocation and version remain unknown. [Source files](STUDY-INPUTS.json) · [P011 restore instructions](STUDY-REFERENCES.json) · [hg19 reference](../macs3-hmmratac/PREPROCESS-REFERENCES.json) · [Preprocessing](../../../tools/literature/bamscale/study_preprocess.py) · [Independent comparison](../../../tools/literature/bamscale/study_qualify.py)


## Measured comparison

Of 250,000 input reads, 212,724 passed trimming and 176,226 alignments passed the published filters. The retained BAM and the independently filtered BED6 stream contained the same records. The RPM factor for both strands was 5.67453. The native bigWigs matched the BEDTools output at every covered base and every gap, including the coordinates and float32 values in the two tracks. [Preprocessing results](STUDY-PREPROCESS-250K.json) · [Independent track comparisons](STUDY-QUALIFICATION.json) · [NCBI sample provenance](STUDY-METADATA.json)

| Deposited strand convention | Retained alignments | Nonzero intervals | Covered bases |
|---|---:|---:|---:|
| Positive | 88,066 | 83,972 | 7,340,231 |
| Negative | 88,160 | 84,162 | 7,354,053 |

The native upstream-mode and author-mode implementations also passed 12 whole-input and regional comparisons against independent tools. The final adapter reproduced 15 directly generated upstream bigWigs byte for byte. [Native qualification](NATIVE-QUALIFICATION.json) · [Upstream qualification](ORIGINAL-QUALIFICATION.json) · [Offline build](BUILD-FINAL.json)

## Whole-library handover

Trimmomatic retained 40,611,200 of the 47,856,302 reads in SRR39990697. Bowtie2 mapped 37,419,700 reads (92.14%). Independent BAM and BED6 filters agreed on all 33,631,753 retained alignments, including 16,820,720 on the positive strand and 16,811,033 on the negative strand. The resulting whole-library RPM factor is 0.0297338. The track comparison uses this denominator across the reported chromosome 8 locus. [Trimming](STUDY-WHOLE-TRIM.json) · [Alignment](STUDY-WHOLE-ALIGN.json) · [Independent filters](STUDY-WHOLE-FILTER.json)

Across the reported chr8 interval (BED coordinates 127433703–129010006), Java and BEDTools 2.31.1 agreed at every base, including gaps. The positive track contained 458,862 intervals covering 1,557,914 bases. The negative track contained 463,091 intervals covering 1,557,168 bases. Both used the same 33,631,753-read denominator. The authors’ exact BAMscale version and flags remain unknown. [Whole-library strand comparison and track hashes](STUDY-WHOLE-QUALIFICATION.json)

The completed qualification recovered 19,235,344,384 bytes of measured free space across Windows and Linux (17.91 GiB). The Linux measurements span a shared filesystem with active analysis writes. The receipts list exactly what was removed and how to restore inputs. [Windows build and browser profile](CLEANUP-BUILD.json) · [Native comparisons](CLEANUP-NATIVE.json) · [Original comparisons](CLEANUP-ORIGINAL.json) · [Released public study intermediates](CLEANUP-STUDY-PILOT.json)

Whole-library cleanup recovered 16.25 GiB of measured free space. The complete aligned and filtered BAMs with indexes, both native bigWigs, the independent bedGraph tracks and provenance remain on the authorized Linux host in `/home/joehanesr/omicsmatic-study-data/bamscale-P011-SRR39990697-v1`. The cleanup receipt lists all 21 retained files with SHA-256 checksums and the seven exact GCS input generations verified before removal. [Retained files and restoration](CLEANUP-STUDY-WHOLE.json)
