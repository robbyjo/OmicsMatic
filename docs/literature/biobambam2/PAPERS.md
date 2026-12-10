# biobambam in three sequencing studies

Two of the 250 frozen papers identify biobambam2 by release. A third credits the biobambam family without a release. Each attribution below comes from the authors’ Methods. The corpus check also distinguished repeated availability statements and citations. [Source roles](SOURCE-ROLES.json)

| Paper | Sequencing data | Reported use |
| --- | --- | --- |
| P056 | Paired hybridization capture in mouse intestinal tissue | biobambam2 2.0.79 clipped adapters and marked PCR duplicates. BWA-MEM 0.7.17 aligned the reads to GRCm38. The paper separately analyzed human colorectal data, mouse amplicons and shallow whole-genome data. |
| P082 | Human acute myeloid leukemia, paired single-cell Strand-seq | The authors marked duplicates with biobambam and selected nonduplicated reads at MAPQ ≥10. Code availability specifies biobambam2 2.0.76. The authors’ patient and xenograft Strand-seq data require access to EGA EGAS00001007436. Their ArrayExpress release contains bulk RNA-seq. |
| P146 | Paired human skin exomes, Agilent SureSelect All Exon v5 | biobambam marked PCR duplicates following BWA-MEM alignment to hg38. Picard 1.131 computed duplicate statistics. The edition of biobambam remains unresolved. |

The audit checked 24 scripts and documentation files in the P056 release, nine in the P082 figure repository and 107 in the P146 repository. The published P056 workflow starts with the Pisces stitcher consuming previously aligned BAMs. The original software command lines for the capture preprocessing are preserved in the submitted CRAM headers. [P056 paper](https://doi.org/10.1038/s41586-025-09762-w) · [P056 code](https://github.com/fcLourenco/ENU_mutagenesis_decay_driver_mutations/tree/2dddfc4f3da6a553f26e5d65b44784e394f89aef) · [P082 paper](https://doi.org/10.1038/s41588-024-01999-x) · [P146 paper](https://doi.org/10.1038/s41588-023-01545-1) · [Versioned source checks](STUDY-SOURCES.json)

## P056 capture reads and duplicate calls

The authors deposited the mouse capture experiment under ENA PRJEB26559. The study reports 308-fold median target coverage across tumour and normal samples after excluding PCR duplicates. The supplement gives panel information and downstream analyses. It supplies no per-read clipping or duplicate-marking output for comparison. That output is available in the open CRAM. [Study archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB26559) · [Supplementary information](https://pmc-oa-opendata.s3.amazonaws.com/PMC12804087.1/41586_2025_9762_MOESM1_ESM.pdf)

ERR3524874 is a 989,495,116-byte original HiSeq 4000 hybrid-capture CRAM for female mouse intestinal tissue. Its complete contents and CRAI matched the ENA checksums. The full lane contains 51,297,250 QC-passing alignments, of which 12,161,933 have the duplicate flag. A further 9,853 alignments failed instrument QC. The deposited header identifies adapter detection, physical clipping before BWA-MEM, sequence reinsertion, coordinate sorting with mate support, and streaming duplicate marking. The source programs were `bamadapterfind`, `bamadapterclip`, `bam12auxmerge clipreinsert=1`, `bamsormadup` and `bamstreamingmarkduplicates`. [Run and archival links](https://www.ebi.ac.uk/ena/browser/view/ERR3524874) · [Program arguments and whole-lane evidence](STUDY-INPUTS.json)

We checked every paired primary alignment with both mates in GRCm38 chromosome 18, bases 34,000,000–36,000,000. Decoding the indexed region from the complete CRAM produced the same BAM bytes as an independent ENA range extraction. This retained 103,488 pairs with 75 bases per mate. Input reconstruction preserved the original molecular orientation, base qualities and read group. Recomputing duplicate flags retained the archived alignment coordinates.

| Measure on selected reads | Result |
| --- | ---: |
| Total alignment records overlapping the window | 207,829 |
| Unpaired, unmapped mate, secondary or supplementary records excluded | 422 |
| Remaining records missing a unique complete primary pair | 431 |
| Read ends compared | 206,976 |
| Read ends carrying a historical adapter mark | 184 |
| Read ends with positive-length clipping | 134 |
| Bases removed | 756 |
| Duplicate pairs in the original full-lane calls on the selected reads | 25,792 |
| Duplicate pairs when re-marking the selected reads | 25,580 |
| Optical duplicate pairs in the subset re-marking | 1,392 |

Every recomputed adapter tag matched the deposit. Fifty ends carried a zero-length adapter tag. The 134 trimmed ends each had enough soft-clipped sequence at the instrument 3′ end in the deposited alignment to account for the trim. The original release and the Java clipper agreed on the retained sequence, qualities and tags. The packaged operations for detection, clipping, sorting and marking matched the directly executed release across all 206,976 records, including auxiliary fields and all 106 scientific metric and histogram lines. [Final package comparison](STUDY-FINAL-COMPARISON.json) · [First package comparison](STUDY-COMPARISON.json)

**Interpret duplicate calls at the scope in which they were calculated.** All 25,580 locally marked pairs were marked in the deposited lane. Another 212 pairs carried the flag only in the full-lane calls. A region-selected input changes the other read pairs available for duplicate assignment. The single-window comparison cannot establish which change accounts for each of these 212 pairs or reproduce the manuscript’s across-sample panel depth.

**If the archived 24-thread command fails with “Too many open files,” check the soft file-descriptor limit.** The original sort failed at 1,024 and completed at 16,384 on the validation host. Run `ulimit -Sn 16384` in the calling shell where its hard limit permits. Keep the original BAM and rerun the failed operation in a new output directory. The duplicate-marking metrics require a successful sort and streaming marker.

## Independent public comparison for P082

The authors of scNOVA, software used by P082, released single-cell Strand-seq alignments from the C11 line. The public BAM for ERR9995653 records BWA-MEM 0.7.15 and the exact `bammarkduplicates` 2.0.76 invocation, with two marking threads, indexing enabled and duplicate records retained. After clearing only the duplicate flag, direct and packaged 2.0.76 re-marked the complete BAM. All 1,411,191 original classifications agreed, including 681,789 marked and 729,402 clear. The paper’s stated MAPQ ≥10 and nonduplicate rule retained 616,826 alignments in the archive, direct run and packaged output. Adding a mapped-primary requirement retained 616,552. The C11 comparison qualifies the source-reported software operation independently of the controlled P082 patient study. [Public scNOVA study](https://doi.org/10.1038/s41587-022-01551-4) · [C11 archive](https://www.ebi.ac.uk/ena/browser/view/ERR9995653) · [P082 access information](https://ega-archive.org/studies/EGAS00001007436) · [Final C11 comparison and indexed intervals](STUDY-STRANDSEQ.json) · [First C11 comparison](STUDY-STRANDSEQ-BASELINE.json)

The distributed C11 BAM header emits samtools warnings about an ambiguous program identifier and an unlinked parent identifier. The original header was retained. The complete source BAM passes its registered MD5. The archive URL for its BAI returned an empty directory. Create an index of the verified source BAM with `samtools index ERR9995653.bam` for random-access comparisons. The rebuilt original-source index and both historical program indexes returned identical ordered alignments for chr1:1,000,000–5,000,000, chr7:10,000,000–15,000,000 and chrX:10,000,000–20,000,000.

## Reproduce the two comparisons

Obtain the two exact upstream release bin directories and a validated project JAR. Set `TOOLS` to the absolute checkout path for `tools/literature/biobambam2`, `JAR` to the absolute package file, `JAR_SHA` to `44ff5f1b5f5c4340a6ab4915412f958ab36c5122e8a70426a40b01fd9c660714` for the final qualified artifact, and `B79` and `B76` to the absolute original binary directories. The script calls below assume Linux, Python 3.11 or newer, samtools, Java 21 and access to the archived public references. Run each in an empty working directory. [Mouse reference restore manifest](STUDY-REFERENCES.json) · [C11 reference restore manifest](STUDY-STRANDSEQ-REFERENCES.json)

```bash
set -euo pipefail
ulimit -Sn 16384
# Restore and unpack the exact mouse source-inputs.zip recorded in STUDY-REFERENCES.json.
samtools faidx reference.fa
samtools view --no-PG -bh -T reference.fa -o window.bam ERR3524874.cram '18:34000000-36000000'
samtools index window.bam
python3 -B "$TOOLS/study_panel.py" window.bam panel
python3 -B "$TOOLS/study_direct.py" panel "$B79" direct
python3 -B "$TOOLS/study_package.py" --panel panel --direct direct --source-bin "$B79" \
    --jar "$JAR" --jar-sha "$JAR_SHA" --out package
```

```bash
set -euo pipefail
# Restore and unpack the exact C11 source bundle from its reference manifest.
samtools index ERR9995653.bam
python3 -B "$TOOLS/study_strandseq.py" --source "$PWD/ERR9995653.bam" --bin-dir "$B76" \
    --jar "$JAR" --jar-sha "$JAR_SHA" --index --out strand-replay
```
