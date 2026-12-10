# Mouse hybrid-capture alignment with biobambam2

The mouse arm of the intestinal transformation study used hybrid capture of 588 genes. The 404 public CRAM headers in PRJEB26559 identify biobambam2 2.0.79 for adapter processing and two successive duplicate-marking programs. [Study methods](https://doi.org/10.1038/s41586-025-09762-w) · [Header census](ARCHIVE-CENSUS.json) · [Restore original headers](ARCHIVE-REFERENCES.json)

## Run the paired-read workflow

Supply a BAM with each primary, unaligned read 1 followed immediately by read 2 of the same name. Both ends must retain the original sequencing orientation, full bases and full qualities. Supply the historical executables and a BWA index for the target reference. The original mouse dictionary contains 66 sequences totaling 2,730,871,774 bases.

```bash
java -jar omicsmatic.jar biobambam2 capture-pairs \
  --bam unaligned-pairs.bam --input-stage raw \
  --reference /references/GRCm38.68/genome \
  --bin-dir /opt/biobambam2/2.0.79/bin --bwa /opt/bwa/0.7.17/bwa \
  --samtools /usr/bin/samtools --threads 24 --out mouse-capture
```

Choose `raw` to run the original adapter detector. Choose `tagged` for full-length reads already assessed by the detector. The command resets alignment fields, clips adapters, exports paired FASTQ with rank identifiers, and calls BWA-MEM with the deposited target alignment flags (`-p -Y -K 100000000`). It splits ranks, restores tags and clipped bases, calls `bamsormadup` with mate fixing and duplicate support, then runs the streaming duplicate marker. Its input starts after sequencing-center lane preparation and instrument-control selection.

Use `reads.bam` and `reads.bam.csi` for downstream inspection. Both marking stages write metrics. `records.tsv` reports primary, mapped and duplicate reads and the counts of adapter tags, stored clipping tags and soft-clipped alignments. The manifest records input and reference hashes. For BWA, it accounts for preferential selection of the `.64` index and any accompanying `.alt` file. [Standalone operations](ORIGINAL.md) · [Native Java clipping](NATIVE.md) · [BWA index selection](https://github.com/lh3/bwa/blob/v0.7.17/bwa.c) · [BWA ALT annotations](https://github.com/lh3/bwa/blob/v0.7.17/bntseq.c)

**Skipped analysis (exit 3).** Open `WARNINGS.md`, restore the indicated BAM, index or executable, and retry in a fresh directory. Use biobambam2 2.0.79, BWA 0.7.17-r1188, and samtools with CSI support. [Index reconstruction](../../../tools/literature/biobambam2/capture_genome.py) · [Pinned BWA installer](../../../tools/literature/bwa_pairing/install_linux.py)

**Failed analysis (exit 2).** Inspect the first failing stage in `WARNINGS.md`. Correct pairing, sequence, quality or adapter-tag problems at the source. For a shared-memory BWA index, restore the disk index under a unique prefix. For “Too many open files”, check `ulimit -Sn` and `ulimit -Hn`. Where permitted, run `ulimit -Sn 16384` in the launch shell or choose fewer threads. Resume downstream work after verifying success in `analysis-status.json`.

## Verification and handover

Both entry modes reproduced every SAM field of the 108-record control, the indexed query and both duplicate metrics tables and histograms. Four reads were clipped and restored, 12 reads were marked duplicate, and two remained unmapped. The original and packaged runs used the same fixed input, BWA build and biobambam2 release. The package also passed 18 focused local tests. [Raw control](CAPTURE-RAW-CONTROL.json) · [Previously tagged control](CAPTURE-TAGGED-CONTROL.json) · [Build and entry points](BUILD-FINAL.json) · [Independent replay script](../../../tools/literature/biobambam2/qualify_capture.py)

The public mouse comparison uses 103,488 pairs reconstructed from run ERR3524874. Standalone adapter detection, clipping and duplicate marking have been checked on these pairs. The full target-alignment comparison needs the Ensembl release 68 BWA index. Its FASTA matched all 66 original contig names, lengths and sequence MD5s in the same order. Compare the final primary mate identities with the deposited panel after the full index is available. The input excludes the rest of the sequencing lane, which can affect duplicate marking. [Deposited panel and comparisons](PAPERS.md) · [Verified reference FASTA](GENOME-SOURCE.json)
