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

The full-target replay started from 103,488 mate-complete pairs reconstructed from the deposited mouse run ERR3524874. The Ensembl release 68 FASTA matched all 66 deposited contig names, lengths and sequence MD5s in the same order. Direct execution and the packaged workflow produced identical SAM record bodies across all 207,024 alignments, identical duplicate metrics and histograms, and identical results for the indexed 2-Mb query. The final duplicate call flagged 25,591 pairs, including 1,392 optical duplicate pairs. [Full capture comparison](CAPTURE-COMPARISON.json) · [Deposited panel and standalone checks](PAPERS.md) · [Restore the complete verified BWA index](GENOME-REFERENCES.json) · [Verified source FASTA](GENOME-SOURCE.json)

Comparison with the original deposit used the 206,976 primary mate identities present in both files. Every original read sequence, quality and adapter-length tag agreed. These comparisons report individual records.

| Comparison with the deposit | Matching primary reads | Differing primary reads |
| --- | ---: | ---: |
| Mapping state | 206,976 | 0 |
| Reference, position, strand and CIGAR together | 206,916 | 60 |
| Mapping quality | 206,956 | 20 |
| Edit distance (NM tag) | 206,973 | 3 |
| Duplicate flag | 206,530 | 446 |

Among the 446 duplicate disagreements, 424 reads were flagged only in the deposit and 22 only in the reconstruction. This panel contains a selected subset of one lane. Duplicate comparisons depend on other library molecules, and alignment of a selected panel can also change mate-dependent decisions. The archived BAM alone cannot assign a cause to every disagreement. The original study's reported panel-wide coverage is outside this replay. [Comparison and denominators](CAPTURE-COMPARISON.json)

Reproduce this comparison with the matched reference, the original 2.0.79 programs and the paired panel prepared using the commands in the study guide. Set `TOOLS`, `PANEL`, `INDEX`, `B79`, `BWA` and `JAR` to their local paths. `INDEX` is the BWA prefix.

```bash
set -euo pipefail
ulimit -Sn 16384
for step in direct package compare; do
  python3 "$TOOLS/qualify_capture.py" "$step" --root mouse-replay \
    --bam "$PANEL/raw.name.bam" --deposited "$PANEL/archive.name.bam" \
    --reference "$INDEX" --bin-dir "$B79" --bwa "$BWA" --jar "$JAR" \
    --threads 24 --region '18:34000000-36000000'
done
```
