# Applying existing biobambam2 adapter marks

`biobambam2 clip` writes one BAM record per input record in its original order. Supply a BAM annotated by `bamadapterfind`. An `as` tag supplies the length from adapter-list matching, and an `a3` tag supplies the length from paired-read overlap. The operation uses the larger length on each record independently. P056 reports adapter processing and duplicate marking with biobambam2 2.0.79 for the mouse hybrid-capture arm. The released CRAM headers identify the 2.0.79 adapter finder, clipper and duplicate marker in all 404 runs. [Study header census](ARCHIVE-CENSUS.json) [Original release](https://github.com/gt1/biobambam2/releases/tag/2.0.79-release-20171006114010)

```text
java -jar omicsmatic-0.4.1.jar biobambam2 clip --bam find-tagged.bam --out clipped
```

`clipped.bam` contains the processed reads. `clip-summary.tsv` counts reads with each tag, reads actually clipped, removed bases and exceptional cases. `WARNINGS.md` explains conditions requiring attention. Supply a new output directory for each run.

- The released program saves removed bases and their Phred+33 qualities in `qs:Z` and `qq:Z`. Forward reads lose the stored right end. Reverse reads lose the stored left end, and the saved sequence and quality remain in that stored order. Missing BAM qualities remain missing, with spaces in the saved quality tag.
- A zero or absent length leaves the read intact. A positive length that would leave zero or one base also leaves the read intact. The presence of `ah` alone does not trigger clipping. Either member of a pair may have a different call.
- For a mapped read, the operation rewrites the CIGAR with hard clipping, counting any outer padding and hard clips encountered. The starting position of a reverse alignment advances by the clipped reference span. Original flags, mate information, template length and auxiliary fields are retained. Check sort order, mate information and alignment-derived fields such as `MD` and `NM` before indexing, marking duplicates or interpreting alignments.
- All auxiliary fields keep their original wire types, order and values. If a length tag is repeated, the first occurrence of that tag controls the operation. If `qs` or `qq` already exists, a second clipping call appends another pair, as in the historical binary. Some downstream readers collapse duplicate tags. Start from the once-marked, unclipped BAM.
- `SKIP3` indicates an unavailable input BAM. `FAIL2` reports malformed or unverifiable inputs, including negative or oversized lengths, a clipped extended `CG` CIGAR, or a quality that cannot be represented in a printable clipped string. Restore the original find-tagged BAM or examine those records using the original utilities. A failed request publishes no partial clipped BAM.

The final Java and original programs produced byte-identical BAM alignment records on 411 controlled examples, including reads that cross a BAM indexing-bin boundary. The independent measured software comparison also passed on the authorized host. [Native software verification](NATIVE-COMPARISON.json)

The Java operation independently implements the published 2.0.79 clipping behavior. The package records the input hash, program and revision in its manifest. Output headers identify the Java implementation. [Historical clipping routine](https://github.com/gt1/biobambam2/blob/573881d07528c8710b73cd773d0a3253efda1c4a/src/biobambam2/ClipAdapters.cpp) · [Adapter-marking source](https://github.com/gt1/biobambam2/blob/573881d07528c8710b73cd773d0a3253efda1c4a/src/programs/bamadapterfind.cpp)
