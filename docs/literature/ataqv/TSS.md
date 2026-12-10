# TSS enrichment in ataqv 1.0.0

Run native QC on a coordinate-sorted, duplicate-marked BAM. Place its matching index beside it. Supply TSS coordinates and exclusion intervals in the same assembly and chromosome naming scheme as the BAM.

```sh
java -jar omicsmatic.jar ataqv metrics --organism human --bam donor-cell-type.bam \
  --tss annotation.bed.gz --peaks cell-type-peaks.bed.gz --exclude blacklist.bed.gz \
  --ignore-read-groups --name donor-cell-type --out donor-cell-type-qc
```

Read the score in `metrics.tsv` and the curve in `tss-profile.tsv`. Relative position zero is the reported score. With the default extension of 1,000 bases the profile has 2,001 positions. Omitting `--tss` omits the score column and the profile.

The release filters unextended annotations against excluded intervals and its autosome list. At each retained site it considers qualifying alignments from a wider indexed region, keeps the first eligible record per query name and derives the fragment from the smaller read/mate start and absolute template length. It includes covered fragment endpoints and reverses the profile for a minus-strand site. Overlapping sites are independent observations. Java reads overlapping queries together and preserves the original per-site record order.

For each position, the release divides coverage by the retained site count. It averages the first and last 100 positions separately, averages those two flank means, and scales the profile to this baseline. Each read group receives the same BAM-wide TSS curve. To obtain distinct pseudobulk enrichment values, supply each donor and cell type's alignments in a separate BAM. [Original implementation](https://github.com/ParkerLab/ataqv/blob/0c9571f6fd50cb31482c90e407e6f0b95843b028/src/cpp/Metrics.cpp#L906-L1095)

## Warnings and required actions

- A missing index gives exit 3. Supply the coordinate-sorted BAM with its matching index and retry in a fresh output directory.
- A profile shorter than a 100-position flank gives exit 2. Set `--tss-extension` to at least 50 bases. At extensions 50 through 99 the flanks overlap.
- When both flanks have zero coverage the normalized profile and enrichment are `NA`. Inspect raw fragment coverage, the assembly and library depth. Zero retained autosomal TSS yields the release's score 0 and an empty profile. Treat this as an annotation failure when interpreting the data.
- A retained site on an absent contig contributes zero coverage. A window extending before the chromosome origin also contributes zero because the original start calculation uses unsigned arithmetic. The manifest records both counts.

Run `tools/literature/ataqv/qualify_tss.py` with the JAR, original 1.0.0 executable, release testdata directory and a fresh output path. It checks every profile position and score, including both strands, repeated names, low coverage and chromosome-start cases. [Source and human test alignments](https://github.com/ParkerLab/ataqv/tree/0c9571f6fd50cb31482c90e407e6f0b95843b028/testdata)
