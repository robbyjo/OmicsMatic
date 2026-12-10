# MosCoverY for human exome coverage

Use a matched exon panel for the capture kit that produced the reads. For an existing study design, start with the three-column coverage BED and its five-column group assignments. P216 published separate panels for xGen v1 and SureSelect v4, v5 and v6. The xGen panel in the authors’ release is ready to use. [AJHG study and supplementary tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696490/) · [MosCoverY v1](https://doi.org/10.5281/zenodo.14205915) · [Archived panel references](../matchit/STUDY-REFERENCES.json)

## Measure coverage and normalize each sample

```sh
omicsmatic mosdepth coverage --bam sample.bam --reference GRCh38.fa \
  --bed regions.bed --stat median --per-base false --version 0.3.3 --out depth-001
omicsmatic moscovery normalize --regions depth-001/results/regions.bed.gz \
  --groups groups.bed --id 001 --out sample-001
```

The two BED files must refer to the same intervals in the same assembly. Each five-column row contains the chromosome, start, end, Y indicator and matching subclass. For each Y target, the denominator is the median of its matched autosomal depths. The sample score is the median of these target ratios. Inspect `targets.tsv` and `groups.tsv` alongside `score.tsv`. [Coverage options](../mosdepth/WORKFLOW.md) · [Normalization formats and numerical behavior](NATIVE.md)

## Estimate calls within a sequencing batch

Combine the headered, two-column score files from one batch. The following example lists two files explicitly to preserve their order. Supply every sample from the intended batch.

```sh
awk 'FNR == 1 && NR != 1 {next} {print}' sample-001/score.tsv sample-002/score.tsv > batch.tsv
omicsmatic moscovery estimate --scores batch.tsv --out batch-estimates
```

The command centers the batch median at 0.5 and calls observations below the lower Tukey fence. It writes the observed quartiles, threshold and two labelled cell-fraction estimates. The v1 notebook overwrites a prior assignment, so its final output can differ from the printed piecewise equation. Select and identify the intended column when reporting results. The study’s reported 0.44 threshold was specific to its UK Biobank analysis. [Study comparisons](PAPERS.md) · [Direct upstream R commands and setup](ORIGINAL.md)

**A missing matched control group can make the score unavailable.** Published SureSelect v5 Table S3 includes a Y target without a corresponding autosomal group. On the measured public reference exome, the full design returned `NA`. Removing the unsupported group still left a 0/0 ratio. A further sensitivity analysis can require positive control medians, but that changes the design according to the sample’s measurements. Review coverage and matching groups before excluding any target. Record any exclusions and process that design separately. Exit 3 (`SKIP3`) identifies a missing input or runtime. Exit 2 (`FAIL2`) identifies a failed analysis. Read the named file and recovery action in `WARNINGS.md` and retry in a fresh output directory.

## Build a panel for another capture kit

```sh
omicsmatic moscovery select-targets --capture kit.GRCh38.bed \
  --gtf Homo_sapiens.GRCh38.112.chr.gtf.gz --out selected
omicsmatic moscovery match-controls --targets selected/targets.bed \
  --candidates kit-mca-counts.tsv --reference GRCh38.fa --out panel
```

Use GRCh38 capture intervals with a `chrY` contig, Ensembl gene records on `Y`, and an uncompressed FASTA with a matching index. The selector checks each endpoint against the union of the 14 selected single-copy gene spans. Matching uses source-order candidates with gain and loss counts each at most ten. The script reads both endpoints as one-based inclusive for sequence GC, rounds GC to two decimal places using R conventions, and uses end minus start for the length covariate. It requests up to 100 controls per Y interval without replacement. Use `panel/regions.bed` and `panel/groups.bed` together. [Source panel methods](https://github.com/ValeraKus/mLOY_Exomes/tree/9244f6760b0a3200ad45389a65798217a05a49dc/scripts) · [MatchIt behavior and version comparisons](../matchit/PAPERS.md)

In the deposited Ensembl 112 annotation, 13 named genes pass the filters. The two PRKY records do not pass the protein-coding filter. The initial xGen selection contains 184 targets, in the same order as the authors’ saved input. They further refined their production design using coverage from individuals without evidence of mosaic Y loss. The released xGen panel contains 173 Y targets and 17,031 autosomal controls. Rebuilding the earlier fit and applying the final public panel answer different questions. [Reference generation and restoration](REFERENCE-PREPARATION.json) · [Historical panel comparison](PANEL-COMPARISON.json)
