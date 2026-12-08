# Preparing HapNe-IBD inputs in Java

HapNe-IBD takes one segment-length histogram per chromosome arm and a count of diploid individuals. The packaged GRCh37 and GRCh38 maps contain the 39 autosomal arms and genetic lengths from HapNe 1.20240807. The study of modern Armenians retained identity-by-descent (IBD) segments at least 3 cM long. The authors did not report a HapNe version. [Source release](https://github.com/PalamaraLab/HapNe/tree/1c0d794ff6b733823a5cfce49ebdac039a0534a1) · [Study and cohort evidence](PAPERS.md)

### From phased genotypes

```shell
omicsmatic hapne-ibd split-vcf --vcf phased.vcf.gz --keep population.iid \
  --build grch37 --out arms
```

The command reads the VCF once. It selects samples in VCF order, retains biallelic single-nucleotide alleles within inclusive arm endpoints, and computes MAF on called alleles in the selected sample set. The default minimum is 0.01. Use one IID per line, or the two PLINK columns FID and IID with FID zero. The source pipeline passes `--const-fid` to PLINK2. The outputs are ordered, GT-only BGZF VCFs in `arms/vcf`. The arm summary records filters, missing calls and unphased heterozygotes. Numeric autosome codes and `chr1` through `chr22` are accepted. Other contigs fall outside the arm definition. [Original PLINK2 selection](https://github.com/PalamaraLab/HapNe/blob/1c0d794ff6b733823a5cfce49ebdac039a0534a1/src/hapne/convert/tools.py)

**Genotype requirements.** The input operation keeps genotype phase as supplied. Resolve half-calls and phase heterozygotes before running the detector. Empty arms are listed in the warning and per-arm counts. The output retains SNP identifiers, REF, ALT and genotypes. QUAL, FILTER, INFO and FORMAT fields other than GT are omitted. Phasing and segment detection each have their own runtime and input requirements.

Call IBD within each of the 39 VCFs using the matching chromosome map and `ibd-tools --method detect` or hap-IBD. Use the corresponding arm name as the file prefix. A detector can also produce homozygosity-by-descent (HBD) segments between the two haplotypes of the same person. The HapNe README recommends adding these to between-person IBD calls. [Upstream workflow](https://github.com/PalamaraLab/HapNe/tree/1c0d794ff6b733823a5cfce49ebdac039a0534a1#42-hapne-ibd)

### From detected segments

```shell
omicsmatic hapne-ibd histogram --segments arm-calls --include-hbd true \
  --min-cm 3 --build grch37 --out counts
omicsmatic hapne-ibd original --histograms counts/HIST --sample-size 99 \
  --build grch37 --out history

omicsmatic hapne-ibd histogram --ibd-file merged-cohort.ibd.gz \
  --hbd-file merged-cohort.hbd.gz --keep population.iid --min-cm 3 \
  --build grch37 --out population-counts
```

For arm-level inputs, the reader matches `ARM*.ibd.gz` and optionally `ARM*.hbd.gz`. Multiple shards contribute to the arm. The length column is one-based and defaults to eight. If HBD was already combined into the IBD file, leave `--include-hbd` at its default of false. Empty, measured arm files are valid. An absent file produces exit 3. Explicit `--missing-regions empty` writes zero histograms and a warning listing the arms with unknown coverage.

For whole-cohort hap-IBD, both endpoints must lie within the same arm. `--keep` selects segments whose two IIDs belong to the chosen population. Set the model's `--sample-size` from the complete analyzed population, including people with zero segments. Genome-wide detection can yield segments spanning arm boundaries. The default records and omits these segments. Use `--outside error` to require that every included segment belongs to one arm. Detection separately on each arm preserves the original study design when that design was used.

The 40 bins are half-open and have width 0.5 cM. The first is [0.5, 1.0) cM, and the last is [20, 20.5) cM. Entries at or above 20.5 cM fall outside the published histogram. The three headerless columns give lower and upper edges **in Morgans** and the segment count. `--min-cm 3` retains exactly 3 cM. Each run records input hashes, discards and counts. [Original histogram implementation](https://github.com/PalamaraLab/HapNe/blob/1c0d794ff6b733823a5cfce49ebdac039a0534a1/src/hapne/ibd.py)

**If the run skips or fails**, read `WARNINGS.md` and the terminal message. Restore the missing input for exit 3. For exit 2, correct the genotype fields, map, coordinates or options and choose a fresh output directory.

### Comparison on measured genotypes

The original HapNe PLINK2 split and the native splitter selected the same markers, in the same order, with the same alleles and phase for every person in two 1000 Genomes Phase 3 groups. The comparison used chromosome 22 on GRCh37. The other 38 arm files consequently had zero coverage. Both splits were then passed to the same Browning hap-IBD executable and genetic map. [Comparison receipt](NATIVE-COMPARISON.json) · [Private results recovery](NATIVE-RETENTION.json)

| Population | Diploid individuals | Retained sites | Genotypes compared | Called IBD segments | Segments at least 3 cM |
|---|---:|---:|---:|---:|---:|
| CEU | 99 | 129,770 | 12,847,230 | 6 | 4 |
| FIN | 99 | 127,570 | 12,629,430 | 77 | 13 |

All 83 between-person segments agreed in both endpoints, haplotype identities and reported lengths. The detector reported zero HBD segments in both groups. The per-arm and genome-wide histogram routes agreed with independent counts for all 40 bins in each of 39 arms. These two panels qualify file preparation and binning. The Armenian analysis uses separate measured study data. [Study comparison](PAPERS.md)
