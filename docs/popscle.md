# Demultiplex pooled single-cell data with popscle

The `popscle` command runs `dsc-pileup`, `demuxlet` and `freemuxlet` from the original v0.1-beta release. Demuxlet compares each droplet's allele evidence with supplied donor genotypes. Freemuxlet estimates clusters and their genotypes without named donor references. Both classify singlets, doublets and ambiguous droplets. [Original release](https://github.com/statgen/popscle/tree/7b141e3033d5739e474cf3a7eab000504852ed8f) · [Uses in three catalog papers](literature/popscle/SOURCE-ROLES.json)

## Installation

Use Linux with Python 3.12 or newer, GNU Make, CMake, C/C++ compilers and the zlib, bzip2, liblzma, libcurl and OpenSSL development libraries. The project installer verifies both source archives, builds the original code with HTSlib 1.9, and records the executable checksum beside the binary. The compiler supplies the standard C++ limits header. On the authorized host the tested prefix is `$HOME/.local/opt/omicsmatic/popscle/v0.1-beta`.

```sh
python3.12 tools/literature/install_popscle.py --home "$HOME/popscle-beta" --jobs 4
```

**Exit 3 means the external analysis was skipped.** If installation is permitted, install the prerequisites, run the installer, and pass the resulting prefix with `--home`. If installation is unavailable, an existing original droplet table can still be read with the Java singlet operation below.

## Reference-based assignment

Supply coordinate-sorted, consistently named BAM and genotype VCF files from the same assembly. Use one well per run. The default barcode and UMI tags are CB and UB. Preserve full barcode suffixes. Pick `--field GT`, `GP` or `PL` according to the VCF.

```sh
java -jar omicsmatic.jar popscle --method demuxlet --home "$HOME/popscle-beta" \
  --profile P187 --bam well.bam --genotypes donors.vcf.gz \
  --sample-list all-donors.txt --rna-umis per-barcode.tsv --out liver-well
```

For **P187**, `per-barcode.tsv` has two tab-separated columns, `barcode` and `rna_umis`, with an expression UMI count for each unique barcode. Java includes counts of exactly 1,000. You may supply an already selected `--barcodes` file instead. The authors tested all 40 donors for each well, using GT, minimum BQ 20, minimum MQ 30, minimum MAC 4 and minimum call rate 0.95. Their barcode threshold refers to RNA expression UMIs. The SNP-overlapping UMI count measures a different quantity.

For **P192**, use `--profile P192` with minimum MQ 30 and the appropriate donor field. The paper describes eight pooled samples and an imputed-genotype nuclei workflow. The authors did not specify the FORMAT tag. If you omit the field, the command records a warning and uses GP. [Source roles](literature/popscle/SOURCE-ROLES.json)

## Pileups and reference-free clustering

```sh
java -jar omicsmatic.jar popscle --method pileup --home "$HOME/popscle-beta" \
  --bam pool.bam --sites population-sites.vcf.gz --barcodes barcodes.tsv --min-mq 30 --out pileup-run
java -jar omicsmatic.jar popscle --method freemuxlet --home "$HOME/popscle-beta" \
  --pileup pileup-run/results/pileup --n-donors 4 --seed 19 --out clusters
```

Supply a sites VCF with usable population allele frequencies (AF or AC and AN). A declaration in the header alone is insufficient. Freemuxlet can also run both stages from `--bam` and `--sites`. Demuxlet accepts the same three-file pileup prefix alongside a donor VCF. A pileup has lost the individual read mapping qualities, so paper-specific mapping-quality settings require its recorded cutoff or a new BAM run. A supplied seed makes reference-free comparisons reproducible. Cluster numbers are local to each run and require separate evidence to identify people.

## Outputs, warnings and actions

- **Do not threshold `BEST.POSTERIOR` as a probability in v0.1-beta.** Demuxlet writes log-scale values for SNG and AMB and exponentiates the DBL value. Freemuxlet uses log-scale values for all three labels. The manifest counts negative values. Original classification tables and their scores are retained. [Demuxlet source](https://github.com/statgen/popscle/blob/7b141e3033d5739e474cf3a7eab000504852ed8f/cmd_cram_demuxlet.cpp) · [Freemuxlet source](https://github.com/statgen/popscle/blob/7b141e3033d5739e474cf3a7eab000504852ed8f/cmd_cram_freemux2.cpp)
- **Exit 2 with unusable likelihoods requires inspecting genotype data.** In the known-pool control, missing probabilities at a retained site caused upstream demuxlet to return exit 0 with non-finite scores. The packaged command withholds the results, retains the upstream `invalid-calls.best` diagnostic table and writes an actionable warning. Check site overlap, missing or zero-sum genotype probabilities and the imputation field. Any site exclusion or alternative genotype field changes the analysis and should be recorded.
- `results/calls.best` and `results/calls.clust1.samples.gz` preserve every upstream category. The native `results/singlets.tsv` contains only SNG rows and their original donor or cluster identifier. The manifest counts ambiguous and doublet rows separately. A requested barcode absent from the upstream file is reported separately from an AMB call. Freemuxlet’s inferred genotypes are in `results/calls.clust1.vcf.gz`.
- For a prior popscle v0.1-beta table, run `java -jar omicsmatic.jar popscle --method singlets --input calls.best --out selected`. Compressed tables are supported. Each run requires a new output directory.

The public chromosome 1 comparison retains the two named donor disagreements with the full-data publication. The reference and cluster workflows also have independent controls with known mixtures. [Results](literature/popscle/QUALIFICATION.json) · [Reproduction instructions](literature/popscle/reproduce.md)
