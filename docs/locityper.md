# Locityper human haplotype genotyping

The `locityper` command calls diploid genotypes at a named human locus from a supplied haplotype panel and sample-specific background model. It also aligns panel haplotypes and measures trio concordance. Every command creates a new output directory containing a manifest with input and output hashes.

## Install a runtime

On an authorized Linux x86-64 host with Python 3.11 or newer, install the edition required by the panel. The installer downloads into a temporary directory, checks package hashes and requires a new destination. The 0.10.9 source build also needs a C compiler, make, pkg-config, the usual development headers and Internet access for Cargo. Use a Python build with tar extraction filters for that edition.

```sh
python3 tools/literature/locityper/install.py --allow-install --edition 0.18.0 --home "$HOME/locityper-0.18.0"
python3 tools/literature/locityper/install.py --allow-install --edition 0.10.9 --home "$HOME/locityper-0.10.9"
```

0.18.0 uses the original Bioconda executable with Strobealign 0.13.0, SAMtools 1.21 and Minimap2 2.26. Jellyfish is needed when constructing a panel. The 0.10.9 environment builds upstream revision `62085def7ea9016a806b9e24265e52433cf5fad9` with the authors’ documented `--no-default-features` option. It includes Strobealign 0.11.0, SAMtools 1.19.2 and Jellyfish 2.3.0. The mucin study reports SAMtools 1.19. The Cargo lock records this reconstruction and pins hts-sys 2.1.1, the dependency declared by rust-htslib 0.44.1. The legacy build supports genotyping from compatible panels. For high-accuracy historical panel construction, a separately verified WFA-enabled build is still needed.

## Call a single locus

```sh
java -jar omicsmatic.jar locityper --method genotype --home "$HOME/locityper-0.18.0" \
  --database db --background illumina-1kgp/HG00096 --bam sample.bam \
  --locus TNNT1 --threads 2 --seed 1977 --out call

java -jar omicsmatic.jar locityper --method genotype --edition 0.10.9 \
  --home "$HOME/locityper-0.10.9" --database legacy-db --background sample-background \
  --reads1 sample_R1.fq.gz --reads2 sample_R2.fq.gz --locus TNNT1 --out legacy-call
```

Use the same reference build for mapped reads and the database. The modern command requires a coordinate-sorted BAM and its BAI. Legacy recruitment uses paired FASTQ and the historical panel's `all_haplotypes.fa.gz`. Both editions write the original call and alternatives to `results/loci/LOCUS/res.json.gz`. The authors’ `add` and `preproc` commands prepare new panels and background models. The database root contains `loci/LOCUS`, and the matching background directory contains `distr.gz` and its completion marker. [Upstream documentation](https://github.com/tprodanov/locityper/tree/v0.18.0)

## Align panel haplotypes and evaluate trios

```sh
java -jar omicsmatic.jar locityper --method align --home "$HOME/locityper-0.18.0" \
  --fasta db/loci/TNNT1/haplotypes.fa.gz --out alignment
java -jar omicsmatic.jar locityper --method trio --locus TNNT1 --calls 1kgp_genotypes.csv.gz \
  --pedigree 20130606_g1k.ped --paf alignment/results/panel.paf --out transmission
```

The aligner evaluates all haplotype pairs using the original 0.18.0 defaults. The native Java trio command accepts plain or gzipped tab-separated files. The calls table needs `sample`, `locus` and `genotype` (two comma-separated panel haplotype IDs or `*`). The pedigree needs `Individual ID`, `Maternal ID` and `Paternal ID`, with `0` for unknown parents. Supply the complete pairwise PAF for that locus. Java evaluates eight diploid transmissions and retains the first assignment with the lowest combined edit count divided by combined alignment length. It reports both transmitted haplotypes, the genotype total, divergence and Phred-scaled QV. Exact matches have infinite QV. [Upstream trio calculation](https://github.com/tprodanov/locityper/blob/v0.18.0/extra/trio_conc.py)

## Warnings and recovery

- **Exit 3 means the runtime analysis was skipped.** Read `WARNINGS.md`, install the requested edition on an authorized Linux host and pass the prefix with `--home`. If installation is unavailable, skip the analysis. The Java trio calculation runs without the external tools.
- **Exit 2 means the analysis failed.** Inspect `WARNINGS.md`, stderr and `runtime.log` when present. Correct the input, index, locus panel or permissions, then use a new output directory. Successful external runs preserve upstream warnings, including discarded unpaired reads. A header-only trio result reports how many families lack calls.
- **Study scope.** The public validation covers one GRCh38 locus, one genotyped sample and 602 assessable trios. The 2024 mucin study used a CHM13 panel of 198 haplotypes for MUC5AC/MUC5B. Recreating that panel and its leave-one-out analyses remains open. The ctyper comparison used a published leave-one-out benchmark and an unmasked-sequence aligner distributed with Locityper. Its exact aligner flags and edition were unreported. [AJHG mucin study](https://doi.org/10.1016/j.ajhg.2024.06.007) · [Locityper study](https://doi.org/10.1038/s41588-025-02362-4) · [ctyper comparison](https://doi.org/10.1038/s41588-025-02346-4)

The qualification record gives the method, comparisons, differences and unresolved analyses. The reference manifest supplies versioned restore commands and SHA-256 checksums for the public inputs. [Qualification](literature/locityper/QUALIFICATION.json) · [Reference restore manifest](literature/locityper/REFERENCE-GCS.json) · [Authors’ data release](https://zenodo.org/records/15879519)
