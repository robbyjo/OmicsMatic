# Count alleles from an aligned single-cell BAM

`souporcell count` runs original 10x Genomics VarTrix 1.1.22 on the supplied variant sites. The Souporcell 2.5 Singularity recipe downloads this exact executable. The default arguments reproduce its coverage stage for the standard CB cell-barcode and UB molecule tags. [Souporcell recipe](https://github.com/wheaton5/souporcell/blob/v2.5/Singularity) · [VarTrix source and MIT license](https://github.com/10XGenomics/vartrix/tree/v1.1.22)

## Install the original executable

The qualified Linux x86-64 asset is 25,996,776 bytes. Verify its checksum before installing it. [Official release](https://github.com/10XGenomics/vartrix/releases/tag/v1.1.22)

~~~sh
mkdir -p "$HOME/.local/opt/omicsmatic/vartrix/1.1.22/bin"
curl -fL https://github.com/10XGenomics/vartrix/releases/download/v1.1.22/vartrix_linux -o vartrix_linux
echo 'a1e4f5e1dc5937d0b09bfcdcac3970d76a13f9e6beac5fdf10c78f1d6e517417  vartrix_linux' | sha256sum --check -
install -m 0755 vartrix_linux "$HOME/.local/opt/omicsmatic/vartrix/1.1.22/bin/vartrix"
~~~

Use `--executable PATH` or set `VARTRIX` for another installation of the same binary.

## Run

Supply a coordinate-sorted BAM and its adjacent `.bam.bai` or `.bai`, the matching uncompressed reference FASTA with adjacent `.fai`, a VCF with one-based positions, and a unique barcode whitelist in the desired matrix-column order. BAM, VCF and FASTA must use matching chromosome names and assembly coordinates. The BAM must have CB tags. UMI counting also requires UB tags. Plain and gzip-compressed barcodes and VCFs are supported by the upstream reader.

~~~sh
java -jar omicsmatic.jar souporcell count \
  --bam aligned.bam --vcf sites.vcf.gz --fasta genome.fa \
  --barcodes barcodes.tsv.gz --threads 4 --out counts

java -jar omicsmatic.jar souporcell assign \
  --ref counts/results/ref.mtx --alt counts/results/alt.mtx \
  --barcodes counts/results/barcodes.tsv --donors 4 --out assigned
~~~

The defaults are `--mapq 30`, `--umi true`, `--threads 1`, and `--timeout-seconds 86400`. Select `--umi false` to count reads in a library without UMIs. VarTrix uses local haplotype alignment for the supplied sites. Its original handling preserves matrix rows for unsupported multiallelic sites and leaves those rows empty. [VarTrix input and coverage conventions](https://github.com/10XGenomics/vartrix/blob/v1.1.22/README.md)

`results/ref.mtx` and `results/alt.mtx` contain paired coverage in sparse locus-by-cell order, including explicit zeros. The original header declares coordinate `real` and the entries hold unsigned integers. `results/barcodes.tsv` labels the columns. `results/variants.tsv` contains an original display label of the form `CHROM_(POS-1)` for each VCF row, with a zero-based coordinate. Retain the original VCF for allele identity and cross-well comparisons. The adapter verifies both row and column order before publishing results. [Original row-label writer](https://github.com/10XGenomics/vartrix/blob/v1.1.22/src/main.rs#L1166-L1179)

**Warnings and recovery.** A count run with zero alternate coverage can be a valid upstream result. Inspect `WARNINGS.md` and `vartrix.log`, then check CB/UB tags, the whitelist, mapping quality, variant sites and genome assembly. An empty stored matrix cannot proceed to donor clustering. Exit 3 identifies a missing or unreadable input/index or an unavailable pinned executable. Restore the named file or supply the correct `--executable`. Exit 2 identifies invalid data, changed inputs, a timeout or an upstream failure. Inspect the stage log and retry in a new output directory after correcting the cause.

## Reproduce the public controls

The official release bundles a compact 20-barcode RNA example with four chromosome segments, expected coverage matrices with and without UMI aggregation, the original BAM/index, FASTA/index and VCF. The release's Rust tests use MAPQ 0. The comparison additionally exercises the Souporcell MAPQ 30 default. [Original tests](https://github.com/10XGenomics/vartrix/tree/v1.1.22/test)

Restore the public archive using the generation in `VARTRIX-REFERENCE.json`, then run the comparator with a new scratch directory.

~~~sh
python3 tools/literature/souporcell/compare_counts.py vartrix-1.1.22.tar.gz \
  "$HOME/.local/opt/omicsmatic/vartrix/1.1.22/bin/vartrix" omicsmatic.jar new-count-control
~~~
