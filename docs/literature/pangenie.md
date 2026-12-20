# PanGenie for P109 and P247

**Choose a release and analysis design explicitly.** Neither paper uniquely identifies a matching upstream executable.

- [P109 grapevine study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631756/#Par33) and [Supplementary Method 6, pp. 25–26](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631756.1/41588_2024_1967_MOESM1_ESM.pdf#page=25) report PanGenie 2.1.0. That release runs graph processing and genotyping together. The [authors’ script](https://github.com/zhouyflab/Grapepan/blob/c6d68c14cf5181d8b3f36161eba63e4793b906e9/population/sv-calling.sh#L1-L7) uses the separate index command introduced in [3.0.0](https://github.com/eblerjana/pangenie/releases/tag/v3.0.0). To use that interface select 3.0.2. Results may differ between releases.
- [P247](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597825/) reports whole-genome cost with 24 threads. Its [supplement, section 2.1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM1_ESM.pdf#page=6) and [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM2_ESM.pdf#page=1) give “Pangenie v3.02”. The catalog preserves 3.02 separately from the article text. Using 3.0.2 is an interpretation. The authors used the full panel including evaluation samples. Their reported time and memory depend on the full data, hardware and execution environment.

## Set up external tools only when permitted

Use Linux, Java 17+, Python 3.12, a C++20 compiler, CMake, make, pkg-config, Jellyfish 2 development headers and libraries, cereal headers, zlib development files, GNU time at /usr/bin/time, bgzip, tabix and bcftools on PATH. On Ubuntu 24.04 the relevant packages include build-essential, cmake, pkg-config, libjellyfish-2.0-dev, libcereal-dev, zlib1g-dev, time, tabix and bcftools. Use private directories on executable storage supporting symbolic links. If dependencies are installed outside the system, supply the corresponding compiler, pkg-config and library paths.

```sh
python3 docs/literature/pangenie/prepare.py --release 2.1.0 --download --out build210
python3 docs/literature/pangenie/prepare.py --release 3.0.2 --download --out build302
```

The [installer](pangenie/prepare.py) verifies the exact source archive before compiling the original MIT-licensed [2.1.0](https://github.com/eblerjana/pangenie/tree/8674d3ad0df1edaa177ea0bb0ab1f72b0aefe002) or [3.0.2](https://github.com/eblerjana/pangenie/tree/7c171f38d507ac967b45c868ce7c166e56cbf3b9) with standard library includes for current compilers. For offline use replace --download with --archive FILE from the pinned codeload commit. Keep each runtime, system dependencies and index together. Use only trusted local directories. Checksums detect changes against a receipt. They do not authenticate externally supplied binaries or serialized data.

**Read WARNINGS.md and analysis-status.json.** SKIP3 means prerequisites are missing or inaccessible. Restore them where allowed or skip the analysis. FAIL2 means invalid arguments, inconsistent data, a build failure or failed execution. Inspect standard error and individual step logs. Use a fresh output path on retry. NO_RESULT means no callable records. Check coverage and the panel. No download is initiated by Java.

## P109 population workflow

For graph deconstruction output use the Method 6 filter first. This runs native vcfbub 0.1.0 logic with -l 0 -r 100000, including child rescue. The [Method 5 benchmark filters](svim-asm.md) serve a separate purpose. Check that the retained bubbles form a valid panel before continuing.

```sh
java -jar omicsmatic-0.4.1.jar svim-asm filter --stage population --vcf graph.vcf.gz --out filtered --no-config
java -jar omicsmatic-0.4.1.jar pangenie genotype --release 2.1.0 --runtime build210 --reference MC.PN.fa \
  --panel phased.vcf --reads A_1.fq.gz --reads2 A_2.fq.gz --sample A --threads 19 --out A210 --no-config
```

Use an uncompressed FASTA and a plain or gzip-compressed, contig-grouped panel VCF. Supply 1–127 fully phased diploid samples with a single phase block per chromosome, non-overlapping literal uppercase ACGT alleles, GT first, at least 62 bases of flank on each side and k=31. Other FORMAT values are stripped after checking PS where provided. Confirm phasing independently. Verify that contig and sample IDs are simple letters, digits, periods, hyphens or underscores and start with a letter, digit or underscore. Confirm the assembly and reference build. Supply one four-line FASTQ or two mate files in R1 and R2 order, plain or gzipped. The adapter concatenates mates in file order.

For the two-step workflow, build once and reuse the resulting directory. Run genotype separately for each accession. The example follows the thread counts in the authors’ script. Default --threads and --count-threads are 1. The latter sets -j in genotype. **Check available RAM before running.** Jellyfish defaults to three billion hash entries. Set --hash-size for a different allocation and document the choice. Allow scratch for a flattened reference, panel, reads and graph files. Each process has a default timeout of 86400 seconds, adjustable with --timeout.

```sh
java -jar omicsmatic-0.4.1.jar pangenie index --release 3.0.2 --runtime build302 --reference MC.PN.fa \
  --panel phased.vcf --threads 10 --out index --no-config
java -jar omicsmatic-0.4.1.jar pangenie genotype --release 3.0.2 --runtime build302 --index index \
  --sample A --reads A_1.fq.gz --reads2 A_2.fq.gz --threads 19 --out A302 --no-config
java -jar omicsmatic-0.4.1.jar pangenie merge --list samples.txt --out cohort --no-config
java -jar omicsmatic-0.4.1.jar pangenie summarize --vcf A302/result_genotyping.vcf --sample A --out audit --no-config
```

Each resources.tsv reports wall seconds and maximum RSS in KiB for the named upstream process, excluding Java staging and verification. Check logs for effective thread counts. Keep raw and indexed VCFs, histogram and records.tsv private. The native summary preserves missing calls and original GL values. Review [historical fixes](https://github.com/eblerjana/pangenie/releases) affecting UK, KC, allele identifiers and coverage estimation. UK=0 can accompany a genotype. A missing call cannot establish absence.

Supply at least two genotype output directories in samples.txt, one per line, relative to the list or absolute. Use the same release and identical reference and panel files for all samples. Tabix uses the explicit VCF preset. The merge uses bcftools merge -m all in list order. Review merged.vcf and the biallelic and multiallelic bubble VCFs. bubble-map.tsv traces their row numbers to the merged sites. Retain individual INFO fields in the original files. The classification keeps whole bubbles intact. Nested decomposition, further normalization, GWAS, and replication of the 466 grape accessions are separate.

## Reproduce the P247 published comparison in Java

For prepared single-sample VCFs use [rtg-eval](catalog-20261220/README.md#compare-single-sample-vcfs-with-rtg-tools) with 3.12.1, a locus BED and GQ scoring. Supply the locus, tool and sample labels. Combine the resulting varcall.tsv files with exactly one header. Use the original tool names pangenie, locityper and nygc for their respective call sets. Keep all required loci and thresholds together. For the published aggregate results, start from the authors’ released comparison counts as described below.

Use the [published benchmark data](https://zenodo.org/records/14861498), the full panel and a list of 256 CMR genes from [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM4_ESM.xlsx), one locus name per line without a header. The source table is tab-delimited despite its filename. Apply the [authors’ grouping rules](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/plots/varcall.r#L5-L42) to the existing counts.

```sh
java -jar omicsmatic-0.4.1.jar pangenie compare --source varcall-v0.15.1.csv.gz --loci CMRG_loci.txt --out published --no-config
```

Read comparison.tsv for per-locus results and high-threshold means and medians. PanGenie uses thresholds 0 and 10. Count missing FN as zero and preserve fractional counts. The script assigns 1 when a precision or recall denominator is zero. These rules differ from Truvari. The P247 supplement reports PanGenie mean precision 0.848, recall 0.843 and F1 0.842, with median F1 0.902. This analysis starts from released comparison counts. It does not rerun alignment, vt normalization or RTG vcfeval.

For independent validation use [compare-p247.py](pangenie/compare-p247.py) with --java, --jar and --report from a private scratch directory. It downloads and checks three published inputs and compares every output row. Remove the scratch data after validation under your storage policy. The [Linux verifier](pangenie/verify.py) separately checks original callers, graph filter, reuse, merge and error handling with synthetic inputs.
