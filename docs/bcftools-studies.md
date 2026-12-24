# BCFtools study workflows

`bcftools-study` runs historical BCFtools releases for cohort merging, genotype QC, allele normalization, phased consensus, runs of homozygosity (ROH) and VEP transcript selection. The original review covers 27 papers. The [24 December revision](literature/catalog-20261224-r2/README.md) records 32 uses in 30 papers. [Paper-level review](literature/bcftools-studies/SOURCE-ROLES.json) · [BCFtools documentation](https://samtools.github.io/bcftools/bcftools.html)

Use [paired genotype comparisons](literature/bcftools-concordance.md) for R047. The stats method requires explicit `--version 1.9` with HTSlib 1.9. Read shared counts and warnings before interpreting discordance.

[Native Java merge and single-cohort summaries](literature/bcftools-native-merge.md) support ordered GT projection, indexed VCF output, exact dbSNP allele annotations, complete diploid heterozygosity and counts of observed nonreference sites. Choose `--method merge --engine native --version 1.9` or `--method summarize --version 1.9` and declare the assembly with `--build`. **Original INFO and non-GT FORMAT fields are dropped.** Use the upstream engine below if those fields are needed.

[Native human exome QC](literature/bcftools-exome-qc.md) adds `--method exome-qc --version 1.10.2`. Choose `--policy p154-paper` or `--policy deeprvat-1.0.0` explicitly. Balance, sample missingness, masking order and coverage differ between these policies. Start from normalized autosomal GT, DP and AD records.

## Runtime

The authorized Linux host has private builds of 1.9, 1.10, 1.11, 1.12, 1.14, 1.15.1, 1.16, 1.20 and 1.21. Provide the version used in the paper when known. Omitting `--version` selects 1.21. The default binary is `$HOME/.local/opt/omicsmatic/bcftools-studies/VERSION/bin/bcftools`. Use `--executable FILE` to select another installation of the same release. The matching 1.21 split-vep shared library is in the prefix's `plugins` directory.

To reproduce a build, download its official release archive and verify its SHA-256 against the runtime record. Inside the extracted directory, run `CFLAGS='-O2 -fcommon' ./configure --disable-gsl --prefix="$prefix"` and `make bcftools`. Install that executable under `$prefix/bin`. For the transcript workflow also run `make plugins/split-vep.so` under 1.21 and copy that library to `$prefix/plugins`, or specify `--plugin FILE`. The runtime record lists executable and archive checksums. [Release and build details](literature/bcftools-studies/RUNTIMES.json)

## Commands

Each command writes to a new directory. The manifest records hashes of the inputs and runtime, commands, stage exits and output hashes.

| Method | Inputs and behavior |
|---|---|
| `merge` | `--inputs paths.txt` lists at least two VCF/BCF paths, one per line, relative to the list. Sample names must be disjoint. The default `--sites union` uses the release's merge behavior. `--sites exact-shared` first intersects on position and matching REF/ALT records across every cohort. |
| `filter` | `--input VCF`. Optional `--biallelic true`, `--snps-only true`, `--regions BED`, and `--r2-tag R2 --min-r2 0.8`. The imputation threshold is strict and excludes missing tag values. `--id-format '%CHROM:%POS:%REF:%FIRST_ALT'` sets an explicit ID scheme. Confirm the tag and scheme used for the data. |
| `normalize` | `--input VCF --reference genome.fa` requires the matching FASTA and its .fai. Splits multiallelic records, left-aligns against the reference, sorts, and indexes the result. |
| `consensus` | `--input VCF --reference FASTA --sample NAME --haplotype 1\|2`. For a specific interval use `--region CHROM:START-END` with an indexed whole-genome FASTA or a FASTA already sliced to exactly that interval. Add `--strand -` for the regional reverse complement. `--snps-only true` excludes indels and mixed-type records. |
| `roh` | `--input VCF` uses the upstream likelihood model. `--gt-phred PHRED` explicitly selects GT-only analysis. Optional `--af-tag TAG`, `--default-af AF`, `--sample NAME` and `--threads N` control inference. The native summary accepts `--min-bp BP` (strictly greater), `--min-quality PHRED` (inclusive), and an optional explicit `--genome-bp N` denominator. |
| `split-vep` | `--input annotated.vcf --transcripts map.tsv` requires VEP's Allele, Gene, Feature, BIOTYPE and Consequence fields. The tab-separated map header is `gene transcript priority`. Priorities are `MANE_SELECT` and `GENCODE_CANONICAL`. Match IDs and versions to the VEP annotations. The fallback is determined for the entire gene, so a missing MANE overlap at one variant cannot promote another transcript. |

For example, the Australian population paper counted ROH longer than one megabase with 1.11. The long-read study used 1.14 with a fallback allele frequency of 0.4 and one worker thread. For likelihood-mode analysis, supply a variant dataset with the genotype likelihood information needed by the chosen release. [Australian population study](https://doi.org/10.1038/s41586-023-06831-w) · [Long-read study and Table S5](https://doi.org/10.1016/j.ajhg.2026.05.013)

```sh
java -jar omicsmatic.jar bcftools-study --method roh --version 1.11 \
  --input cohort.bcf --min-bp 1000000 --out population-roh

java -jar omicsmatic.jar bcftools-study --method roh --version 1.14 \
  --input deepvariant.vcf.gz --default-af 0.4 --threads 1 --out long-read-roh

java -jar omicsmatic.jar bcftools-study --method consensus --version 1.21 \
  --input phased.vcf.gz --reference hg19.fa --region 22:20000001-20010500 \
  --sample HG00096 --haplotype 1 --snps-only true --strand - --out promoter
```

The variant-writing methods emit `variants.vcf.gz`, its index and a record count. Consensus emits `haplotype.fa`. ROH retains the original state and region calls in `roh.txt`, selected intervals in `regions.tsv`, and one row per requested sample in `roh-summary.tsv`. Transcript selection retains the expanded plugin output and writes the selected gene-level consequences to `selected-transcripts.tsv`.

## Warnings and required actions

- **Exit 3 skips analysis.** Read `WARNINGS.md`, install the requested release and matching plugin where permitted, then supply their paths and use a new output directory.
- **Exit 2 means no result was admitted.** Inspect the named log under `partial/`. Check build, alleles, sample names, INFO fields, transcript IDs or file indexes before retrying. An unphased heterozygote cannot support an ordered haplotype.
- **Missing evidence and observed zero are distinguished.** A sample with no ROH state observations has missing summary values. A sample with informative sites and no qualifying regions has zero regions. Review upstream frequency handling, PL/GT selection and eligibility. For consensus, review warnings about missing alleles and upstream skips before using the sequence.
- **Study scope varies.** A merge does not by itself reproduce PCA, ancestry inference, interval-based CNV concordance or genotype calling. The earlier `hts-tools` implementation retains its 1.24 calling, normalization, selection and statistics operations. Study-specific QC, references and unresolved commands are recorded for each paper. [Qualification](literature/bcftools-studies/QUALIFICATION.json) · [Public reference recovery](literature/bcftools-studies/REFERENCE-GCS.json)
