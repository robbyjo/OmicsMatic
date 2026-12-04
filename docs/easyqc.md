# EasyQC for GWAS summary statistics

OmicsMatic runs the original EasyQC 23.8 allele harmonizer with two study-specific QC profiles. The P150 profile filters GRCh37 SNPs against a supplied European 1000 Genomes Phase 3 panel. The P162 profile checks cohort summary statistics before meta-analysis. It uses the supplied panel and also handles biallelic indels. The hypothyroidism study did not specify its EasyQC release or exact panel. [P150 metabolic syndrome study](https://doi.org/10.1038/s41588-024-01933-1) · [P162 hypothyroidism study](https://doi.org/10.1038/s41588-026-02704-w)

## Install and run

Install R and the EasyQC package in a library readable by Rscript. Version 23.8 was validated with R 4.6.1. The original release tarball has SHA-256 `cf09f8ee47df993ae9df59c8f45041b859b0fc4548c846466f5fe3101545225c`. Install the CRAN dependencies `Cairo`, `plotrix`, `data.table` and `forestplot` with their dependencies, then use `R CMD INSTALL --library=/path/to/Rlib EasyQC_23.8.tar.gz`. On Windows the corresponding private library used for qualification is `%LOCALAPPDATA%/OmicsMatic/runtimes/easyqc/23.8/Rlib`. [Original EasyQC package](https://homepages.uni-regensburg.de/~wit59712/easyqc/EasyQC_23.8.tar.gz)

```sh
java -jar omicsmatic.jar easyqc --profile P150 --studies studies.tsv --r-library /path/to/Rlib --out metabolic-qc
java -jar omicsmatic.jar easyqc --profile P162 --studies studies.tsv --controls controls.tsv --r-library /path/to/Rlib --out thyroid-qc
```

Supply `--rscript` for an executable outside PATH. `OMICS_EASYQC_R_LIB` can supply the R library. Use a new output directory for each attempt.

### Input tables

Each file is tab separated with a header. The study manifest uses the following six columns in order. Input and reference paths resolve relative to the manifest.

```text
study	input	reference	build	reference_build	n
cohortA	cohortA.tsv	panel.tsv	GRCh37	GRCh37	120000
```

- GWAS columns are `id chr pos ea oa beta se p eaf`. Use one-based coordinates, beta on the effect allele, its standard error, the reported P value and the effect allele frequency. Optional columns are `info` and `strand`. Strand defaults to positive. Use numeric beta, including log odds ratios for a binary outcome when appropriate.
- The reference columns are `chr pos a1 a2 af`. Supply forward-strand alleles and the frequency of **a1**. Chromosome names and the declared genome build must match. Normalize sequence indels to the same coordinate and allele representation before running. I/D-coded pairs can be matched to I/D-coded references.
- Positive controls use `id effect_allele expected_sign` with a unique variant ID and a sign of `+` or `-`. The check compares signed effects on the specified allele. Significance thresholds are a separate study decision.

### Filters and outputs

P150 excludes absent panel variants, non-ACGT or identical alleles, mismatched pairs, duplicate IDs, repeated GWAS or reference positions, monomorphic sites and effect allele frequencies outside the inclusive interval [0.005, 0.995]. If supplied, INFO must be finite and between 0.9 and 1 inclusive. Missing beta, invalid standard error, malformed coordinates and out-of-range frequencies or P values are excluded in both profiles.

P162 keeps distinct valid allele pairs at the same position when their IDs differ. It removes all copies of duplicate IDs or duplicate normalized allele pairs at one position. Both profiles compare alleles on the supplied strand before EasyQC aligns effect estimates and frequencies. P162 converts matched sequence indels to EasyQC I/D codes for alignment and restores the reference sequences in the output. Equal-length multi-base substitutions are excluded. Palindromic SNPs require a reliable strand declaration.

| Output | Meaning |
|---|---|
| `cohorts.tsv` | Input, retained and excluded counts for each cohort |
| `study-*/harmonized.tsv` | Original row ID, variant ID, aligned alleles, beta, SE, P, EAF, reference alleles and frequency, strand, coordinates and optional INFO |
| `study-*/exclusions.tsv` | Every excluded row and its first exclusion reason |
| `study-*/diagnostics.tsv` | Reported and two-sided Wald P on a minus-log10 scale, signed Z, allele frequencies and absolute differences over 0.2 |
| `se-n.tsv` | Square root of supplied cohort N and inverse median retained-variant SE |
| `study-*/positive-controls.tsv` | Optional checks for signed agreement, disagreement, absent variants and unmatched alleles |
| `p-z.png`, `allele-frequencies.png`, `se-n.png` | P162 cohort and cross-cohort diagnostic plots when points are available |

The original R command file, its logs and the typed harmonization inputs are available in each study directory. The manifest records input and output hashes. Java computes the Wald tail in log space. Reported P values of zero remain infinite on the minus-log10 scale. The diagnostics include all retained rows. The P-Z plot shows finite points.

## Warnings and required actions

- **Exit 3 means the analysis was skipped.** Check `WARNINGS.md`, install the original EasyQC 23.8 R package and dependencies, and point the command at the correct Rscript and library.
- **Exit 2 means the analysis failed.** Review `WARNINGS.md` and `partial/external.log` when present. Correct the headers, coordinate system, reference orientation or invalid input. Retry in a new directory.
- **Missing INFO, missing controls or zero retained variants can produce a successful run with warnings.** Review the cohort counts, exclusions and `WARNINGS.md` before taking results into a meta-analysis. Supply any missing study inputs needed for the intended QC.
- **The public benchmark uses two published aggregate GWAS slices.** It checks software behavior on real variants and separate known-answer controls. Original contributing-cohort exclusions, hypothyroidism control SNPs and cohort-wide QC outcomes remain unverified. [Qualification](literature/easyqc/QUALIFICATION.json) · [Reference recovery](literature/easyqc/REFERENCE-GCS.json)
