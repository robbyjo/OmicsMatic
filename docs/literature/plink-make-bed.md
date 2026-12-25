# Import VCF hard calls into PLINK BED

`plink-tools --task make-bed` writes a variant-major BED fileset for the existing [native QC](plink-native-qc.md), [PCA](plink-genetic-pca.md) and [LD](plink-ld.md) commands. This Java path needs no PLINK installation. Use [VCF export](plink-vcf.md) for the opposite direction.

**Keep the files private.** The output contains genotypes and sample IDs. BED loses phase, phase sets, dosage, genotype probabilities, genotype quality and pedigree information. Use [dosage analysis](plink-dosage-native.md) for DS or GP. This GT profile requires explicit genotypes. For the separate dosage conversion, [review BGEN and VCF hard calls](plink-hard-calls.md) and select the field or allele order explicitly.

## Start with one file

Use the bundled synthetic panel from the repository root with a new output directory. The build label is illustrative for this example.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task make-bed --vcf examples/beagle-tools/data/reference.vcf --genome-build GRCh38 --out imported
```

Supply sorted VCF 4.0–4.5 text, with a FORMAT/GT declaration, tab-separated header and unique sample IDs. Gzip and BGZF readers recognize `.gz`, `.bgz` and `.bgzf`. Use **GRCh37** or **GRCh38** for your own data. Check the assembly, normalize the input and resolve strand conflicts first. The header checks catch some conflicts but cannot establish the true genome build.

For chromosome files, use `--vcfs chromosomes.txt` in place of `--vcf`. List one file per line without a header. Relative paths resolve from the list's directory. Every shard must have the same samples in the same order. Sort by numeric autosome then position across files. For cohorts with different samples use [cohort merging](bcftools-native-merge.md) before importing. Check for missing marker names after merging.

## Select calls and markers

| Option | Behavior |
| --- | --- |
| `--keep FILE` | One exact IID per line without a header. Unknown or repeated IDs fail. Output follows VCF order. Otherwise all samples are retained. |
| `--sample-id iid` | Default FID is 0. IID is the whole sample name, including underscores. `double-id` copies the name into both fields. |
| `--variant-id keep` | Require a resolved single ID per candidate. `missing` replaces dots and `all` replaces all IDs with numeric `CHR:POS:REF:ALT`. Check the mapping before joining annotations. |
| `--sites strict` | Require human autosomes 1–22 (optional chr prefix) with distinct biallelic uppercase A/C/G/T sequences of 1–1,000 bases. Reject other sites. |
| `--sites biallelic` | Exclude nonautosomal, multiallelic and unsupported alleles. `snps` also requires single bases. `nonpalindromic` further excludes A/T and C/G in either orientation. |
| `--pass-only true` | Require a literal PASS, excluding dots as well. By default FILTER labels do not exclude sites. |
| `--half-call error` | Default fails on a single missing allele. Choose `missing` for a no-call, `reference` for filling that allele with REF, or `haploid` for duplicating the observed allele. A lone missing dot is permitted. True nonmissing haploid calls are outside this diploid profile. |
| `--min-dp N`, `--max-dp N`, `--min-gq N` | Optional inclusive bounds on nonnegative integer FORMAT values. Out-of-range calls become missing. Omitted and dot values do not trigger these masks. |
| `--duplicate-ids error` | Reject duplicate candidate IDs. `exclude-all` removes every copy, including the first. |
| `--duplicate-positions keep` | Keep multiple records at a position unless `exclude-all` is requested. Both duplicate tests use the same candidates after site selection and ID changes. The union of flagged rows is removed. |

Selection of a non-strict site mode is deliberate. Repeated positions are distinct from repeated IDs and may contain different alleles. Neither rule normalizes variants. The implementation streams sample fields and checks duplicate IDs with on-disk sorted runs above the memory threshold. Allow temporary space for the candidate site ledger and a second BED when removing duplicates. Bounds include one million sample columns and 50 million candidate markers. Individual downstream commands have separate limits.

## Check the result before analysis

Use `--bfile imported/panel`. The BIM has ALT as A1, REF as A2, and zero genetic distance. ALT stays A1 even when frequent. Preserve the VCF to verify REF after later BED conversions. The FAM has unknown parents and sex, with missing phenotype coded −9. All samples are therefore treated as founders.

* Review `sites.tsv.gz` for source file ordinal, line number, original and new IDs, alleles, filter labels, missing calls, ALT counts, duplicate flags, exclusion reasons and one-based BED row. Counts describe selected samples before duplicate removal.
* Review `qc-samples.tsv` and `pca-samples.tsv` before using them. The defaults include every retained sample, assign no case or control label and select everyone for both PCA fitting and allele frequency estimation. Change those choices as appropriate. `variants.txt` lists the retained variants in BED order. Regenerate the lists after QC or LD pruning changes the panel.
* Check `manifest.yaml`, `analysis-status.json` and `WARNINGS.md`. **Exit 3** means an input is unavailable. Restore it before retrying. **Exit 2** means an input, option or calculation failed. Resolve the reported issue and use a new directory. Failed imports publish no partial BED fileset.

## Paper context and comparison

[P097](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695657/) describes the Tarkin conversion to PLINK, two QC passes and ten principal components. Its exact naming template and conversion from imputation output to hard calls are unspecified. The [QC and PCA comparison](../../tools/literature/plink_make_bed/qc.py) makes the following choices explicit.

| Simulated step | Maximum variant missingness | Minimum MAF | Minimum MAC | HWE cutoff |
| --- | ---: | ---: | ---: | ---: |
| First pass, 180 samples | 0.10 | 0.05 | 10 | 10⁻¹⁵ |
| Second pass, first 126 samples | 0.02 | 0.05 | 0 | 10⁻⁶ |

The check uses the paper's filter values. Zero disables the second MAC filter. It specifies founders, exact HWE with k = 0 and no keep-fewhet, samples before variants, no sample missingness cutoff, and exact mean-imputed PCA. None of these additional settings establishes the authors' choices. The simulated sample counts differ from the paper.

[P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) used merged autosomal nonpalindromic variants for PCA. Use `--sites nonpalindromic` for a biallelic SNP selection after preparing suitable inputs. [P092](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/) and [P244](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461026/) used LD panels. [R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) selected European samples and removed duplicate and ambiguous SNPs before QC. The duplicate definition is a user choice. Import alone cannot reproduce any of those analyses or determine ancestry.

The [PLINK 2 input](https://www.cog-genomics.org/plink/2.0/input), [binary export](https://www.cog-genomics.org/plink/2.0/data) and [BED format](https://www.cog-genomics.org/plink/1.9/formats#bed) references describe the upstream file conventions. The [validation record](plink-make-bed/RESULTS.json) uses PLINK 2.0.0-b.1.2 on Windows. Historical editions in the papers may differ. The seven comparison panels include a bundled synthetic Beagle fixture, two VCF shards and controls for missing quality values, half calls, duplicate IDs and sample subsets. Both QC stages compare the identity, order, alleles and packed genotypes of all retained records. The PCA check compares eigenvalues and sign-aligned coordinates at PLINK's printed precision.

Run the [independent comparison](../../tools/literature/plink_make_bed/check.py) from the repository root with Python 3, Java and a local PLINK 2 executable. Give the full executable path for PLINK 2 and a new directory.

```sh
python -B tools/literature/plink_make_bed/check.py java build/cli/omicsmatic-0.4.1.jar /path/to/plink2 new-check
```
