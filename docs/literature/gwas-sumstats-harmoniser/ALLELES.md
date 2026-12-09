# Multiple sclerosis allele-count controls

These controls test how the harmoniser handles a change of reported strand or effect allele. Two independent human multiple sclerosis studies provide genotype counts for nine chromosome 10 polymorphisms. These papers supply technical checks for the software. P123 supplies the catalogued example of using strand consensus in a genome-wide analysis. [P123](https://doi.org/10.1038/s41588-026-02741-5)

## Which published counts were used?

For eight IL2RA variants, Table S2 of the 2008 study gives three genotype counts for cases and three for controls. Each homozygote contributes two copies of its allele and each heterozygote contributes one of each. Nine of the 32 resulting allele counts agree with the paper's Table 1. The other 23 differ. For example, Table S2 reports 12 AA and 150 AG controls at rs12722489, yielding 174 A alleles. Table 1 prints 1,742. The verifier preserves both values and derives the eight controls consistently from Table S2. The data do not establish the reason for the discrepancies. [Paper and Table 1](https://doi.org/10.1371/journal.pone.0004137) · [Original Table S2](https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0004137.s002)

The ninth polymorphism, rs11594656, has A/T alleles. Table 1 of the independent IL2 study reports Madrid genotypes TT, TA and AA as 186, 172 and 56 cases and 251, 244 and 48 controls. These reconstruct all four printed Madrid allele counts. The reported odds ratio rounds to 1.15 per A allele. Ensembl GRCh38 mappings identify the forward-strand reference base and coordinate at all nine sites. The control VCF includes only the two alleles assayed in each source table. [Madrid cohort, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2987360/#tbl1) · [Ensembl source records, versions and checksums](ALLELE-REFERENCES.json)

## Expected effect after alignment

The comparison computes the allelic odds ratio directly from the case and control counts for each effect-allele choice. The beta is its natural logarithm. Its standard error is the square root of the sum of the four reciprocal cell counts. Wald 95% odds-ratio intervals use the standard normal quantile. The z statistic and two-sided normal P value use the same standard error. The frequency field uses all called alleles across cases and controls. These definitions give checkable expected results for both effect directions. They do not reproduce an adjusted association model from either article.

| Forward votes | Reverse votes | Decision at a full-count threshold of 0.99 |
| ---: | ---: | --- |
| 99 | 1 | Use forward for A/T |
| 98 | 2 | Drop A/T |
| 2 | 98 | Drop A/T |
| 1 | 99 | Use reverse for A/T |
| 0 | 0 | Drop A/T and report an undefined vote fraction |

Each of the first four inputs cycles the eight genotyped nonpalindromic SNPs through 100 deterministic encodings. Every input also includes two encodings of the Madrid A/T SNP. Repeated entries are intentional and control the voting denominator. Together they test 410 encoding decisions from nine measured SNPs. The verifier checks each submitted identifier, both allele labels, the harmonisation code, the strand counts, the selected policy and eight numeric fields on admitted rows. It also checks that unresolved rows have missing harmonised effects.

## Restore and repeat

With the repository at the current working directory, restore the public sources and prepare the five profiles in a new directory. Install `antiword`, `bgzip` and `tabix` on the analysis host first.

```sh
scripts=tools/literature/gwas-sumstats-harmoniser
docs=docs/literature/gwas-sumstats-harmoniser
python3 "$scripts/allele_references.py" restore source "$docs/ALLELE-REFERENCES.json"
python3 "$scripts/allele_controls.py" prepare source controls
for profile in f99 f98 r98 r99 pal_only; do
    sample="controls/$profile"
    omicsmatic gwas-sumstats-harmoniser harmonise --sumstats "$sample/input.tsv" \
        --reference controls/sites.vcf.gz --threshold 0.99 --out "$sample/native"
    omicsmatic gwas-sumstats-harmoniser original --stage aligned --sumstats "$sample/input.tsv" \
        --reference controls/sites.vcf.gz --source "$HARMONISER_SOURCE" --python "$HARMONISER_PYTHON" \
        --threshold 0.99 --out "$sample/original"
done
python3 "$scripts/allele_controls.py" compare controls --engines native original --jar "$OMICS_JAR" --out comparison.json
```

The original stage requires the pinned upstream source and its compatible Python environment. Reference recovery verifies the full size and SHA-256 of each generation before accepting an object. [Original runtime setup](ORIGINAL.md)
