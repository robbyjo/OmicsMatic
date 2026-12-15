# VCFtools on the public TBX15 region

The Finnish study P192 used VCFtools to estimate differentiation at rs10494217 between METSIM Finns and UK Biobank country-of-birth groups. The individual genotypes and matched-marker set were unavailable for replay. This independent calculation uses Finnish and British participants from the public 1000 Genomes Phase 3 reference. The rosters represent the FIN and GBR sampling populations. [P192 article](https://doi.org/10.1016/j.ajhg.2024.10.001) · [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3)

## Data and results

The GRCh37 TBX15 interval on chromosome 1 spans 119,425,669–119,532,179. The archived v5a genotype release contains 3,026 variants and all 2,504 Phase 3 participants in this interval. After selecting 99 FIN and 91 GBR individuals, the public panel retains 3,021 biallelic variants and five multiallelic variants. At rs10494217 (1:119469188 G>T), direct VCFtools gave a FIN–GBR Weir–Cockerham FST of **0.0406191**. [Ensembl GRCh37 gene record](https://grch37.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000092607) · [Phase 3 sample and population definitions](https://www.internationalgenome.org/category/population/)

| Calculation | Input and reference result |
| --- | --- |
| Per-site FST | 3,021 biallelic variants in 190 participants |
| Windowed FST | 63 occupied 20-kb windows at 2-kb intervals. Weighted FST ranged from −0.000428419 to 0.0463657 |
| Nucleotide diversity | All 3,026 sites in the 99 Finnish samples. Windowed π ranged from 0.000000505051 to 0.00166765 across 63 windows |
| Genotype filtering | A minimum MAF of 0.05 and called fraction of 0.90 retained 251 variants in the two-population panel |
| Linkage disequilibrium | All 276 distinct pairs among 24 nearby polymorphic SNPs, using 190 diploid dosages or 380 corresponding phased alleles per pair |

The three earlier upstream editions, 0.1.13, 0.1.15 and 0.1.16, share the five-column windowed π output schema. The 0.1.17 original also emits `N_MONOMORPHIC` immediately before `PI`. The numerical PI values and reported variant counts agree in the qualified inputs. The native output uses the five-column schema. The original adapter preserves the exact upstream columns. [VCFtools manual](https://vcftools.github.io/man_latest.html)

## Reproduce

Retrieve the GRCh37 regional VCF and its matching 20130502 sample panel, or regenerate the reference slice with `bcftools`. The command uses the upstream v5a chromosome-1 release and index.

```sh
base=https://1000genomes.s3.amazonaws.com/release/20130502
vcf=ALL.chr1.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz
bcftools view --no-version --regions 1:119425669-119532179 -Oz -o TBX15.vcf.gz "$base/$vcf"
curl --fail -o phase3.panel "$base/integrated_call_samples_v3.20130502.ALL.panel"
python3 tools/literature/vcftools_public_check.py \
  --input TBX15.vcf.gz --panel phase3.panel --jar omicsmatic.jar \
  --original 0.1.16=/path/to/original/vcftools --ld-executable /usr/bin/vcftools \
  --out new-tbx15-check
```

Repeat `--original VERSION=PATH` to check 0.1.13, 0.1.15, 0.1.16 and 0.1.17 on the same input. The released SourceForge 0.1.13 executable identifies itself as v0.1.13. The similarly named GitHub tag historically produced a different version. The full test uses the distribution build of 0.1.16 for LD. [Portable comparison program](../../../tools/literature/vcftools_public_check.py) · [Official original source](https://github.com/vcftools/vcftools)

**LD execution warning.** Two initial standalone LD processes using locally compiled copies of 0.1.13 and 0.1.16 terminated before returning a pair estimate. A header alone is an incomplete result. The distribution-supplied 0.1.16 executable completed both estimators on all of the same 24 SNPs. If an original exits unsuccessfully, use a fresh output directory and a verified installation. [Original VCFtools releases](https://github.com/vcftools/vcftools/releases)

## Packaged comparisons and failure behavior

Both the public and cumulative executables returned 50 original tables each, byte-for-byte equal to standalone upstream output. Each executable passed 58 native comparisons across the four releases. The checks covered overlapping, adjacent and empty windows, the minimum site-count filter, terminal windows, negative FST, partial diploid and entirely missing calls, and fixed REF or ALT genotypes. The diversity checks also covered selected-sample ploidy, multiallelic calls, an omitted trailing GT field and a FORMAT with no GT field. At 24 SNPs, the Java estimates matched independent squared Pearson correlations to within 2.23 × 10⁻¹⁶ for both LD estimators. [Aggregate comparison results](TBX15-PUBLIC-VALIDATION.json)

**Exit 3 means an upstream prerequisite is missing.** Supply a readable executable for the requested version and retry in a new output directory. **Exit 2 means that the inputs or analysis are invalid.** Check the diagnostic in `WARNINGS.md` and the console. In the controls, deliberately overlapping FST populations and polyploid genotypes for the native diploid diversity calculation produced no scientific table. If a selected sample has a haploid or unspecified-ploidy genotype, native windowed diversity skips the affected site and reports a warning.
