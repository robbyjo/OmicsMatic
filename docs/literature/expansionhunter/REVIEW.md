# Reviewing deposited human tandem-repeat genotypes

The native `expansionhunter review-genotypes` command recovered **865,549 variant rows and 8,978,991 distinct read-histogram bins** from the published Illumina ExpansionHunter v5 outputs. The two CHM1/CHM13 panels represent the same synthetic diploid mixture of two human cell lines. HG002 is a separate human benchmark genome. Each packaged run used a 512 MiB Java heap. [Original CHM1/CHM13 benchmark](https://github.com/broadinstitute/str-truth-set) · [HG002 benchmark](https://broadinstitute.github.io/str-truth-set-v2/tool_comparison_viewer.html) · [Scientific comparison](REVIEW-PACKAGE.json)

| Original v5 dataset | JSON files | Repeat records | No calls | Distinct read-histogram bins |
|---|---:|---:|---:|---:|
| CHM1/CHM13 positive loci, 40× | 293 | 146,296 | 14 | 1,810,805 |
| CHM1/CHM13 negative loci, 40× | 291 | 145,379 | 1 | 859,385 |
| HG002, 31× | 1 | 573,874 | 3,008 | 6,308,801 |

All 19 repeat-table fields were compared to a separate parser and the release's VCF arithmetic, including both confidence limits, reference copy count, ploidy, genotype, support classification and three allele-specific read counts. The full histograms contain 36,824,235 read observations. HG002 included 18,499 haploid repeat records. All 3,023 absent genotypes produced a visible no-call warning and remained in the output. In 148,225 records, putting the reference allele first changes the copy-number order between the original JSON and VCF conventions. [Tagged VCF writer](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/io/VcfWriter.cpp) · [Source measurements](REVIEW-SOURCE.json)

A separate original 2 × 250-bp HG002 run produced the original JSON and VCF for the same experiment. BCFtools and the Java commands reading JSON and VCF agreed on all seven STRs and six adjacent small variants, including allele depths. The original VCF omits contig declarations, which BCFtools reported while reading it. The source JSON provides full histograms and small-variant allele-presence likelihoods. The source VCF supplies FILTER, reference and alternate alleles, and formatted allele depths. Use the file containing the fields needed for interpretation. [Packaged comparison](REVIEW-PACKAGE.json) · [Original workflow](ORIGINAL.md)

## Agreement with independently assembled genomes

The deposited comparison tables and the JSON agreed for all 798,786 shared genotype strings and confidence intervals and every one of 2,388,606 available histogram totals. To assess genotyping accuracy separately, the comparison required called alleles at a common locus with the same ploidy in the short-read result and assembly truth. These are exact copy-number matches per complete genotype. [Table comparison](REVIEW-TRUTH.json)

| Dataset | Evaluable genotypes | Exact assembly matches | All assembly allele sizes inside their corresponding reported intervals |
|---|---:|---:|---:|
| CHM1/CHM13 positive loci | 146,282 | 125,527 (85.8%) | 126,280 |
| CHM1/CHM13 negative loci | 145,378 | 140,853 (96.9%) | 141,153 |
| HG002 | 488,651 | 395,350 (80.9%) | 405,068 |

The comparison retains the number of table-only loci, uncalled genotypes and unequal ploidies. In HG002, 15,891 shared rows had different reported ploidies and 2,569 lacked a jointly called genotype. A call outside these benchmark intervals or catalog panels was not assessed. These two human benchmarks measure software behavior and assay accuracy independently of P179's Swedish ataxia participants. [P179 study evidence](PAPERS.md) · [Results by denominator](REVIEW-TRUTH.json)

## Reproduction

The validation scripts use Python 3.12, `requests`, `ijson` 3.4.0.post0 and `google-crc32c` 1.7.1. Run `tools/literature/expansionhunter/review_acquire.py` on an empty work directory to recover 585 original JSON outputs and the investigators' two comparison tables. It verifies Google Cloud Storage generations, byte counts and publisher CRC32C checksums. `review_source.py init` reads the JSON by locus and checks v5 genotype, ploidy and support rules; `review_source.py truth` checks the independently released comparison tables. `review_package.py` accepts the directory, packaged JAR and its SHA-256. For its paired-file check, place the validated original 2 × 250-bp HG002 workflow's `genotypes.json` and `genotypes.vcf` under `paired/`. The three benchmark Java runs process the full inputs, including the 445,804,436-byte single HG002 JSON. [Verified sources](REVIEW-SOURCES.json) · [Original historical workflow and input recovery](ORIGINAL.md)

The GRCh38 reference index was checked against all 865,549 repeat intervals. Restore its exact generation with the command in the reference receipt. The individual genotype sources, paired files and detailed call and histogram tables are retained privately with full member checksums. [Reference restoration](REVIEW-REFERENCES.json) · [Scientific retention](REVIEW-RETENTION.json)

For the separate small-variant caller, the native likelihood and allele-status decisions matched the tagged C++ source across 5,760 numerical controls. [Native commands](NATIVE.md) · [Small-variant likelihood comparison](MODEL-RECOVERY.json)
