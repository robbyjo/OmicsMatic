# Public APOE-stratified Alzheimer’s disease associations

We checked 30 Table 1 loci in the study’s European-ancestry GWAS releases. The authors combined estimates from multiple cohorts and software packages. Participant-level genotype probabilities, phenotypes and covariates would be needed to repeat the historical SNPTEST fits. [Study](https://www.nature.com/articles/s41588-026-02713-9) · [Cohort software](PAPERS.md)

| Accession | Analysis | Data rows read | Loci present |
|---|---|---:|---:|
| GCST90861026 | ε4/ε4 | 9,723,486 | 27/30 |
| GCST90861027 | ε4/ε3 | 14,172,716 | 30/30 |
| GCST90861028 | ε4/ε3 and ε4/ε4 pooled | 14,672,059 | 30/30 |
| GCST90861029 | ε3/ε3 | 17,161,907 | 30/30 |
| GCST90861030 | ε2/ε2 and ε3/ε2 pooled | 10,336,311 | 27/30 |
| GCST90861031 | Individual-level carrier interaction, meta-analyzed | 17,381,738 | 29/30 |

All six compressed files matched their source MD5. Reading 1,208,597,601 compressed bytes and 83,448,217 data rows yielded 173 lead rows. The GWAS Catalog metadata reports 9,732,487 SNPs for GCST90861026, 9,001 more than its data rows. Each of the five other metadata counts exceeds its data-row count by one. [Checksums, accessions and reference generation](SUMMARY-REFERENCES.json)

## Table 1 associations

We matched GRCh38 positions and alleles, reversing the effect allele in 42 of 60 rows. For rs73223431 the Table 1 identifier contains an extra period. Its numeric coordinate and the Table 2 identifier independently give chr8 position 27,362,470. [Comparison details](SUMMARY-COMPARISON.json)

| Quantity | Compatible at the printed and source precision |
|---|---:|
| Odds ratio | 60/60 |
| Lower 95% confidence limit | 60/60 |
| Upper 95% confidence limit | 58/60 |
| Effect-allele frequency | 47/60 |
| P value | 60/60 |

All 60 genome-wide decisions agreed at P < 2.5 × 10⁻⁸. The two outlying upper confidence limits were rs10792831 in carriers and rs11218343 in ε3/ε3. The largest frequency difference was 0.1047 at two carrier results. At rs679515 the paper gives 0.70 and the release gives 0.8047. At rs10792831 the corresponding values are 0.56 and 0.4553. The reason for the differences is unresolved. [All discrepancies](SUMMARY-COMPARISON.json)

## Table 2 interactions

The authors combined within-cohort carrier contrasts, and their per-copy analysis accounts for cohort. Using the pooled releases gives the following comparisons at P < 0.0017. [Methods](https://www.nature.com/articles/s41588-026-02713-9)

| Public calculation and paper comparator | Available | Same direction | Same significance decision |
|---|---:|---:|---:|
| Difference of pooled carrier and ε3/ε3 estimates vs. the dominant model | 28/28 | 27/28 | 27/28 |
| Released individual-level interaction meta-analysis vs. the dominant model | 27/28 | 27/27 | 25/27 |
| Inverse-variance weighted slope across pooled ε4 copy counts vs. the cohort-adjusted additive model | 26/28 | 26/26 | 26/26 |

The first comparison changes the decision for rs2274119. The released interaction changes it for rs7805419 and rs34173062. Its release lacks rs187023552. The copy-count calculation also lacks rs75932628. [Per-variant effects, standard errors and P values](SUMMARY-COMPARISON.json)

## Reproduce the comparison

Obtain the P107 article XML and gzip it as `PMC13649558.xml.gz`. The comparator verifies the decompressed article SHA-256. From the repository root, the following commands restore the 14 public reference files and repeat the comparison. The GCS restore and direct EBI extraction gave byte-identical reports. [Public article XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13649558/fullTextXML)

```sh
python3 -B tools/literature/snptest/summary_references.py restore --manifest docs/literature/snptest/SUMMARY-REFERENCES.json --out p107-references
python3 -B tools/literature/snptest/summary_compare.py --article-xml-gz PMC13649558.xml.gz --sources p107-references > p107-comparison.json
```

The restore reads GCS generation 1796852059592414. The manifest records compressed sizes, checksums and URLs for a fresh extraction. [Reference manifest](SUMMARY-REFERENCES.json) · [Source reader](../../../tools/literature/snptest/summary_sources.py)
