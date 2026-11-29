# FINEMAP paper-use review

**FINEMAP runtime analyses have not started.** No FINEMAP archive was downloaded and no program was installed or executed. Its [original license](http://christianbenner.com/license_finemap_v1.4.html) requires indemnification and imposes copying/transfer restrictions alongside noncommercial use. The additional license decision is pending. Acceptable runtime setup and its own numerical/input validation must precede any analysis; otherwise skip the FINEMAP-dependent analysis and retain a clear warning.

This checkpoint adds **three reviewed uses and zero tool families**. The catalog has 250 paper identities, 2,743 observations, 2,037 reviewed uses and 706 pending reviews. Implementation remains at 189 scoped families (37 native and 152 upstream), with 243 missing labels. FINEMAP remains missing for implementation accounting. No release, author biological result or literature Pages publication is admitted.

The audit replays all 250 original XML identities, every named FINEMAP body paragraph and the additional bibliography context. Nine named paragraphs belong to these three papers. Original paper identities, raw extracted source pointers and near-name version tokens are preserved; prior reviews and unrelated tool uses remain unchanged.

| Paper | Verified reported edition | How it is used |
| --- | --- | --- |
| P136, [DOI](https://doi.org/10.1038/s41588-024-01913-5), PMC11525193 | 1.4 | Fine-mapping significant Japanese meta-analysis loci with dosage LD from the first BBJ cohort; starts with at most 10 causal variants, then uses 20 when the reported estimate reaches 10. Also applies the process to 37 corresponding UKB traits with White British LD. Uses marginal PPI. |
| P157, [DOI](https://doi.org/10.1038/s41588-024-01896-3), PMC11525184 | 1.3.1 | Fine-maps QTLs from summary statistics and in-sample covariate-adjusted LD alongside susieR 0.11.43. Fits all genes regardless of minimum P; reports the minimum PIP across the two programs and calls putative causal QTLs above 0.9. |
| P220, [DOI](https://doi.org/10.1016/j.ajhg.2025.08.013), PMC12696503 | 1.4 | Uses shotgun stochastic search with at most 10 causal SNPs per GWAS locus; LDstore 2.0 uses the same participants as each trait's GWAS. |

P136's exact output criterion for the adaptive 10-to-20 rerun and further locus accounting need Supplementary Note 3/author code. Its text reports 3,309 completed loci of 3,390 and names 48 MHC and 16 conditional-analysis exclusions; these statements alone do not account for every other locus. The MHC coordinates do not establish genome build on their own.

P157 reports default FINEMAP parameters and changes SuSiE effects from ten to five. That statement does not identify an extra FINEMAP flag. Its minimum-PIP consensus, CLPP, external GTEx reuse and reported low/missing-pQTL zero-filling during enrichment are separate downstream steps. Ordinary FINEMAP omissions must not silently become zero, and an original FINEMAP PIP is not the published consensus PIP.

P220 does not report a random seed, full command or covariate-residualization procedure for LD. A supplied LD matrix alone cannot prove its biological allele or participant correspondence. Historical author inputs, settings and full papers remain unqualified.

The verified editions are **1.3.1 and 1.4**. A later FINEMAP build and the existing native SuSiE command do not establish equivalence to them. The next implementation step is a typed original-program adapter with complete summary/LD captures, explicit model settings, native checks where supported, original-output retention and clear failure/skip behavior. Native helpers receive no additional family credit.

Source evidence and catalog checks:

```text
python tools/literature/finemap_review_source_audit.py --root . --xml-cache /existing/frozen/xml-cache
python tools/literature/finemap_review_catalog.py --root .
```

Read [reviewed roles](literature/finemap-reviewed-source-audit/ROLES.json), [the source profile](literature/finemap-reviewed-source-audit/SOURCE-PROFILE.json) and [catalog coverage](literature/omics-2023-2026/finemap-source-role-coverage.json). The complete original text remains in the private source cache. Public artifacts contain source identities, pointers and paraphrased roles.

The [qualification](literature/finemap-source-review-admission/QUALIFICATION.json) records five passing catalog/refusal tests on each host, the 951-entry checksum closure and the three source reviews with zero runtime credit.
