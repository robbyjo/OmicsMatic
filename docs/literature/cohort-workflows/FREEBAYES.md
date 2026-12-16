# FreeBayes in three human studies

**Validation scope.** OmicsMatic runs the original caller through `freebayes call-original`. Its Java commands count observations at supplied alleles, project VCF calls to tables and evaluate filters. The public GM12878 control supports a direct comparison with FreeBayes 1.3.4. P198 and P202 support published table checks only. The corresponding donor and clinical calling analyses were skipped.

| Paper | Authors’ use | What can be checked |
|---|---|---|
| [P139, allele-specific chromatin accessibility](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525195/) | FreeBayes 1.3.4 counted reference and alternate observations at previously phased variant sites. | Compare Java counts and the adapter against the original caller on public GM12878 alignments. Historical and current read counts differ. |
| [P198, pseudoautosomal recombination](https://doi.org/10.1016/j.ajhg.2024.09.005) | FreeBayes 1.3.2 called variants at dbSNP sites in pooled alignments for each donor. | Check published genotype totals and crossover counts. Donor reads require [dbGaP access](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001887). |
| [P202, meiotic recombination and ploidy](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808983/) | FreeBayes 1.3.2 called variants with its defaults. The authors used vcf2tsv and separate genotype classification rules. | Recalculate aggregate effect estimates from the supplement. Individual clinical calls and code require author access. |

## P139 public cell-line comparison

**Only 1 of 100 pooled allele-count pairs matched the historical paper.** The released table has 5,527 supporting reads. The newly retrieved [ENCODE GM12878 alignments](https://www.encodeproject.org/experiments/ENCSR637XSC/) yielded 25,752. The correlation of total depths was 0.761 and the mean absolute difference in alternate-read fraction was 0.0462. The [historical processing script](https://github.com/DeplanckeLab/Context-TFs/blob/1b7b889e2173063321bd3902a72f945c5fc82eac/AlleleSpecificBinding/ASB.pipeline.atac.groseq.hpc.sh) used GRCh37/Ensembl 75. ENCODE supplies GRCh38 alignments. Exact reproduction would require the historical alignments or their input selection, processing details and exact phased panel release.

| Public input | Alignment records | Heterozygous calls | Reference + alternate reads |
|---|---:|---:|---:|
| ENCFF981FXV | 2,475,695 | 94 | 8,679 |
| ENCFF962FMH | 2,143,231 | 95 | 7,489 |
| ENCFF440GRZ | 2,657,476 | 93 | 9,584 |
| Three replicates pooled | 7,276,402 | 96 | 25,752 |

The [published workbook](https://zenodo.org/records/12684117) has 36,119 peak pairs. The comparison used the designated lead and dependent ATAC fields. A second pair of dependent-count columns disagreed on 43 of 11,662 comparable rows. The [panel verifier](../../../tools/literature/freebayes_study_p139.py) identified 103 unique mappings in the first 25 Mb of chromosome 1 and retained 100 sites that also matched the public heterozygous benchmark. References were the [UCSC mapping chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz), [hg38 chromosome 1](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr1.fa.gz) and [GIAB HG001 v4.2.1](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/).

The adapter and [original FreeBayes 1.3.4](https://github.com/freebayes/freebayes/releases/tag/v1.3.4) agreed on genotype, depth, allele counts and strand counts for all 400 variants. The public package matched 399 complete VCF records byte for byte. One pooled QUAL field differed by 5.98 × 10⁻¹⁷ Phred units. A second build matched all 400 records. Command and reference paths differed in VCF headers. Java `observations` matched all 400 reference/alternate pairs and all strand-count tuples. Pooled counts equaled the three replicate sums at every site. In `allele-table`, heterozygosity in the supplied panel retained 400 rows. Restricting by the called genotype retained 378. Both selections matched their respective definitions.

## P198 and P202 published tables

[P198 Tables S2 and S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568759.1/mmc2.xlsx) support separate checks. Table S2 contains 118,327 polymorphism rows at 104,528 positions from 1000 Genomes. Each row totals 1,599 male and 1,603 female genotypes. In Table S3, 13,146 intervals came from 13,012 distinct sperm. The 798 flagged intervals represent **795 distinct sperm**, matching the paper.

The [P198 source filter](https://github.com/dwbellott/sperm_seq_scripts/blob/79728ec0b7da369e899aaf3ad3d40c5ff92a6795/pipeline.pl#L241) uses counts of called alleles. The Methods describe support from more than two reads per allele and a frequency range of 0.25–0.75. Use `freebayes par-filter` to inspect these definitions separately when authorized inputs are available. Neither table provides the required donor-level calls.

[P202 Tables S1 and S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808983.1/mmc1.pdf) give four potentially overlapping dataset sizes of 96,660, 44,324, 93,341 and 74,009. Across eight contrasts, recalculation from printed coefficients and standard errors differed by at most 0.00086 for odds ratios, 0.0031 for Wald confidence limits and 0.0024 for two-sided P values. These checks do not validate clinical classifications. The Methods leave the B-allele fraction denominator and exact boundary treatment uncertain and give the same genotype label to both tails. Use `freebayes baf` for explicit numerical filters only.

## Run the checks

With Python 3.11 or later, install PyMuPDF 1.26.5 in your analysis environment for the P202 PDF. The [verifier](../../../tools/literature/cohort_workflows/freebayes_check.py) downloads only the two public supplements, checks their SHA-256 digests and writes aggregate JSON. The XLSX comparison works without PyMuPDF. To work offline replace `--download` with `--sources DIR` containing `P198-tables.xlsx` and `P202-supp.pdf`.

```sh
python3 tools/literature/cohort_workflows/freebayes_check.py tables --download --out table-check
```

For the separate P139 check, keep raw and per-site results in a private working directory. The [alignment reader](../../../tools/literature/freebayes_study_encode.py) uses the three public accessions above. The [study comparator](../../../tools/literature/freebayes_study_compare.py) runs four routes named `original`, `native`, `alleles-panel` and `alleles-call`. The following command grades **existing runs**. Point `STAGE` to the prepared directory containing `P139-panel`, the independently generated `P139-direct` controls and all four `P139-<route>` directories. Supply the same JAR used to generate those results.

```sh
python3 tools/literature/cohort_workflows/freebayes_check.py gm12878 \
  --stage "$STAGE" --jar "$JAR" --out gm12878-check
```

## Warnings and recovery

- **SKIP3** indicates an unavailable prerequisite. Restore the missing input or install the specified runtime. A missing FreeBayes executable or a different declared release skips the original analysis without publishing calls. If the PDF reader is missing, the independent P198 result remains available.
- **FAIL2** indicates an invalid request, checksum mismatch or failed comparison. Check file versions, assembly, sample identifiers and input digests. Retry in a fresh output directory.
- **A successful software comparison can still differ from the published measurements.** Review the P139 historical count warning, the comparison JSON, and each run’s `analysis-status.json` and `WARNINGS.md` when present. Keep P198 and P202 individual-level analyses marked as skipped unless the corresponding authorized data become available.
