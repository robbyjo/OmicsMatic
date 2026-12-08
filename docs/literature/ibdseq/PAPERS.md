# IBDseq in the 250-paper review

Ringbauer et al. (P078) ran IBDseq on imputed genotypes to evaluate identity-by-descent (IBD) detection in low-coverage ancient human genomes. They compared its precision and recall with ancIBD and reran it after removing transitions susceptible to ancient DNA damage. P078 was the only direct application found in the 250 fixed full texts. P041 cites the IBDseq method paper while naming RefinedIBD v.102 as its caller. [Nature Genetics paper](https://doi.org/10.1038/s41588-023-01582-w) · [Full-text role audit](SOURCE-ROLES.json)

## The published benchmark

Four approximately 20× Afanasievo genomes provided six pairs with 134 curated reference segments longer than 4 cM. The authors downsampled the data at six whole-genome depths (2, 1, 0.75, 0.5, 0.25 and 0.1×) and four 1240k capture depths (2, 1, 0.75 and 0.5×). Supplementary Note 10 describes filtering the imputed variants to minor allele frequency above 0.01 and imputation INFO above 0.8, then combining the four ancient genomes with 503 European individuals from 1000 Genomes for allele-frequency estimation. Figure S16 compares IBDseq with ancIBD. Figure S17 evaluates the effect of retaining only transversions. Each point summarizes 50 replicates for one depth and length bin. [Supplementary Notes 4, 5 and 10 and Figures S16–S17](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf)

At 1× 1240k capture, the figure coordinates give the following percentages. In the longest bin, unfiltered IBDseq precision reached 56.8%. Restricting to transversions reduced recall in all four bins at this depth. [All figure coordinates and standard errors](STUDY-FIGURES.tsv)

| Length (cM) | All SNPs, precision | All SNPs, recall | Transversions, precision | Transversions, recall |
|---|---:|---:|---:|---:|
| 5–6 | 38.1% | 47.3% | 40.3% | 42.1% |
| 6–8 | 46.9% | 65.8% | 47.8% | 61.7% |
| 8–12 | 44.7% | 90.5% | 38.7% | 86.8% |
| >12 | 56.8% | 98.0% | 47.9% | 93.6% |

We recovered all 160 plotted points and 320 standard-error axes from the vector PDF. The 40 unfiltered IBDseq points appear twice and agree across figures within 0.00000027 for every mean and standard error. All 40 ancIBD comparator points from Figure S16 also agree with means and standard errors independently calculated from the published workbook within 0.00000028. [Numerical checks](STUDY-FIGURES.json) · [Published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM9_ESM.xlsx)

**Exact historical IBDseq runs remain unavailable.** The workbook contains the ancIBD and IBIS replicates. It does not provide the IBDseq per-replicate rows. We verified 108 text and code files, including the source cells in 58 notebooks, against the pinned author repository. No IBDseq command was found. The examined public panels yield diploid calls for only one of the four positive-reference individuals, leaving zero complete positive pairs. The source's IBDseq version, flags and all 50 input realizations remain unverified. Replaying that experiment would require those imputed panels and run settings. [Author code audit](STUDY-AUTHOR-CODE.json) · [Study-genotype availability](../ibis/PAPERS.md)

## Run the two-cohort workflow

```sh
java -jar omicsmatic-0.4.1.jar ibdseq prepare-panel --study ancient.vcf.gz --reference eur503.vcf.gz --out merged
java -jar omicsmatic-0.4.1.jar ibdseq detect --vcf merged/panel.vcf --out calls --threads 4
```

For Figure S17's sensitivity analysis, add `--transversions true` to `prepare-panel` and use fresh output directories. The native operation takes biallelic A/C/G/T SNPs, computes minor allele frequency as the smaller of AF and 1−AF, and requires both thresholds to be strictly exceeded. In the public imputed VCF, `AF` is target-sample alternate-allele frequency derived from dosage or genotype probabilities, `RAF` is reference-panel frequency, and `INFO` is imputation quality. Files with different field names can specify `--af-field` and `--info-field`. The publication does not name a VCF AF key. These field choices refer to the measured Hazelton input. [Study input provenance](../ancibd/ORIGINAL-PAIR-REFERENCES.json) · [Independent preparation](../../../tools/literature/ibdseq/study_inputs.py)

Use disjoint sample names and the same coordinate build, chromosome labels, and ordered REF/ALT alleles in both inputs. A missing reference locus or allele-orientation mismatch is counted and excluded. The program writes the study GT columns followed by the reference GT columns and preserves diploid missingness and phase separators. Additional INFO fields, dosages, and genotype probabilities are omitted from the resulting GT-only VCF. Read `panel-summary.tsv` for the counts at each filter and `WARNINGS.md` when an input or selection limits the analysis. A missing file produces SKIP3, and invalid inputs produce FAIL2. [Implementation](../../../src/main/java/org/jlinalg/cli/IbdseqPanelPrepare.java) · [Detector outputs and recovery](ORIGINAL.md)

## Independent execution on measured P078 study data

The P078 authors distribute chromosome 3 imputed genotypes for six ancient individuals from Hazelton. We processed this measured example with the 503 European individuals named in the 1000 Genomes Phase 3 panel. All inputs used GRCh37. Of 77,345 imputed study records, 43,440 failed the strict MAF threshold and 19,749 additional records failed the strict INFO threshold. The remaining 14,156 matched the reference with exact ordered alleles. Of these, 2,941 were transversions. For both selections, the Java output matched the header sample order, marker fields and every genotype of an independent Python merge. [Measured comparison](STUDY-COMPARISON.json) · [Phase 3 references, exact object generations and restore commands](STUDY-REFERENCES.json)

| Input | Samples | Markers | After LD thinning | IBD segments | HBD segments | IBD between ancient individuals |
|---|---:|---:|---:|---:|---:|---:|
| Hazelton GT | 6 | 77,013 | 786 | 0 | 0 | 0 |
| Hazelton GT, GP >0.99 | 6 | 77,013 | 1,934 | 0 | 0 | 0 |
| Available diploid negative controls | 5 | 81,416 | 1,012 | 0 | 0 | 0 |
| Hazelton + EUR, all passing SNPs | 509 | 14,156 | 1,570 | 5,851 | 152 | 13 |
| Hazelton + EUR, transversions | 509 | 2,941 | 1,040 | 5,665 | 134 | 8 |

Unmodified IBDseq r1206 and the packaged detector used the original defaults for allele count, LOD, error model, LD and trimming. The small panels used two threads and the merged panels used four. All 15 output tables of IBD, HBD and LD-excluded markers matched with every row and duplicate retained. Thirteen were byte-identical. Only IBD row order differed on the two multithreaded 509-sample panels. The three small inputs emitted explicit completed-with-warnings statuses for zero segments. Five of the study's 13 negative controls had public diploid genotypes suitable for this check. [Parameters, provenance and comparisons](STUDY-COMPARISON.json)

The independent ancIBD 0.5 analysis of the six Hazelton individuals supplied seven chromosome 3 calls. A query matched when one segment in the same pair covered at least half its genetic length. At ≥5 cM, eight of nine ancient-pair IBDseq queries matched ancIBD with all SNPs and six of seven matched with transversions. In the opposite direction, six of seven ancIBD queries matched IBDseq under each filter. At ≥8 cM, the corresponding forward counts were eight of eight and six of seven, and all six ancIBD queries matched in each comparison. These are measures of agreement between callers on different ancient individuals from those in the published benchmark. Estimating biological precision and recall for Hazelton would require an independent truth set. [Comparison and denominators](STUDY-COMPARISON.json) · [Measured ancIBD comparator provenance](../ibis/PAPERS.md)

## Reproduce and restore

Restore the source inputs from the existing P078 private study vault and the reusable reference files from their recorded GCS generations. The `study_inputs.py` stages `plink` and `merge` prepare the independent controls. Run `study_run.py original` with the authors' IBDseq JAR, then `study_run.py package` and `study_run.py compare` with the OmicsMatic JAR. Both accept the stage and JAR as positional arguments. Run `study_figure.py` with the original supplement and published ancIBD cross-check table. Keep participant-level inputs, calls and segment outputs in a private directory. The archived scientific files, alias inventory and restoration instructions are available on the authorized Linux host. [Validation scripts](../../../tools/literature/ibdseq) · [Reusable reference receipt](STUDY-REFERENCES.json) · [Private scientific custody](STUDY-PRIVATE-RETENTION.json)
