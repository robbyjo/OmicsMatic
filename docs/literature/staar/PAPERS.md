# STAAR in the 250-paper catalog

P154 used STAAR 0.9.6 as a rare-variant association benchmark in 161,822 unrelated UK Biobank participants of European ancestry. The fixed corpus contains one direct application. Six other articles discuss the original method, cite it, or use a related package. The role audit records their article identifiers and paragraph checksums. [P154](https://doi.org/10.1038/s41588-024-01919-z) · [Source roles](SOURCE-ROLES.json)

## What P154 tested

The authors compared methods on 21 quantitative traits used to train DeepRVAT, 13 held-out quantitative traits and 63 binary traits. Their STAAR configuration supplies 21 continuous PHRED annotation columns and filters variants to 0 < MAF < 0.001. Each gene has up to five masks covering putative loss of function, missense, disruptive missense, the union of putative loss of function and disruptive missense, and synonymous variants. Disruptive missense required both a deleterious SIFT prediction and a probably damaging PolyPhen-2 prediction. The R driver fits a phenotype-specific Gaussian or logistic null, skips masks with fewer than ten observed alternative alleles or more than 10,000 variants, and records `results_STAAR_O` from the original package. [Paper Methods](https://doi.org/10.1038/s41588-024-01919-z) · [Deposited configuration and R scripts](https://doi.org/10.5281/zenodo.12742896)

The released postprocessing removes duplicate full rows within a phenotype and mask, keeps EAC ≥ 10, applies Bonferroni correction across the supplied eligible mask rows and takes the within-gene minimum. An eligible row with a missing P value propagates to a missing gene result. The next R adjustment uses the number of nonmissing gene results for that trait and tests adjusted P < 0.05. The Methods report 19,388 tested genes. The CLI exposes both denominators explicitly. The release supplies the analysis code and omits the UK Biobank per-mask P values, exact allele counts and genome-wide corrected STAAR results. Refitting those models requires the approved participant inputs. The separate 470,000-exome release supplies DeepRVAT and REGENIE results. [Deposited analysis](https://doi.org/10.5281/zenodo.12742896) · [470,000-exome release](https://doi.org/10.5281/zenodo.12736824) · [Native command](NATIVE.md)

## What the public figures and tables establish

| STAAR result in Figure 2 | Trained quantitative | Held-out quantitative |
| --- | ---: | ---: |
| Significant gene–trait associations | 255 | 70 |
| Significant ranked associations with an external trait comparator | 255 | 69 |
| Externally matched at that rank | 205 | 53 |
| Associations shown in ranked replication curve | 499 | 149 |
| Externally matched by the last visible rank | 300 | 81 |

The figure reader reconstructed the bars and 2,592 ranked observations across the four methods from the published vector PDF. As an independent check on geometry and ranking, all 272 trained and 77 held-out DeepRVAT rank-level replication flags with an external comparator matched the flags in Table S6 after sorting by P value. Table S6 contains 352 significant DeepRVAT results. All of its replication flags also match a stable gene–trait join to the 2,073 external study rows in Table S7. These checks establish the reported aggregate STAAR discovery and replication counts. The ranked curves carry no STAAR gene identifiers or individual P values. [Figure reconstruction](STUDY-FIGURES.json) · [Supplementary tables](STUDY-TABLES.json)

Figure 4c contains 38 visible STAAR markers across the 63 tabulated binary traits. A tolerance of 0.04 PDF points on its logarithmic vertical axis identifies 27 exact integer discovery counts. Five visible points correspond to at least 1,000 discoveries. The largest has a compatible interval of 6,201–6,237. The remaining 25 traits have no visible STAAR marker. The authors report calibration problems for rarer binary outcomes. [Figure 4](https://doi.org/10.1038/s41588-024-01919-z) · [Figure receipt](STUDY-FIGURES.json)

## Independent check of the correction

Li et al. released significant unconditional gene-centric STAAR-O tests from 12,316 TOPMed participants in Table S5. Seventeen of 21 published rows include at least ten distinct observed SNVs. This supplies a lower bound on the observed allele count. The four other rows have unknown eligibility. The certified rows represent 13 gene–trait pairs for LDL cholesterol and total cholesterol, with coding and noncoding masks. Exact P values from these selected rows were passed to the P154 authors’ R helper and the packaged Java correction. The observed denominators were seven and six genes. A second comparison supplied 19,388 for both traits. All 52 gene-level and outer-adjusted P values agreed to within 3.1 × 10⁻¹⁵ relative error and all 26 strict-threshold decisions matched. Both analyses concern the published selection. Inferring a full-cohort testing result requires the unreported masks and genes. [Original STAAR study](https://doi.org/10.1038/s41588-020-0676-4) · [Numerical comparison](STUDY-NATIVE.json)

## Reproduce these checks

Restore each original public object using its versioned `restore` command and check its SHA-256. Use Python 3.11 or newer and PyMuPDF 1.26.7 for the figure geometry. Set `STUDY_TOOLS` to the repository’s `tools/literature/staar` directory. Start in a fresh output directory. The original aggregation helper uses R with dplyr. [Reference and restore details](STUDY-REFERENCES.json)

```sh
python3 -B "$STUDY_TOOLS/study_tables.py" --paper supplement.xlsx --topmed topmed-tables.xlsx --out study
python3 -B "$STUDY_TOOLS/study_figures.py" --pdf paper.pdf --workbook supplement.xlsx --out study
Rscript --vanilla "$STUDY_TOOLS/study_original.R" deeprvat-analysis.zip study/topmed-s5-certified.tsv original
python3 -B "$STUDY_TOOLS/study_native.py" --input study/topmed-s5-certified.tsv --original original --native native --jar "$OMICS_JAR" --out STUDY-NATIVE.json --run
```

The private archive contains the complete per-rank and visible-marker tables, the exact selected inputs, direct R results and native gene results. Its scientific inventory supplies the restoration paths and per-file checksums. [Retention receipt](STUDY-PRIVATE-RETENTION.json)
