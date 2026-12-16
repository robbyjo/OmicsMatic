# OncoKB exports and SelectSim panel matrices

Use `oncokb select-annotated` for existing event annotations. Use `oncokb genie-matrix` for the GENIE preprocessing in [the SelectSim study](https://doi.org/10.1038/s41588-026-02661-4). Both operations run locally in Java without contacting an annotation service.

**Before accepting output**, inspect `WARNINGS.md` and `analysis-status.json`. For SKIP3, restore the indicated file or install the missing dependency only if permitted. Otherwise leave the analysis skipped. For FAIL2, correct the file, column mapping or option and retry in a fresh directory. Reject partial outputs. Keep study records, identifiers and authorized lookups in the approved analysis environment.

## Select existing annotations

```sh
java -jar omicsmatic.jar oncokb select-annotated --input annotated.tsv.gz \
  --label-column ONCOGENIC --sample-column Tumor_Sample_Barcode \
  --event-keys EVENT_ID --sample-roster samples.tsv --out selected
```

The default selector keeps `Oncogenic` and `Likely Oncogenic` after trimming whitespace and ignoring case. Use `--keep-labels` only for a documented alternative. Record a known edition with `--data-version`. Supply the sample column in the roster. For a separate export use `--annotations lookup.tsv --keys COLUMN,COLUMN`. Choose keys that identify the same allele, build, event type and context in both tables. An amplification and a deletion may share the same gene. Rearrangements may require both breakpoints or partners.

- `selected.tsv` preserves qualifying input records including repeated observations. Inspect `rows.tsv` for match status and original labels.
- `counts.tsv` summarizes label decisions. `burden.tsv` counts distinct consistently selected events per sample when sample and event keys are supplied. Inspect uncertain, incomplete and discordant events separately. Check coverage before interpreting zero for samples with `NO_INPUT_ROWS`.

### R012 study check

The [ancestry study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597819/) used OncoKB labels in MSK-IMPACT. Foundation Medicine used its own pathogenicity calls. The [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597819.1/41588_2025_2371_MOESM3_ESM.xlsx) permits checks of pooled estimates. Historical MSK event labels and their precise database edition remain unavailable.

We retained all 4,757 Table 1 rows, including 32 pairs with repeated descriptive keys. The weighted mean uses published cohort fractions. Its standard error is `sqrt(sum((weight * SE)^2)) / sum(weight)`. The largest absolute differences were below 4.55 × 10⁻¹² for effects and 2.48 × 10⁻¹⁵ for two-sided P values. Benjamini–Hochberg adjustment within 272 ancestry/cancer and alteration-class groups matched published FDRs within 3.00 × 10⁻¹⁵. A single table-wide adjustment changed FDRs by up to 0.7865. The separate 125 burden models showed larger differences, up to 0.00000859 in effect and 0.0000362 in P. The checker records these discrepancies and fits 32 evenly spaced records from each table in metafor.

An [independent study of cancer of unknown primary](https://doi.org/10.3389/fmed.2026.1777582.s001) supplied existing annotations. Direct selection and an exact four-column join agreed on all 41 specimen burdens and 179 retained rows among 475 identifiable events. Three rows lacked complete keys. A lookup built from the first 20 specimens left 94 of 182 identifiable events unmatched in the remaining 21 specimens. An unmatched event is unresolved.

## Construct the binary panel matrices

```sh
java -jar omicsmatic.jar oncokb genie-matrix --maf events.tsv \
  --samples samples.tsv --panels panels.tsv --genes genes.tsv \
  --catalogue authorized-sites.tsv --out matrices
```

Use UTF-8 tab-separated tables with these fields.

| Input | Column names |
| --- | --- |
| MAF | `Tumor_Sample_Barcode`, `Hugo_Symbol`, `Variant_Classification`, `HGVSp_Short` |
| Samples | `SAMPLE_ID`, `CENTER`, `SEQ_ASSAY_ID` |
| Panels | `SEQ_ASSAY_ID`, `Hugo_Symbol` |
| Ordered gene list | `gene` |
| Position lookup | `gene`, `mut` |

The [GENIE notebook](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/data_processing/notebook/genie_data_processing.ipynb#L1775-L1804) uses [SelectSim 0.0.1.3 filters](https://github.com/CSOgroup/SelectSim/blob/2e4dd3b15ca265c2b17ea8a0ddb5e99fdc5dc0ca/R/gam_utils.r). The [package documentation](https://github.com/CSOgroup/SelectSim/blob/2e4dd3b15ca265c2b17ea8a0ddb5e99fdc5dc0ca/R/data.R) identifies OncoKB v3.9. For the matrix named `missense`, the notebook excludes eight consequence classes, takes characters 3 through 1,000 of the protein string and strips trailing uppercase letters. Matching the gene and converted position can merge distinct substitutions. Any eligible consequence with a matching key can enter this matrix. The [truncating filter](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/data_processing/notebook/genie_data_processing.ipynb#L1735-L1753) includes nine consequence classes independently of the position lookup.

The matrices in each panel directory contain one binary value per observed sample and considered gene on that assay. Samples with retained hotspots come first, so align by sample ID across runs. `tmb.tsv` counts original missense and truncating rows before binary collapse. Off-panel events can affect these counts. Check `panels.tsv` and `excluded-samples.tsv` for denominators.

### R017 study check

The [released matrices](https://doi.org/10.5281/zenodo.13752870) cover 113 panels. The notebook totals agree across 84,299,224 binary entries, including 172,320 hotspot positives and 300,843 truncating positives. Three one-sample R vectors lost sample IDs. The five final cohorts total 74,136 samples. All 12,882,600 entries shared by MSK-IMPACT468 and the released primary and metastatic subsets agreed. A separate check converted the released panel into invented events with anonymous row IDs. Java then reproduced all 20,734,560 entries of the two matrices. This tests matrix construction without reconstructing the historical event annotations.

**The lookup definition affects results.** In [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447111.1/41588_2026_2661_MOESM4_ESM.xlsx), 2,478 rows describe 2,316 distinct gene–position pairs in 271 genes. They include 55 rows labeled Resistance. Of these positions, 46 occur only under Resistance. We compared all listed keys with the 2,270 keys carrying at least one Oncogenic or Likely Oncogenic annotation. The worksheet alone cannot establish the historical lookup contents.

For each of four lookups we ran the original R filters and Java on the same 8,057 held-out MAF samples from the [Zehir study](https://doi.org/10.1038/nm.4333). All 6,324,806 ordered matrix entries and 16,114 burden values per lookup agreed. The [cBioPortal DataHub release](https://github.com/cBioPortal/datahub/tree/582e2862e963f6f13840625dfbdaa09e7dcca560/public/msk_impact_2017) supplies IMPACT341 and IMPACT410 assay assignments. Its hotspot flags are zero throughout. One deterministic patient fold was reserved for recurrence calibration. A further 666 held-out metadata samples lacked a MAF record.

| Lookup | Positive hotspot cells | Positive truncating cells |
| --- | ---: | ---: |
| All published Table 3 positions | 8,023 | 15,649 |
| Table 3 two-label subset | 8,005 | 15,649 |
| Independent unknown-primary study positions | 2,657 | 15,649 |
| Sites found in at least five calibration patients | 5,546 | 15,649 |

After realigning sample IDs, the Table 3 definitions differed in 18 hotspot cells across 18 samples. No truncating cells changed. These checks evaluate historical filtering and matrix construction. They do not assign clinical meaning, reproduce the controlled GENIE input records or validate downstream co-mutation simulations.

## Reproduce the checks

Use Linux with Python 3.11 or later, Java 17 or later, and Rscript at `/usr/bin/Rscript`. We tested R 4.6.2 with readxl 1.4.5, metafor 5.0.1, reshape2 1.4.5 and jsonlite 2.0.0. If permitted, install missing packages in a private R library with `install.packages(c("readxl","metafor","reshape2","jsonlite"))`. Use a fresh output directory and keep study inputs and row-level outputs private.

```sh
python3 -B tools/literature/trait_evidence/oncokb_check.py \
  --jar omicsmatic.jar --inputs public-inputs --out study-check --download
```

The [checker](../../../tools/literature/trait_evidence/oncokb_check.py) downloads missing public study files and the pinned SelectSim helper when explicitly requested. It verifies input hashes and invokes the [comparison scripts](../../../tools/literature/oncokb). Retain the input directory to rerun without `--download`. Check `comparison.json` only after a successful exit. If downloads or installs are unavailable, leave the affected analysis skipped.

## Optional live annotation

**Live annotation was skipped in this comparison.** To use `oncokb annotate-original`, review [MSK's access requirements](https://faq.oncokb.org/licensing) and obtain the [supported Annotator v4.1.0 source](https://github.com/oncokb/oncokb-annotator/tree/77521cd2fc568422d87d84b73c24ca65b670a8e4). Run `java -jar omicsmatic.jar oncokb --help` for the event type and required arguments. This command contacts the selected service. Use a licensed instance only with your own approved account, private token file and authorization to transmit the input. The demonstration instance is restricted to public examples. A current service result cannot establish the historical database edition.
