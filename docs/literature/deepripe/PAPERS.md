# DeepRiPe in two human genetic studies

DeepRVAT used RNA-binding predictions as inputs to a rare-variant association model. SpliTWAS compared the magnitude of predicted binding changes at schizophrenia-associated exons. Screening all 250 archived articles and their references recovered two direct uses. The DeepRVAT Methods paragraph is headed *DeepRiPe* even though the software name is absent from the sentence itself. Neither paper gives an exact DeepRiPe release or model-file checksum. [Frozen source audit](PAPERS-SOURCE-ROLES.json)

## P154 · UK Biobank rare variants

The authors annotated 12,704,497 exome variants in a study of 161,822 unrelated UK Biobank participants of European ancestry. Supplementary Table 3 specifies sequence-only models following Monti et al., with signed alternative-minus-reference predictions. Eight of the 34 annotation columns represent six RBPs. QKI has separate HepG2 eCLIP, K562 eCLIP and PAR-CLIP columns. The other five represent KHDRBS1 in K562 eCLIP and ELAVL1, TARDBP, HNRNPD and MBNL1 in PAR-CLIP. The supplement cites the Ohler lab code as accessed in July 2022. The released DeepRVAT quick-start example contains 208,981 annotation rows, and its documentation identifies the data as randomly generated. The individual-level cohort analysis remains access-controlled. [Paper](https://doi.org/10.1038/s41588-024-01919-z) · [Author package and quick-start](https://doi.org/10.5281/zenodo.12742874) · [Annotation definitions, Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM4_ESM.xlsx)

The authors separately deposited empirical **feature importance** values from 15 UK Biobank sample splits. For each split, their pipeline trained the SHAP explainer on 3,000 training participants and calculated importance on 1,000 validation participants. The 510 released values summarize the influence of annotation features on DeepRVAT predictions. For the boxplots, the authors divided each feature's importance by the largest of the 34 values in that split. For the bar plot, they averaged each feature over all 15 splits, divided by the largest of those 34 means, then omitted 11 binary features. The two normalizations give different quantities. [Original numerical objects and analysis notebook](https://doi.org/10.5281/zenodo.12742896)

All 510 original scores and their split-relative values reproduced exactly. The largest difference among the 34 final relative importances was 1.12 × 10⁻¹⁶. The eight RNA-binding features ranged from 0.000280 for QKI K562 to 0.00868 for TARDBP relative to 1 for the strongest overall annotation. We also read all 23 labeled quantitative bars directly from the publisher's vector figure. The largest difference in normalized height was 1.41 × 10⁻⁷. In Supplementary Figure 8, the quantitative bar chart appears under the printed letter **a** at left. The caption identifies it as **b**. The quantitative boxplots appear under **c**. [Figure 8, PDF page 24](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM1_ESM.pdf#page=24) · [Numerical and figure comparisons](STUDY-COMPARISON.json)

## P238 · BrainGVEX and CommonMind

The authors retained cis-SNPs within 500 bases of either splice site of an associated exon and evaluated absolute differences between the two allele scores. Table S3 stores an exon identifier, transcript strand, two reported alleles, a model, an RBP and both scores for each result. There are 142 model outputs spanning 98 RBP names in ten HepG2 and K562 eCLIP models for each exon–variant unit. A genomic allele may appear against multiple exons. [Paper](https://doi.org/10.1016/j.ajhg.2024.06.001) · [Complete original Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339621.1/mmc4.xlsx)

| Table S3 | Exon–variant units | Distinct genomic alleles | Model/variant/RBP rows | Reported significant RBPs |
|---|---:|---:|---:|---:|
| CommonMind (CMC) | 192 | 175 | 27,264 | 13 |
| BrainGVEX (BGVEX) | 246 | 214 | 34,932 | 16 |

The package preserved all 124,392 original score cells, matched all 62,196 signed and absolute differences, and recovered the 12 shared significant RBPs. The largest difference in the 284 group means of absolute differences was 3.47 × 10⁻¹⁷. All 29 reported p-values matched the workbook. The figure captions identify a Wilcoxon signed-rank test. The released files supply query scores and reported significant p-values. Recomputing the paired tests would require the original matched control draws and their binding scores. [Numerical comparisons](STUDY-COMPARISON.json) · [Published analysis repository](https://github.com/gxiaolab/SpliTWAS/tree/adad2eaf647af97056e3043dce43ae2d82cfe956)

**The reported allele labels require a reference check.** The GRCh37 forward-reference base matched one of the two reported alleles in all 438 units. The historical score pattern is consistent with using the strand-oriented genome as the first input and placing the literal second allele in that sequence. This yielded 174 observed alternate substitutions and 83 unchanged-reference comparisons on the plus strand. On the minus strand, the resulting genomic base falls outside the two reported alleles for all 181 units. The original-model check recovered 49,416 released probabilities for the 174 observed substitutions within 4.18 × 10⁻⁷. The separate unchanged-reference check covered 23,572 released probabilities within 5.24 × 10⁻⁷. For interpreting naturally occurring genomic effects, use the observed-allele subset. The workbook operation preserves the authors' published scores for all units. [Original-model comparison](ORIGINAL-COMPARISON.json) · [Allele and strand counts](STUDY-COMPARISON.json)

**The figure labeled CommonMind follows the BrainGVEX worksheet.** We compared the empirical CDF of absolute score differences with the plotted cohort-colored step in each published panel, using 100 interior score thresholds per RBP. The thresholds span 0–0.1 with a ±0.00002 horizontal allowance for the PDF's rounded coordinates and a 0.0004 vertical allowance. All 1,600 comparisons in BrainGVEX Figure S10 matched its own worksheet. In Figure S11, 223 of 1,300 matched the CommonMind worksheet and all 1,300 matched the BrainGVEX worksheet for the same RBP names. All 16 p-values printed on S10 agreed with Table S3 to the last displayed decimal place. The 13 CMC p-values are supplied in Table S3. This figure discrepancy does not determine how the original tests paired the controls. [Original Figures S10 and S11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339621.1/mmc1.pdf#page=11) · [Per-panel calculation](STUDY-COMPARISON.json)

## Reproduce and restore

The 115 entries in the reference manifest contain 68,788,122 bytes of unmodified public publisher tables and PDFs, author software archive members, and human reference-genome responses. Each has an exact-generation restore command and a complete SHA-256 readback. The 98 hg19 sequence responses are bounded to the published P238 sites. Detailed outputs from new analyses stay in the analyst-selected study directory. [Reference locations and recovery](STUDY-REFERENCES.json) · [Study scripts](../../../tools/literature/deepripe/) · [Command guide](README.md)

```sh
python study_p154.py --refs "$REFS" --out "$STUDY_DIR/P154-source"
java -jar "$JAR" deepripe feature-importance \
  --splits "$STUDY_DIR/P154-source/P154-splits.tsv" --out "$STUDY_DIR/P154-output"
java -jar "$JAR" deepripe study-workbook \
  --workbook "$REFS/P238-s3.xlsx" --out "$STUDY_DIR/P238-output"
python study_p238_prepare.py --workbook "$REFS/P238-s3.xlsx" \
  --original-windows-dir "$REFS" --out "$STUDY_DIR/P238-source"
python study_figures.py --refs "$REFS" --shap "$STUDY_DIR/P154-source/aggregate.json" \
  --out "$STUDY_DIR/figures.json"
python study_compare.py --refs "$REFS" --jar "$JAR" \
  --splits "$STUDY_DIR/P154-source/P154-splits.tsv" \
  --P154 "$STUDY_DIR/P154-output" --P238 "$STUDY_DIR/P238-output" \
  --figures "$STUDY_DIR/figures.json" --assembly "$STUDY_DIR/P238-source/P238-reference-summary.json" \
  --out "$STUDY_DIR/comparison.json"
```

The P154 extractor parses the two checksum-pinned numerical objects with Python's opcode reader and unpacks only the expected 34-element float arrays. It executes no serialized Python code. Numerical extraction uses Python 3.11 or later. The figure comparison used PyMuPDF 1.25.5.
