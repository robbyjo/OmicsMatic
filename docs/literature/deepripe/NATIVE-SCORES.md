# Released DeepRiPe variant scores

`deepripe scores` reads existing allele and RBP score tables. It reports the supplied reference and alternate scores when available, the signed alternate-minus-reference difference and its absolute value. The output keeps source row and channel order, including separate assays for the same RBP. Each P154 example row has eight trained input features for six RBPs. QKI occurs in three assays. [P154](https://doi.org/10.1038/s41588-024-01919-z) · [Original DeepRVAT feature definitions](https://deeprvat.readthedocs.io/en/latest/input_data.html)

| Input | Required companion or option | Score interpretation |
|---|---|---|
| HealthML `plus_scores.h5` or `minus_scores.h5` | Ordered `--variant-ids plus_vid.txt.gz` or minus-strand equivalent | The matrix stores `refscore` and the signed `diffscore`. The released matrices omit the absolute alternate-allele score. The upstream writer rounds the two allele probabilities and their difference separately to binary16. |
| Raw DeepRVAT `*_deepripe.csv.gz` | `--model parclip`, `eclip_hg2` or `eclip_k5` | The writer emits `chr,pos,Uploaded_variant,ref,alt` followed by RBP columns. Each value is the mean of the four original signed differences. Raw field names carry no cell-line metadata. |
| P154 annotated Parquet, CSV or TSV | Source columns `id chrom pos ref alt` and qualified `DeepRipe_…` fields | Reads the literal annotation names, including `DeepRipe_plus_QKI_lip_hg2`. Missing values stay empty. A retained identical ref/alt record has an explicit status and warning. The author quick-start Parquet file is a randomly generated software fixture. |
| P238 exported CMC or BGVEX score sheet | Source columns `RBP Model Variant Ref_score Alt_Score` | Both probabilities and the submitted assay label are retained. The paper used the absolute difference. The allele labels reflect workbook order and can differ from the genomic reference at that locus. |

[HealthML release description](https://github.com/HealthML/ukb-200k-wes-vep/blob/a42fe7ee9cacce223003b8aac8b72f3006184fc7/deepripe/readme.md) · [Original HDF5 writer](https://github.com/HealthML/faatpipe/blob/3f647324a78380eed7b921713a2a50b1ae7297f9/script/python/run_vep_deepripe.py) · [DeepRVAT source and four-shift averaging](https://github.com/PMBio/deeprvat/blob/4dd101fa17ea147000ec8ac6d58c3bb5e4e30d0d/deeprvat/annotations/annotations.py) · [P238 published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339621.1/mmc4.xlsx) · [Author quick start](https://deeprvat.readthedocs.io/en/latest/quickstart.html)

```bash
java -jar "$JAR" deepripe scores --scores plus_scores.h5 \
  --variant-ids plus_vid.txt.gz --rbp QKI --model eclip_hg2 \
  --region 21:10000000-20000000 --out chr21-qki

java -jar "$JAR" deepripe scores --scores annotations.parquet \
  --rbp QKI --out annotated-qki
```

A region uses 1-based inclusive boundaries and accepts a chromosome with or without the `chr` prefix. `--variants` accepts a four-column TSV with the exact header `chrom pos ref alt`, separated by tabs. Both the alleles and their order must match. Users must supply matching genome assemblies. The HealthML data use UK Biobank 200k exomes in GRCh38 coordinates. The HealthML insertion and deletion IDs encode the affected length, for example `21:10538656:D:25`. For these rows the output retains the full ID and leaves both nucleotide allele fields empty. [UK Biobank exome release FAQ](https://www.ukbiobank.ac.uk/media/jyzg1hlc/uk-biobank-exome-release-faq_v8-october-2020.pdf)

The output of `predict-original` can be passed directly as `--scores predictions.tsv`. Both reported alleles, the source strand, assembly and independently verified genomic reference are preserved. The original recorded delta retains its calculation precision. The `study-workbook` output `study-scores.tsv` is also accepted directly with the original cohort, sheet and worksheet row. A genomic reference is left empty when the source supplies only the reported allele order.

The HealthML release selected variants with an absolute difference of at least 0.25 in **any** source channel. Other channels for the same variant can have a small or zero effect. The optional HDF5 filter `--min-variant-max-abs` applies an inclusive threshold on the maximum across every stored source channel before selecting `--rbp` or `--model`. The release omits variants outside its original selection. Its lack of a row is insufficient evidence for a zero score. HDF5 strand comes from the `plus_` or `minus_` filename, or from explicit `--strand +|-`. Literal `_hepg2` and `_k562` suffixes identify the corresponding eCLIP channels. The remaining source labels select HEK293 PAR-CLIP. [Source selection and RBP labels](https://github.com/HealthML/ukb-200k-wes-vep/tree/a42fe7ee9cacce223003b8aac8b72f3006184fc7/deepripe)

The qualifier compares each output row directly against the released HDF5 arrays, original raw-wide test files, author example Parquet and the actual P238 workbook rows. It retains separate proof for the observed exome release, source fixtures and published study observations. [Independent comparison script](../../../tools/literature/deepripe/native_scores_compare.py) · [Reference restoration script](../../../tools/literature/deepripe/native_scores_references.py)
