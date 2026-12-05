# Reference context in the psoriasis study

P146 used MutationalPatterns 3.4.0 and BSgenome 1.60.0 to characterize mutations associated with psoralen exposure. The authors’ R notebook names the human UCSC hg38 genome package. It reads 16 whole-genome VCFs, constructs genomic ranges and calculates three- and five-base mutation spectra. The paper also reports a separate exome analysis. [Study methods and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC10632143/) · [Authors’ analysis notebook](https://github.com/Solafsson/somaticPsoriasis/blob/98bd7ff8f1afc777962c4fe411b8e49eb6acf868/Olafsson_SupplementaryCode3_psoralenSignature.Rmd)

| Public source | Contents and scope |
| --- | --- |
| Supplementary Table S4 | The published exome mutation table provides chromosome, hg38 position and reference and alternate alleles. It supports independent reference extraction for the released single-base substitutions. |
| Supplementary Table S5 | The authors report the 96-category psoralen signature probabilities. A second public copy is available in the study’s Mendeley deposit as `PUVA_signature_hdp_component.txt`. |
| Extended Data Fig. 4b source data | The workbook reports flanking contexts, mutation type, counts and relative counts for the whole-genome pentanucleotide profiles. |

The two original workbooks and the public dataset are available from the publisher and authors. [Supplementary tables](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-023-01545-1/MediaObjects/41588_2023_1545_MOESM4_ESM.xlsx) · [Extended Data Fig. 4 source data](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-023-01545-1/MediaObjects/41588_2023_1545_MOESM12_ESM.xlsx) · [Mendeley Data, version 1](https://doi.org/10.17632/phvh82vd9g.1)

## Technical checkpoint

The native command and original R `getSeq` returned byte-identical ordered tables for the eligible single-base rows in the released exome table. The check used BSgenome 1.80.0 and BSgenome.Hsapiens.UCSC.hg38 1.4.5. These versions describe the qualification environment. Package recovery is documented with the existing ArchR reference record. [Reference archive and verified GCS generation](../archr/REFERENCE-GCS.json)

**The original whole-genome spectra still require their source calls.** The authors’ notebook expects 16 named VCFs. The public deposit file listing contained no correspondingly named whole-genome VCFs, and the released exome table represents a different sequencing assay. The published count normalizations and the two public copies of the aggregate signature were cross-checked separately. Raw sequencing is held by the European Genome-phenome Archive. [EGA study](https://ega-archive.org/studies/EGAS00001004882) · [EGA dataset](https://ega-archive.org/datasets/EGAD00001011265)
