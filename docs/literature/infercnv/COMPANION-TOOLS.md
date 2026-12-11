# Heat-map and optical-mapping software in two studies

The source review adds four software labels and six paper uses to the 250-paper catalog. The two heat-map packages remain pending. Bionano call review, coverage normalization and the original conversion utility have public-data comparisons. [Current optical-mapping evidence](../bionano-optical-mapping/README.md) Version-matched R sources are available for the two heat-map packages. The original optical-mapping studies used two different versions of each Bionano program.

| Program | P225, dup15q in human cortex | P082, complex-karyotype leukemia |
| --- | --- | --- |
| NGCHM | The authors used the R package 0.13.0 to generate interactive heat-map files and inspected the results in the NGCHM viewer. The paper leaves the viewer version unspecified. | |
| infercnvNGCHM | The R adapter 0.1.1 converted inferCNV analysis data for NGCHM visualization. | |
| Bionano Solve | Version 3.6.1 analyzed human optical maps against GRCh38 with both the rare-variant workflow and de novo haplotype assembly. Coverage supported copy-number assessment in both workflows. | Version 3.7 called somatic structural variants from optical maps. The authors also describe estimating fractional copy-number changes from normalized label coverage. |
| Bionano Access | Version 1.6.1 supported review, masking, confidence filtering and curation of structural-variant and copy-number calls. | The authors list version 1.7.1 in the software inventory. They leave the Access operations unspecified. |

P225 reports the heat-map programs in its bioinformatics methods and the optical-mapping programs on physical page 15 of Document S1. The viewer and R package share one NGCHM catalog label. P082 identifies Solve in the optical-mapping methods and gives both software versions in the code availability statement. [P225 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339625/) · [P225 supplement, page 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc1.pdf#page=15) · [P082 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631769/)

## What remains to validate

- **NGCHM and infercnvNGCHM.** Use the reported R releases to export an original inferCNV result. Check the exported matrix, gene and cell ordering, annotations, and the viewer's ability to open the file. The inspected historical sources declare the reported versions. Neither paper gives a source revision. [NGCHM 0.13.0](https://github.com/MD-Anderson-Bioinformatics/NGCHM-R/blob/db0f9ff57800e8126dec95297b0006b8a15a069c/DESCRIPTION) · [infercnvNGCHM 0.1.1](https://github.com/broadinstitute/infercnvNGCHM/blob/944f2658516d8a695d28d6a18e2c579e3522e398/DESCRIPTION) · [Viewer](https://github.com/MD-Anderson-Bioinformatics/NG-CHM)
- **Bionano Solve and Access.** A runtime comparison needs the applicable releases, human optical-map inputs, reference and mask files, and an original disposition for accepted and filtered variants. P225 gives enough detail to specify the filters; P082 identifies Access only through its software inventory. [Bionano software documentation](https://bionano.com/software-and-data-analysis-support-materials/)

The source census checks the original XML for all 250 papers and verifies the page, literal-name offsets and checksum of the supplemental PDF. Every reference file includes a generation-specific restore command. [Source records](COMPANION-ROLES.json) · [Original P225 references](P225-REFERENCE-GCS.json)
