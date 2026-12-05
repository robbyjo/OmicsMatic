# Recurring pipelines in somatic mutation and human QTL studies

Repository links led to four software families in six studies. Each role below was checked against the primary methods. All 250 full texts were searched for the approved names. [Paragraph evidence](SOURCE-ROLES.json)

| Study | Software | Reported version | How the authors used it |
|---|---|---|---|
| [P036](https://doi.org/10.1038/s41586-025-09792-4) | hdp | Unreported | The authors used the hdp software to extract mutational signatures from normal tissues of patients exposed to cancer therapies. They organized samples by patient and tissue and ran 100 independent chains. |
| [P146](https://doi.org/10.1038/s41588-023-01545-1) | hdp | 0.1.5 | The hdp R package extracted mutational signatures and estimated their exposures along the patient phylogenies. The separate custom model for clustering variant allele fractions is described elsewhere in the article. |
| [P056](https://doi.org/10.1038/s41586-025-09762-w) | Ampliconseq | Unreported | Ampliconseq used VarDict to call mutations in targeted mouse sequencing. The authors applied pipeline noise filters and required supporting reads in overlapping amplicons. |
| [P165](https://doi.org/10.1038/s41588-026-02673-0) | Ampliconseq | Unreported | The authors used Ampliconseq as an independent check on replicate-based mutation calls. The pipeline used VarDict and modeled background substitution noise by amplicon position. |
| [P036](https://doi.org/10.1038/s41586-025-09792-4) | VarDict | Unreported | VarDict called variants in sufficiently covered sequencing-panel regions and provided an indel microsatellite-instability annotation used during filtering. |
| [P056](https://doi.org/10.1038/s41586-025-09762-w) | VarDict | Unreported | VarDict served as the mutation caller inside Ampliconseq for the mouse targeted sequencing data. The authors subsequently filtered candidate calls by read and overlapping-amplicon support. |
| [P165](https://doi.org/10.1038/s41588-026-02673-0) | VarDict | Unreported | VarDict called variants from GRCm39-aligned amplicon reads in the independent Ampliconseq validation of mutation calls. |
| [P157](https://doi.org/10.1038/s41588-024-01896-3) | GTEx pipeline | Unreported | The authors adapted the GTEx RNA-seq and QTL workflow for expression filtering, normalization and association. Their study changed a sample QC threshold and several splicing filters. |
| [P182](https://doi.org/10.1016/j.ajhg.2024.10.019) | GTEx pipeline | Unreported | The osteoarthritis study used the GTEx aggregate_rsem_results.py approach to combine RSEM gene quantifications across samples within its own Snakemake workflow. |

The GTEx uses cover an adapted expression/QTL workflow and a gene-level aggregation component. The P146 paper distinguishes its custom clone clustering from use of the hdp package for signature extraction. These four families await source-qualified integrations. [Implementation inventory](../omics-2023-2026/implementation-plan.md)
