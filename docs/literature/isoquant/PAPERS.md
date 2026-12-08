# IsoQuant in the 250-paper catalog

Zhao et al. used **IsoQuant 3.5.0** to identify transcript isoforms from long-read Nanopore data. P027 is the only article in the 250-source audit with a verified use. The Methods cite the original software paper. All 30 sample records in the Nanopore accession identify the version, describe targeted RT-PCR amplicons and list one compressed BED of transcript isoforms. The companion short-read accession contains 14 samples. The targeted deposit provides no whole-transcriptome library for checking unrelated endogenous genes. [P027](https://doi.org/10.1038/s41586-025-09853-8) · [Nanopore data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288884) · [Short-read data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288885) · [Corpus audit](SOURCE-ROLES.json) · [Source verification](STUDY-PUBLICATION.json)

## External validation on ordinary host transcripts

We used direct-RNA sequencing of wild-type young-adult *C. elegans* from Roach et al. Their Supplemental Table 1 identifies ERR3245472 and ERR3245473 as **technical replicates**. Tables 1 and 2 report 957,639 and 82,283 passing basecalled reads. Their whole-transcriptome analysis reports 13,905 splice isoforms across 10,179 genes at this stage. The benchmark below tests assignment and counting on a smaller defined host panel. Its reference is Ensembl release 104, and its two libraries do not provide biological-replicate variance. [Roach et al.](https://doi.org/10.1101/gr.251314.119) · [Original sequence data](https://www.ebi.ac.uk/ena/browser/view/PRJEB31791) · [Published study totals and control analysis](STUDY-SCIENCE.json)

We took the first 50,000 complete reads from each library in deposit order. Each read competed against the full WBcel235 genome using minimap2 2.22. Only primary alignments with mapping quality of at least 20 and fully contained in exactly one of the prespecified ordinary host-gene intervals entered IsoQuant. Thirteen of the 15 proposed gene names matched the release-104 annotation. The exact symbols `eft-3` and `eft-4` were absent and received no replacement. Coverage was uneven across the panel. [Read-source records](STUDY-INPUTS.json) · [Gene selection and mapping](STUDY-HOST.json)

| Measurement | ERR3245472 | ERR3245473 |
| --- | ---: | ---: |
| Selected reads | 312 | 288 |
| Reads with a splice junction in the raw alignment | 307 | 278 |
| Reads whose intron chain changed in IsoQuant's corrected BED | 7 | 8 |
| Inferred transcript models | 10 | 11 |
| Model IDs already in the supplied annotation | 9 | 10 |
| Reads supporting exactly one inferred model | 270 | 273 |
| Reads supporting multiple models | 11 | 13 |
| Reads unassigned to an inferred model | 31 | 2 |

Nine inferred intron chains matched across both technical replicates by chromosome, strand and exon junctions. Eight shared models also had identical outer transcript endpoints. Each library contained one constructed model whose intron chain was absent from the supplied annotation. These observations describe the measured panel and do not establish a new biological transcript. [Coordinate and model comparisons](STUDY-SCIENCE.json)

**Source warning.** IsoQuant detected poly(A) in two reads from each panel, 0.6% and 0.7%, and issued a low-poly(A) warning for both. The packaged original retains that warning. Before interpreting transcript endpoints or calling completeness, check whether your input retained poly(A) and inspect the original log for the model rules applied. [Original program](https://github.com/ablab/IsoQuant/tree/8ed062d16e4724aae38a1806cc1ba7d6055b6be7) · [Packaged study checks](STUDY-PACKAGE.json)

## Original and native results

The direct and packaged original 3.5.0 calls agreed on every scientific row in 11 products for each library, including corrected reads, assignments, model-to-read links, annotation GTFs, counts and TPMs. Comparisons preserved repeated rows and ignored run-specific header comments and row order. Native model counting reproduced each inferred model’s unique read support and the source’s ambiguous and unassigned counts. Native TPM conversion agreed at source precision across the gene, annotated-transcript and constructed-model outputs in both libraries. [Package comparison](STUDY-PACKAGE.json)

When multiple-model reads were apportioned fractionally and all usable reads formed the TPM denominator, source and native outputs also agreed. In ERR3245473 the full-precision assigned mass was 286 reads, while summing the source's two-decimal feature counts gave 286.01. Using those emitted counts reproduced the original residual TPM of 6,909.722222. Preserving the printed count precision matters for this calculation. [Fractional-count comparison](STUDY-FRACTIONAL.json)

## Reproduce the external controls

Restore the 12 original references by their recorded GCS generations into a fresh stage containing `refs/` and `analysis/`. The private study archive preserves the real ordinary host BAMs, the source and packaged output tables, and the complete numerical checks. [Reference generations](STUDY-REFERENCES.json) · [Archive recovery](STUDY-PRIVATE-RETENTION.json)

1. Run `study_inputs.py STAGE` to establish the two verified read prefixes and their input receipt. Build the archived minimap2 v2.22 source and run `study_host.py STAGE --aligner /path/to/minimap2 --isoquant /path/to/isoquant` with the original release 3.5.0. This creates the ordinary host panel, direct annotation-guided fits and coordinate reference. Run `study_science.py STAGE` to check the independent calculations.
2. Run `study_package.py STAGE JAR SHA256 --isoquant /path/to/isoquant`. The program checks all 22 original product comparisons and the native counting/TPM tables.
3. Run `study_fractional.py STAGE --isoquant /path/to/isoquant` followed by `study_fractional.py STAGE --jar JAR --sha256 SHA256` to reproduce the fractional-count sensitivity. The exact qualified JAR digest is recorded in both numerical checks. [Study programs](../../../tools/literature/isoquant)
