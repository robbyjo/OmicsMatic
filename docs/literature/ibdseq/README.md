# IBDseq

IBDseq estimates identity by descent between two individuals (IBD) and homozygosity by descent within one individual (HBD) using unphased diploid genotypes. The OmicsMatic executable JAR includes the r1206 caller. [Method paper](https://doi.org/10.1016/j.ajhg.2013.09.014) · [Publisher’s distribution](https://faculty.washington.edu/browning/ibdseq.html)

| Command | Inputs | Products |
| --- | --- | --- |
| `ibdseq prepare-panel` | Study VCF with allele-frequency and imputation-quality INFO fields, plus a diploid reference VCF on the same assembly | A GT-only VCF for both panels and an accounting of variant filters and exact REF/ALT matches |
| `ibdseq detect` | Genotyped VCF and optional sample, marker and region filters | Original IBD, HBD and LD-filter outputs for all pairs on one chromosome |
| `ibdseq score` | Genotyped VCF and selected sample pairs | Per-marker contributions, LD exclusions and selected-pair segments with pre-trimming LOD |

Use a new output directory for each run. Run `java -jar omicsmatic-0.4.1.jar ibdseq --help` to see the complete commands. Processing warnings go to standard error and the output directory’s `WARNINGS.md`. Check `analysis-status.json` before using results. An exit code of 3 indicates a skipped analysis and 2 indicates failure. [Caller options and diagnostics](ORIGINAL.md) · [Selected-pair scoring](NATIVE.md)

The ancient-DNA study used IBDseq as a comparator for ancIBD. Its allele-frequency panel, imputation-quality filtering and pooling of samples for LD estimation affect results. Supply study and reference samples from the desired populations. The panel command requires genotype data and reported imputation metrics from upstream processing. [Study and supplementary material](https://doi.org/10.1038/s41588-023-01582-w) · [P078 inputs, results and limitations](PAPERS.md) · [Paper tool uses](SOURCE-ROLES.json)
