# Manta

P089 used Manta 1.4.0 on human whole-genome alignments to identify rearrangements involving BCL2 and MYC. The authors filtered the somatic calls with default settings, screened candidates in IGV 2.7.2, and estimated frequencies from junction and reference reads at both ends. Their public coordinate pairs, counts and figure worksheets support direct verification of the latter steps. [P089 Methods](https://doi.org/10.1038/s41588-023-01561-1) · [Study results](PAPERS.md)

| Command | Inputs and result |
| --- | --- |
| `manta original-call` | Runs Manta 1.4.0 on indexed alignments and an indexed FASTA in matched tumor–normal, tumor-only, single or joint germline mode. Retains the original compressed callsets and indexes, sample labels, FILTER states and zero-call outcomes. |
| `manta review-loci` | Reads Manta VCF and named BED intervals. Groups reciprocal breakends, matches junctions to targets and writes original selected records with their per-sample PR/SR counts. |
| `manta review-bedpe` | Matches the two endpoints in the published BEDPE to target intervals. Preserves separate source rows sharing a patient ID. |
| `manta read-frequency` | Computes the published allele-frequency statistic from each junction count and both reference counts. Retains untestable rows and differences from reported values. |

**To run the caller**, supply the tagged Manta 1.4.0 distribution, Python 2.7 and the indexed alignments and reference. Use `omicsmatic manta --help` for executable paths and region options. **SKIP3** identifies an unavailable prerequisite. **FAIL2** identifies invalid input or a failed analysis. Inspect `WARNINGS.md` for the affected file and recovery action. [Original workflows](ORIGINAL.md) · [Historical Manta guide](https://github.com/Illumina/manta/blob/v1.4.0/docs/userGuide/README.md)

**For manual review**, supply the scored somatic VCF and target BED on the same assembly. Open the selected VCF and original alignments in IGV. P089’s patient sequencing reads are access controlled and the original visual review decisions remain unverified. [Native commands](NATIVE.md) · [Paper evidence](PAPERS.md)

The paper’s 55 source-table frequency estimates were reproducible from its published counts. The endpoints selected in its BEDPE depend on the specified target intervals. All 18 rows intersect the authors’ plotting windows, while 11 intersect the transcript spans. [P089 source verification](PAPERS.md) · [Local build and tests](BUILD.json) · [Independent cancer callsets](REVIEW.md)
