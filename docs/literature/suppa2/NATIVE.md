# SUPPA2 inclusion from transcript TPMs

Use `suppa2 psi` when the input is an alternative splicing event definition. Use `suppa2 isoform-psi` to calculate each transcript’s share of its gene’s expression. Both calculate a separate value for each sample. An IOE event can combine multiple inclusion transcripts and can use a different denominator from the whole gene. [SUPPA 2.3 event calculator](https://github.com/comprna/SUPPA/blob/24a095cd339bbb708f6ea255afe4b902a6a79712/psiCalculator.py) · [Isoform calculator](https://github.com/comprna/SUPPA/blob/24a095cd339bbb708f6ea255afe4b902a6a79712/psiPerGene.py)

## From Salmon to event PSI

Create a tab-separated manifest with columns `sample` and `quant`. The second column points to each sample's `quant.sf` or `quant.sf.gz`. Relative paths start at the manifest's directory. The matrix command aligns transcripts by ID even if the sample files list them in different orders. It checks for duplicate IDs, matching transcript lengths, complete axes and finite nonnegative TPMs. The first sample sets transcript order and the manifest sets sample order.

```sh
omicsmatic suppa2 salmon-matrix --samples libraries.tsv --out tpm
omicsmatic suppa2 generate-events --gtf genes.gtf.gz --format ioe \
  --events SE,SS,MX,RI,FL --boundary strict --out annotation
omicsmatic suppa2 psi --ioe annotation/events_SE_strict.ioe \
  --expression tpm/expression.tsv --save-tpm true --out exon-skipping
omicsmatic suppa2 isoform-psi --gtf genes.gtf.gz \
  --expression tpm/expression.tsv --out isoform-usage
```

The expression TSV header contains **sample names only**. Each data row starts with a transcript ID followed by its TPMs. Use the annotation and transcriptome release actually used for quantification. The default `--transcript-ids exact` preserves version suffixes. Explicit `--transcript-ids ensembl-stable` removes numeric Ensembl transcript version suffixes and preserves the PAR_Y designation. It writes the complete mapping to `transcript-ids.tsv` and rejects collisions and conflicting original versions across samples. Stable IDs alone cannot establish that two transcript models have the same exons.

For each IOE row and sample, the numerator is the sum of TPMs over the inclusion transcripts, and the denominator is the sum over all transcripts listed for that event. PSI is their ratio. The optional `--total-filter` applies to the denominator and includes values equal to the threshold. `events.psi` contains the result. `--save-tpm true` also writes `events.tpm`, including the denominator for filtered cells.

| Input condition | Event PSI | Isoform PSI |
| --- | --- | --- |
| Required transcript missing | All samples for that event receive `NA` in the PSI and optional TPM files. Check the identifier mapping. | The missing transcript is omitted, and expressed transcripts use the sum over available members of the same locus. |
| Zero total TPM | `nan` in the affected sample, total TPM zero | `nan` in the affected sample |
| Positive total below `--total-filter` | `nan` in that sample, observed total TPM retained | The original isoform calculation uses no positive expression threshold. |

The GTF isoform path sorts transcripts by genomic span and splits disconnected transcript clusters of the same gene on each chromosome and strand before calculating their denominators. `--ioi` instead uses the transcript groups already supplied in that file. Use `--gtf` to reproduce the original GTF grouping procedure. `isoforms.psi` identifies each row by gene/locus and transcript.

## Input diagnostics

The original event reader retains the first valid definition of a repeated event and the last valid expression row of a repeated transcript ID. Repeated transcript IDs within an event list contribute with their supplied multiplicity. Malformed data rows are counted and skipped. The native warning file records representative identifiers and corrective actions for these cases. Nonfinite or negative values in a supplied expression matrix receive a warning. For direct Salmon input the matrix command requires valid TPMs.

**Exit 3** indicates a missing file or runtime. **Exit 2** indicates invalid settings, an unusable matrix or a failed operation. Read `WARNINGS.md` and the manifest in the output directory, correct the named issue and choose a fresh output directory. Successful runs may still contain `NA` and `nan`. Preserve these distinctions when estimating group means or testing differences.

## Independent verification

Six public GEUVADIS lymphoblastoid cell lines were quantified with Salmon 0.8.2 against GENCODE v27. The native matrix preserved every one of the 1,202,406 source TPMs across 200,401 transcripts. Direct SUPPA 2.3 and an independent implementation checked event and isoform PSI on chromosome 17, using a positive filter and a deliberately omitted transcript as additional controls. The 359,616 PSI values and 207,342 event TPM values compared to original software agreed numerically, including missingness. The study used Indonesian whole blood, Salmon 1.9.0 and Ensembl 110. Its evidence is reported separately. [Numerical comparisons](NATIVE-COMPARISON.json) · [GEUVADIS source files and restoration](NATIVE-REFERENCES.json) · [Scientific result retention](NATIVE-RETENTION.json) · [P201 study audit](PAPERS.md)
