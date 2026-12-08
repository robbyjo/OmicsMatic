# IsoQuant on sequenced RNA standards and human cell-line RNA

IsoQuant 3.5.0 recovered 52 of 69 physically present Lexogen transcripts from Oxford Nanopore R10.4 cDNA when the annotation withheld 26 transcripts. Ten of the 26 withheld transcripts were recovered, with one false positive among 11 novel predictions. All 12 quantitative cells in the IsoQuant column of Supplementary Table 5 and 15 Figure 2a workbook cells matched. These libraries consist of experimentally sequenced physical RNA molecules. [Methods paper](https://doi.org/10.1038/s41587-022-01565-y) · [Published comparisons](REVIEW-PUBLISHED.json)

| Sequenced cDNA | Supplied annotation | Matched / predicted | Matched / 69 present | Withheld recovered |
| --- | --- | ---: | ---: | ---: |
| R10.4 | 43 retained | 52 / 53 | 52 / 69 | 10 / 26 |
| R9.4 Q12 | 43 retained | 50 / 53 | 50 / 69 | 8 / 26 |
| R10.4 | All 69 | 66 / 66 | 66 / 69 | — |
| R9.4 Q12 | All 69 | 66 / 68 | 66 / 69 | — |

Use record **7611877** for the sequenced BAMs. An earlier record labels an object R10.4 HQ whose byte length and depositor MD5 match the corrected R9.4 Q12 BAM. Record 7121404 supplies the reference genome and expressed, retained and excluded annotations. The Methods, annotations, workbook and table calculations support 26 withheld transcripts. The last sentence of the table caption says 23. The workbook retains an earlier IsoQuant column with nine withheld transcripts recovered. The “IsoQuant3” column and plotted values agree with the current run. Figure-source F1 uses precision and sensitivity rounded to one decimal percentage point. [Corrected sequences](https://doi.org/10.5281/zenodo.7611877) · [Annotations](https://doi.org/10.5281/zenodo.7121404) · [Methods supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10344776/)

The original executable and packaged adapter processed each complete BAM with each annotation. Across four fits, 32 of 44 scientific products were identical after decompression. The other 12 had identical data records after excluding comment headers and sorting. Native Java reproduced all 240 transcript-model counts, 12 ambiguity, unassigned and unaligned counter values and 748 TPM entries (including 16 original unassigned rows) across the four fits. [Packaged comparisons](REVIEW-COMPARISON.json)

## Independent study

The Isosceles study deposited original transcript models and quantification, physical standards with known concentrations, and matched human cell-line measurements. Re-scoring these estimates agreed with 29 numeric figure-source or rendered-report values. This study used different SIRV annotations and sequencing data from the original IsoQuant paper. [Independent study](https://doi.org/10.1038/s41467-024-51584-3) · [Deposited estimates](https://doi.org/10.5281/zenodo.8180604) · [Author reports](https://github.com/Genentech/Isosceles_paper/tree/e91a408d7c9994241dc96040edb228ca8659028d/reports) · [Comparisons](REVIEW-EXTERNAL.json)

- **Incomplete SIRV annotation.** Strand-specific multi-exon intron-chain matching identified 39 true predictions (32 known and seven novel), four false positives and 20 missed chains (five known and 15 novel). Precision was 90.7% and recall was 66.1%. The truth set had 59 distinct multi-exon chains, of which the incomplete annotation retained 37. In the overcomplete experiment, 98.6% of assigned abundance belonged to correct SIRV and ERCC transcript IDs. The quantity behind the source label “read precision” is a fraction of total TPM.
- **Physical RNA sequin mixes.** Spearman correlations against titrated concentrations across 160 transcripts were 0.9682 and 0.9775 for mixes A and B. Mean relative differences were 0.743 and 0.783. The former measures rank agreement, the latter relative error in normalized abundance.
- **GM12878 endogenous RNA.** Among 20,531 transcripts with Illumina TPM above one in the authors’ transcript universe, the PacBio–Illumina, Nanopore–Illumina and PacBio–Nanopore Spearman correlations were 0.4582, 0.5702 and 0.6501. Illumina provides a cross-platform measurement. Absolute biological abundance in the cell line is unknown.

## Reproduction

Use Python 3.12, R with SummarizedExperiment, gffcompare 0.12.6, pypdf 5.3.1, IsoQuant 3.5.0 and the JAR identified in BUILD.json. Run the following from the checkout using a new work directory. Scripts preserve source mapping order, the authors’ transcript universe, thresholds, tied ranks and zero-abundance observations. [Original code](https://github.com/ablab/IsoQuant/tree/8ed062d16e4724aae38a1806cc1ba7d6055b6be7) · [Build](BUILD.json) · [Versioned references](REVIEW-REFERENCES.json) · [Scientific archive](REVIEW-RETENTION.json)

```sh
python3 tools/literature/isoquant/review_sources.py "$WORK"
mkdir -p "$WORK/software"
tar -xzf "$WORK/refs/gffcompare-0.12.6.Linux_x86_64.tar.gz" -C "$WORK/software"
python3 tools/literature/isoquant/review_run.py "$WORK" "$ISOQUANT"
python3 tools/literature/isoquant/review_primary.py "$WORK" --score --helper "$ISOQUANT_SOURCE/misc/reduced_db_gffcompare.py"
Rscript tools/literature/isoquant/review_reports.R "$WORK"
python3 tools/literature/isoquant/review_external.py "$WORK"
python3 tools/literature/isoquant/review_package.py "$WORK" "$JAR" --run
```
