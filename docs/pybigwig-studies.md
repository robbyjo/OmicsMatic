# BigWig accessibility and RNA coverage

The native Java `pybigwig` command scores genomic intervals and prepares an unstranded LaDDR expression matrix. It reads local BigWig v4 tracks and requires no Python installation. All genomic coordinates are zero-based and half-open. Use a new output file on a filesystem supporting hard links.

## Score accessibility windows

```sh
java -jar omicsmatic.jar pybigwig windows --track KC_G.bw --sizes fly.sizes \
  --width 500 --step 50 --mode auto --out kc-accessibility.tsv
java -jar omicsmatic.jar pybigwig stats --track KC_G.bw --bins regions.bed \
  --mode exact --out kc-exact.tsv
```

The Nature study scored γ-KC chromatin accessibility in full 500-base windows advancing by 50 bases. On the deposited γ-KC track, the dm6 reference lengths for 2L, 2R, 3L, 3R, 4, X and Y reproduce the reported 2,750,893 coordinates. The UCSC size file uses a `chr` prefix and the deposited track lacks it. Select those seven rows and use the track’s names in the headerless two-column size file. The study does not provide its exact size file or say whether it requested exact means. [Study methods](https://doi.org/10.1038/s41586-023-06936-2) · [Source track collection](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163697)

The default `auto` mode selects the available zoom reduction closest to and at most half the query width. Its mean uses the stored zoom sums, coverage and pyBigWig’s partial-record weighting. If no eligible level exists, it reads raw intervals. `exact` weights each original value by the number of represented bases overlapping the interval. Both modes preserve an uncovered mean as `NA`. A measured zero contributes to a mean. Of 2,773 windows checked in both modes, 2,727 had different default and exact values. [pyBigWig API and zoom behavior](https://github.com/deeptools/pyBigWig) · [Comparison results](literature/pybigwig-studies/QUALIFICATION.json)

## Prepare an unstranded LaDDR coverage matrix

```sh
java -jar omicsmatic.jar pybigwig laddr --manifest samples.tsv \
  --bins batch_0.bed.gz --out normalized.tsv
```

Give the tab-separated manifest a `sample` and a `path` column. Paths can be absolute or relative to the manifest. The BED4 name must end in `_relativeStart_relativeEnd`, for example `gene_A_0_50`. The matrix preserves sample order and sorts its rows by gene and relative midpoint, following LaDDR v1.0.0.

For each sample the command reads the genome-wide `sumData` header value with pyBigWig’s integer conversion. It calculates exact bin means over represented bases, assigns zero to fully uncovered bins, and divides by the ratio of sample depth to the cohort median. Then it adds eight and takes log₂. On 640 comparison bins in two public Geuvadis samples, the maximum absolute difference from the authors’ unstranded coverage preparation was 3.56 × 10⁻¹⁵. These were analyst-selected GRCh38 bins and recount3 coverage tracks for individuals named in the authors’ manifest. The comparison covers matrix preparation before covariate regression, latent modeling or QTL fitting. [AJHG study](https://doi.org/10.1016/j.ajhg.2026.06.005) · [LaDDR v1.0.0](https://github.com/PejLab/LaDDR/tree/2addf6febbeb652562630621ba09cad5b626a29d) · [Recount3 track provenance](https://rna.recount.bio/docs/raw-files.html)

## Warnings and required actions

- **Uncovered intervals** appear as `NA` in mean output and as log₂(8) in the LaDDR matrix. The command reports their count. Check chromosome names and assembly when coverage is unexpectedly absent.
- **Zero sample depth** triggers a warning and uses LaDDR’s unit scaling for that sample. A nonpositive cohort median stops the analysis. Check the track headers and cohort selection.
- **For more than 1,024 samples**, supply `--median-depth NUMBER` from the original LaDDR setup. Its seeded subset determines the median. For matrices above 25 million cells, split BED4 by gene into batches and retain the same sample manifest and median.
- **Invalid coordinates, repeated sample or gene/midpoint identifiers, a chromosome-size mismatch, a corrupt required block or an occupied output path** produce exit 2. Correct the reported input or choose a new writable output location. Output publication requires a local filesystem supporting hard links.

Restore the four reusable inputs by pinned GCS generation and verify their SHA-256 hashes. The qualification script compares the packaged JAR with pyBigWig 0.3.23 and the original LaDDR coverage routine on the selected tracks. [Reference generations and recovery](literature/pybigwig-studies/REFERENCE-GCS.json) · [Qualification script](../tools/literature/pybigwig_studies/qualify.py)
