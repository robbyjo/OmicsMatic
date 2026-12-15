# ShortRead sequencing quality assessment

Use `shortread qa` for a whole-file summary of one sample. Use `shortread original` to generate Bioconductor ShortRead’s QA object and HTML report. Each invocation takes one plain or gzip-compressed FASTQ and a new output directory.

```sh
java -jar omicsmatic.jar shortread qa --input sample.fastq.gz --out sample-qc
java -jar omicsmatic.jar shortread original --input sample.fastq.gz --mode full --out sample-report
```

## Reading the outputs

Start with `read-counts.tsv` for the total number of reads. `base-calls.tsv` counts A, C, G and T and groups other calls under N. The per-cycle tables retain individual symbols. `base-quality.tsv` uses the original quality characters. The remaining tables describe per-read quality density, sequence multiplicity, the most frequent sequences and the available alignment, tile and adapter fields. The default FASTQ-only workflow reports unavailable measurements as `NA` or empty tables. A zero in a count table represents an observed absence.

The Java command writes component tables in the output directory. It examines the first 10,000 reads for ShortRead’s quality encoding heuristic. For known encodings use `--quality-type phred` (offset 33) or `--quality-type solexa` (offset 64). `--sample-name` changes the lane label. Large libraries use temporary SQLite storage in the output filesystem to calculate sequence frequencies.

The R command writes component tables, `qa.rds`, `runtime.json` and `report/index.html` under `results/`. Open the HTML with its accompanying stylesheet and image directory in place. The default R command samples up to one million reads. In sampled mode `read-counts.tsv` still gives the **whole-file total**, while base, quality and sequence summaries describe the analyzed sample. `runtime.json` records both denominators and the installed package versions. Full mode requires enough memory to load the library into R.

```sh
java -jar omicsmatic.jar shortread original --input sample.fastq.gz --mode sampled --sample-size 100000 --seed 42 --out sample-subset
```

## Single-end kallisto results

When the same single-end library has already been quantified with kallisto, add `--kallisto-run-info path/to/run_info.json` to either command. The additional `sample-summary.tsv` gives sequenced reads, pseudoaligned reads and their fraction on a 0–1 scale. OmicsMatic checks the recorded single-end call, equal total counts and the range of the numerator. Confirm the run and FASTQ refer to the same sample. Two unrelated libraries can have the same number of reads. Paired-end kallisto runs count fragments. [kallisto 0.44.0 release notes](https://pachterlab.github.io/kallisto/releases/2018/01/29/v0.44.0)

## Runtime and recovery

The Java operation runs from the OmicsMatic package. For the original operation install R, Bioconductor ShortRead, BiocParallel and jsonlite into an accessible R library. Select an executable with `--rscript` or a package library with `--r-library`. `--timeout-seconds` limits the R process. [Bioconductor ShortRead](https://bioconductor.org/packages/ShortRead/)

**Exit 3 means the analysis was skipped.** Restore the missing input, install the named package or select the correct R executable. **Exit 2 means the analysis failed.** Check `WARNINGS.md` in the new output directory and `original.log` for an R process. Correct the indicated cause and rerun into a fresh directory. Completed runs can also include warnings, including a sampled denominator.

## Paper context

P134 used ShortRead to assess sequencing quality per sample in PLATE-seq of human PANC-1 and AsPC-1 cells. Its supplementary methods describe total reads, aligned reads and alignment proportion, with kallisto 0.44.0 for pseudoalignment. The publication gives no ShortRead release, sampling settings, exact function call or acceptance threshold. [Nature Genetics paper and supplement](https://www.nature.com/articles/s41588-026-02714-8) · [GEO series GSE252002](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252002)

## Verified study data

OmicsMatic was compared with Bioconductor ShortRead 1.70.0 on two complete DMSO control libraries. AsPC-1 SRR27346316 contained 3,609,756 reads and PANC-1 SRR27346303 contained 4,516,486. Across the 24 full-file tables, counts, labels, ordering and missing values agreed. The largest absolute difference in read-quality density was 6.37 × 10⁻¹³. The original adapter also reproduced an independent 1,000-read sample with seed 42. The authors’ per-sample kallisto summaries were unavailable, so their historical mapping rates remain unknown. [AsPC-1 library](https://www.ebi.ac.uk/ena/browser/view/SRR27346316) · [PANC-1 library](https://www.ebi.ac.uk/ena/browser/view/SRR27346303)
