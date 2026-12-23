# rtracklayer and GenomicAlignments

For GTF input use [native range import and gene-name joins](literature/gtf-import.md). These two commands run without an R installation.

OmicsMatic can import BigWig signal with the original rtracklayer package, convert genomic coordinates with its `liftOver` function, and calculate the polymerase pausing index from the T-cell study. The facial-development atlas used rtracklayer for coordinate conversion to hg38. [T-cell study](https://doi.org/10.1038/s41586-024-08314-y) · [Facial-development atlas](https://doi.org/10.1038/s41588-026-02748-y)

## Install the R packages

On the authorized Linux host, `$HOME/.local/opt/omicsmatic/rtracklayer/1.62.0/bin/Rscript` provides the T-cell paper’s rtracklayer 1.62.0 and GenomicAlignments 1.38.2. The host’s `/usr/bin/Rscript` provides rtracklayer 1.72.0 for coordinate conversion. The atlas did not report an edition. The user-specified Rscript, package versions, input checksums and diagnostic log are recorded with each successful analysis.

To install the historical combination on another permitted Linux host, create an isolated environment with R 4.3 and the Bioconductor 3.18 build of rtracklayer. The Bioconda environment may supply GenomicAlignments 1.38.0. For the pausing calculation install the 1.38.2 source release in a private library using that same R installation. Use the actual prefix and library locations below. [Bioconductor rtracklayer](https://bioconductor.org/packages/3.18/bioc/html/rtracklayer.html) · [GenomicAlignments 1.38.2 source](https://bioconductor.org/packages/3.18/bioc/src/contrib/GenomicAlignments_1.38.2.tar.gz)

~~~sh
prefix="$HOME/.local/opt/omicsmatic/rtracklayer/1.62.0"
micromamba create -y -p "$prefix" --strict-channel-priority -c conda-forge -c bioconda \
  'r-base=4.3' 'bioconductor-rtracklayer=1.62.0'
mkdir -p "$prefix/lib/R/site-library"
curl -fLO https://bioconductor.org/packages/3.18/bioc/src/contrib/GenomicAlignments_1.38.2.tar.gz
PATH="$prefix/bin:$PATH" "$prefix/bin/R" CMD INSTALL -l "$prefix/lib/R/site-library" GenomicAlignments_1.38.2.tar.gz
~~~

## Import BigWig signal

~~~sh
java -jar omicsmatic.jar rtracklayer --method import --bigwig donor.bigWig \
  --regions loci.tsv --rscript "$prefix/bin/Rscript" --edition 1.62.0 --out donor-loci
~~~

Use tab-separated columns `id chrom start end strand`, with one-based inclusive coordinates and strand `+`, `-` or `*`. Omit `--regions` to import the entire track. With regions, the command queries their union. The output `results/signal.tsv` contains the genomic intervals and scores returned by the package. Uncovered spans have no record. An empty region selection produces a header-only table and a warning. Whole-track import requires enough RAM for the R ranges and sufficient disk for the text output.

## Calculate the T-cell study’s pausing index

~~~sh
java -jar omicsmatic.jar rtracklayer --method pausing --bigwig donor.bigWig \
  --genes geometry.tsv --rscript "$prefix/bin/Rscript" --edition 1.62.0 \
  --r-library "$prefix/lib/R/site-library" --out donor-pausing
~~~

Supply one row per feature with columns `id chrom strand tss_start tss_end body_start body_end`. Coordinates use the same one-based inclusive convention. Use the study’s GENCODE v43/APRIS preparation and overlap filtering when reproducing its geometry. The authors defined the TSS window as ±200 bases, so its inclusive width is 401. The two calls to GenomicAlignments `summarizeOverlaps(mode="IntersectionNotEmpty")` operate on TSS and body features separately and count imported signal intervals. Each assigned interval contributes one count regardless of its BigWig score. Java applies the released function’s formula.

```text
((tss_count + 1) / tss_width) / ((body_count + 1) / body_width)
```

Read the counts, widths and index together in `results/pausing.tsv`. When both counts are zero, the index equals `body_width / tss_width`. The source code subsequently uses additional filters, donor averaging and comparisons. [Authors’ figure scripts and data](https://zenodo.org/records/13924126)

## Convert genome coordinates

~~~sh
java -jar omicsmatic.jar rtracklayer --method liftover --chain hg19ToHg38.over.chain.gz \
  --regions loci.tsv --rscript /usr/bin/Rscript --edition 1.72.0 --out lifted-loci
java -jar omicsmatic.jar rtracklayer --method atlas-snps --chain hg19ToHg38.over.chain.gz \
  --snps facial-snps.tsv --rscript /usr/bin/Rscript --edition 1.72.0 --out lifted-snps
~~~

`liftover` accepts the same range table as `import`. Choose the chain for the intended source and destination builds. Plain and gzip-compressed chains are supported. `queries.tsv` retains input order and the number of mappings per query. `mappings.tsv` retains the coordinates, strand and input row number for every mapped interval, including split mappings.

`atlas-snps` accepts a TSV with `RS CHR POS` and any additional study fields. Match chromosome names explicitly to the chain, such as `chr1`, and supply one-based SNP positions. The atlas notebook’s raw-SNP branch keeps only one-result intervals before joining back to all input records by rsID. Its left join can expand repeated rsIDs or share coordinates between rows with the same ID. Inspect the row-indexed tables to see those cases. The package leaves unmatched chromosome names such as `chr23` unconverted. [Original atlas notebook](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/plots/lifting_over_white_SNPs.ipynb)

## Warnings and required actions

- **Exit 3** means the required R runtime, package or edition is unavailable. Install the named packages in a permitted environment or point `--rscript` and `--r-library` to an existing installation. Skip the affected analysis if installation is unavailable.
- **Exit 2** means the data or execution failed validation. Check the coordinate convention, chromosome names, column schema, chain direction and available resources. See `WARNINGS.md` and `external.log`. Retry with a fresh output directory.
- **Successful runs can contain zero counts, zero mapped intervals or one-to-many mappings.** Review `WARNINGS.md` and the tables before interpreting a missing feature or an extreme pausing index.

[Comparison results](literature/rtracklayer/QUALIFICATION.json) · [Public input checksums and restore commands](literature/rtracklayer/REFERENCE-GCS.json) · [Reproduction instructions](literature/rtracklayer/reproduce.md)
