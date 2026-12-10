# Genome assembly conversion with Bioconductor liftOver

P201 used **liftOver 1.26.0** to convert BLUEPRINT sQTL coordinates from hg19 to hg38 before comparing effect sizes. This Bioconductor workflow calls **rtracklayer**. P201 gives the workflow version and leaves its engine version unspecified. [P201 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568790/) · [Bioconductor workflow](https://bioconductor.org/packages/3.18/workflows/html/liftOver.html) · [Study comparisons](PAPERS.md)

## Map SNPs or intervals

Use a source-to-target UCSC chain and a tab-separated file with `id`, `chrom`, `start`, `end` and `strand` columns. Start and end are **one-based and inclusive**. For a SNP at position 100, set both coordinates to 100. Additional columns carry through to each mapped piece. Match chromosome names to the chain.

```sh
omicsmatic liftover-r ranges --input hg19-ranges.tsv \
  --chain hg19ToHg38.over.chain.gz --out converted

omicsmatic liftover-r ranges-original --input hg19-ranges.tsv \
  --chain hg19ToHg38.over.chain.gz --edition 1.62.0 --rscript /path/to/Rscript \
  --out converted-r
```

`ranges.tsv` lists the mapped pieces in source-engine order with their output coordinates and strand. `counts.tsv` has one row per input and records its number of mapped pieces. Use `input_row` to rejoin repeated identifiers. The default importer excludes sequence names containing an underscore. Use `--exclude none` to include them. [Native interval behavior](NATIVE.md) · [Original R installation and editions](ORIGINAL.md)

**Before joining QTL effects**, review inputs with zero or multiple hits and check the effect and reference alleles against the destination assembly. An effect allele carried as metadata still needs its own harmonization rule when a strand flips. The authors’ downstream script reads a prepared BLUEPRINT table and joins by gene and rsID. Their exact table and preprocessing decisions are unavailable from that script. [Author code](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/sQTL_mapping/mashR_sharing.R)

## Run the published GWAS Catalog workflow

```sh
omicsmatic liftover-r catalog-original --rscript /path/to/Rscript --out gwas-catalog-hg19
```

This command uses the workflow’s 24 April 2018 `data(cur)` snapshot and its bundled **hg38-to-hg19** chain. It reproduces the sequence-name conversion, range mapping, genome assignment and final `gwaswloc` object. To use a trusted GRCh38 GWAS Catalog object of your own, add `--catalog-rds fresh-gwaswloc.rds`. The complete metadata remain in `catalog-hg19.rds`. Row counts, mapped ranges, distinct lost SNP identifiers, a summary, versions and the original R log are separate outputs. [Release source](https://github.com/bioc/liftOver/tree/9f987c73a66c70c81185c9db1d12dd7dd54d1aed) · [Full vignette comparison](WORKFLOW-QUALIFICATION.json)

The bundled snapshot contains 65,795 records. The original vignette, the packaged workflow and the Java range converter agreed on all 65,757 mapped records. The 38 unmapped records represent 32 distinct lost identifiers. The packaged R object matched the vignette across all 37 metadata columns. [Verified results](WORKFLOW-QUALIFICATION.json)

For the historical example, install `r-base=4.3.3`, `bioconductor-rtracklayer=1.62.0`, `bioconductor-gwascat=2.34.0` and `bioconductor-homo.sapiens=1.3.1` in an isolated Linux environment using conda-forge and bioconda with strict channel priority. Install the published `liftOver_1.26.0.tar.gz` into that same R library using its `R CMD INSTALL`. The release archive SHA-256 is `c62150ea41127dbbe93df2b6ab0da9aad388198563ae523a1b048dcaeab3d4dd`. Select the environment’s absolute `Rscript` path. [Archived software and restoration instructions](ORIGINAL-REFERENCES.json)

Restore the exact Linux environment with `micromamba create -p ./liftover126 --file workflow-linux64.lock`, then install the archived workflow with `./liftover126/bin/R CMD INSTALL --library=./liftover126/lib/R/library liftOver_1.26.0.tar.gz`. The lock identifies each binary package by URL and MD5. The five Bioconductor annotation packages have separate generation-specific restore commands. [Linux lock](workflow-linux64.lock) · [Annotation package versions and restore commands](WORKFLOW-ENVIRONMENT.json)

GenomeInfoDb’s historical default UCSC hostname now fails TLS validation. The adapter uses UCSC’s current HTTPS mirror for the same chromosome table. To use another verified UCSC mirror, set `LIFTOVER_UCSC_GOLDENPATH` to its `goldenPath` directory. GenomeInfoDb also reads the GRCh38.p13 and GRCh38.p14 NCBI assembly reports. The original vignette produced 65,757 mapped records with these public inputs. [Chromosome tables, SHA-256 checksums and restore commands](WORKFLOW-COORDINATE-REFERENCES.json)

**If the analysis skips or fails**, read `WARNINGS.md`. Exit 3 (`SKIP3`) can identify an unavailable R interpreter, package or engine edition. Native `ranges` also skips if the chain is missing, and `catalog-original` skips if a requested trusted catalog RDS is missing. A missing range table returns exit 2 (`FAIL2`) in either range command. `ranges-original` also returns exit 2 for a missing chain. Restore the named file or runtime. For a data or execution error, check chromosome labels, coordinate bounds, source assembly and the original R log, then retry in a fresh directory.
