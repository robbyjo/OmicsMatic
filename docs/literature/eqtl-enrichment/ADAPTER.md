# Original eQTLEnrichment benchmark

The `eqtl-enrichment original` command measures how often published human annotation intervals overlap fine-mapped eQTLs and how often the annotation's target gene agrees with the eGene. It runs the statistical rules of the authors' v1.0 Snakemake pipeline. The eQTL, annotation scores, common-variant background and tissue matches are supplied as inputs. P153 used eQTL Catalogue release 7 to benchmark 19 biosamples against predictions in 32 matching cell types. [Original P153 study](https://doi.org/10.1038/s41588-026-02695-8) · [Published workflow](https://doi.org/10.5281/zenodo.18320671) · [Native methods](NATIVE.md)

```sh
java -jar omicsmatic.jar eqtl-enrichment original \
  --eqtl eqtl-v7.tsv.gz --background common-snps.bed \
  --methods methods.tsv --predictions samples.tsv \
  --source /opt/eQTLEnrichment-v1.0 --bin-dir /opt/eqtl-runtime/bin \
  --pip 0.5 --pvalue 0.05 --distances-kb 10,100,250,1000 \
  --steps 50 --cores 2 --out analysis
```

## Inputs

Use one genome assembly and chromosome naming convention across all files. The default partition, chromosome sizes and promoter intervals are GRCh38 resources from the source release. `--chrom-sizes`, `--partition` and `--tss` each accept an alternate matching reference. For the original shell steps, keep these references and the background as plain text.

| Input | Format and use |
| --- | --- |
| `--eqtl` | Gzip-compressed tab-separated table with named columns `chr,start,end,varID_hg38,gene_hgnc,tissue,pip`. Coordinates and gene symbols must match the annotations. The original code includes PIP values equal to the cutoff. |
| `--background` | Uncompressed, headerless BED4 of common variants with chromosome, start, end and variant ID. Original enrichment uses this population to calculate expected overlap. |
| Scored annotations | Plain or gzipped TSV with `chr,start,end,TargetGene` and the method's numeric score column. The input can have additional columns. |
| `--methods` | One row per method. Supply the original columns `method,boolean,inverse_predictor,threshold,score_col`. Flags use `TRUE` or `FALSE`. A true inverse flag makes lower scores stronger. |
| `--predictions` | Source-style wide TSV. The `biosample` column names each annotation sample. `GTExTissue` contains a comma-separated list of matching eQTL tissues. Each method column contains its annotation-file path, resolved relative to this TSV. A blank method cell indicates unavailable annotations for that sample. |
| `--tss` | Original BED6 human promoter reference, with gene symbol in column four. The workflow uses this table for the eligible gene universe and variant–TSS distances. |
| `--partition` | Headerless BED with the source partition name in column four. The source retains its distal noncoding classes `ABC`, `AllPeaks`, `Other` and `OtherIntron`. |

Use simple file-safe identifiers for method, biosample, tissue and score-column names. The adapter stages input files under controlled paths before invoking the original scripts. Here is a minimal pair of tab-separated configuration files.

```tsv
method	boolean	inverse_predictor	threshold	score_col
scE2G_multiome	FALSE	FALSE	0.177	E2G.Score.qnorm
```

```tsv
biosample	GTExTissue	scE2G_multiome
GM12878	LCL	gm12878-published.tsv.gz
```

## Outputs and interpretation

Under `original/results/<method>/`, the source writes enrichment tables for each distance interval and the pooled 0–30,000 kb range, recall by distance, and both metrics across score thresholds. `enrichmentRecallTables/` contains a table per matched tissue and biosample plus `AllMatches.tsv`. The output directory also contains the resolved configuration, version and input hashes, per-table rows and SHA-256 digests. The original source supplies enrichment intervals, Bonferroni-adjusted hypergeometric probabilities, total recall, correct-gene recall and the fraction linked correctly among overlapping eQTL–gene pairs.

The enrichment denominators count variants. Recall uses variant–gene pairs in the relevant tissue, so a single variant can contribute multiple pairs. The original R scripts retain their handling of thresholds, sparse matches and nonfinite values. A zero denominator can yield an empty value, NA, NaN or infinity. Inspect denominators for each affected row before using an estimate. [Statistical scripts at the release tag](https://github.com/EngreitzLab/eQTLEnrichment/tree/v1.0/workflow/scripts/enrichment_recall)

## Installation and recovery

Install the MIT-licensed original source at release v1.0, commit `b04a2a1aaf4c5a2a811347289981e217579d239b`. The driver verifies 21 original code and environment files against that commit. Original execution requires Linux, a POSIX shell, Snakemake 7, bedtools, csvtk, Rscript, gzip and the R packages listed in the upstream environment. Supply `--source`, `--snakemake`, `--bin-dir`, `--r-library` or `--python` when a dependency is installed outside the default paths. The default source and binaries live under `~/.local/opt/omicsmatic/eqtl-enrichment/1.0/`. `--timeout-seconds` defaults to 86,400. [Installation environment](https://github.com/EngreitzLab/eQTLEnrichment/blob/v1.0/workflow/envs/eQTLEnv.yml)

**Read stderr and `WARNINGS.md` before interpreting results.** SKIP3 identifies an absent file, unavailable runtime or incompatible source release. Restore the file or select the required package and executable versions. FAIL2 identifies malformed inputs, an original rule failure or incomplete scientific products. Check the rule named in `runtime.log`, chromosome names, tissue matches, gene symbols and eligible intervals. Each rerun requires a fresh output directory. The manifest and `analysis-status.json` record the outcome.

## P153 GM12878 and lymphoblastoid eQTLs

Using chromosome 22, the reanalysis retained 307,995 published GM12878 annotation rows and 2,843 release-7 eQTL–gene records across tissues, including 118 labelled LCL rows before the original filters. At the authors' normalized-score threshold of 0.177, 18 of 76 eligible LCL eQTL variants and 3,141 of 62,222 eligible common SNPs overlapped annotations. The resulting enrichment was 4.69 (95% CI 3.13–7.03). Fourteen of 76 eQTL–gene pairs linked to the correct gene, giving a linking recall of 0.184. The chromosome-wide run used a public 1000 Genomes European background. The authors' deposited genome-wide LCL enrichment was 7.01, using their original genome-wide background. [Published GM12878 annotation scores](https://data.broadinstitute.org/scE2Gpredictions/GM12878/scE2G/pairs.E2G.scE2G_multiome.res.tsv.gz) · [Regional and genome-wide values](ADAPTER-LCL.json)

All ten packaged statistical tables matched the independently launched original workflow after decompression. These contained 12,720 rows, 102,929 finite numerical values and 32,208 labels. The source produced 6,472 empty or nonfinite numerical entries across eight tables, principally in sparse tissue and distance strata. The CLI surfaced those entries in its warning report. [Numerical comparison](ADAPTER-LCL.json) · [Runtime and input diagnostics](ADAPTER-DIAGNOSTICS.json)

The full source annotation table contains 9,825,390 rows. Its reference record includes an exact Cloud Storage generation, SHA-256 and restoration command. The regional files and statistical outputs were read back from private scientific storage. [Reference restoration](ADAPTER-REFERENCES.json) · [Private readback totals](ADAPTER-LCL-RETENTION.json)
