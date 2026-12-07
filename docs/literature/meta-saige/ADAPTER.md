# Running the publication release of Meta-SAIGE

`meta-saige run` performs the authors’ rare-variant gene tests on one or more cohorts. Supply the SAIGE single-variant summaries and corresponding SAIGE-GENE+ marker information and sparse per-gene LD matrices. The release combines cohort evidence across masks of functional annotation and allele frequency, with support for binary and continuous traits and ancestry-specific collapsing. [Publication release](https://doi.org/10.5281/zenodo.17292443) · [Original method](https://doi.org/10.1038/s41588-025-02403-y)

## Run a gene or chromosome

```sh
java -jar omicsmatic.jar meta-saige run \
  --cohorts cohorts.tsv --chr 7 --trait binary \
  --groupfile UKBexomeOQFE_chr7.gene.anno.hg38_PlinkMatch_v2.txt \
  --annotations lof,missense_lof --maf 0.01,0.001 --genes GCK \
  --source /path/to/META_SAIGE/R/MetaSAIGE.R --r-library /path/to/r-library \
  --out gck-t2d
```

The cohort file is tab-separated. Relative filenames and prefixes resolve against its parent directory. Keep cohorts in the same order across all inputs. An optional fourth column, `ancestry`, takes one positive integer per cohort. Cohorts with the same code share an ancestry group.

```text
gwas	marker_info	ld_prefix
cohort1/t2d.chr7.tsv	cohort1/chr7.marker_info.txt	cohort1/chr7_
cohort2/t2d.chr7.tsv	cohort2/chr7.marker_info.txt	cohort2/chr7_
```

The last field is a filename prefix. For example, the first row locates `cohort1/chr7_GCK.txt`. A prefix ending with a directory separator locates `GENE.txt` within that directory. The release also supports a single cohort. Omitting `--genes` analyzes the genes in the union of the marker tables. A comma-separated list selects individual genes.

The original `--collapse-mac` cutoff defaults to 10, `--pval-cutoff` to 0.01, and `--gc-cutoff` to 0.05. The groupfile uses the SAIGE-GENE+ alternating variant/annotation lines. Supply its annotation and MAF lists together. The release combines annotation categories in a mask with underscores. For example, `missense_lof` selects both categories. Each MAF value combines with each annotation mask. The historical no-groupfile mode is exposed and its actual outputs undergo the same mask checks. [Tagged driver and function](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/R/MetaSAIGE.R) · [Author examples](https://github.com/leelabsg/META_SAIGE/tree/83700615c97d1b0eb2603378af64b9a37c2e2465/extdata)

## Runtime and outputs

The default original source is `~/.local/opt/omicsmatic/meta-saige/1.0/R/MetaSAIGE.R`. Override it with `--source` or `META_SAIGE_SOURCE`. The adapter checks the full SHA-256 against the publication tag. `--rscript` selects the R executable. The default package search adds the deployed `~/.local/opt/omicsmatic/meta-saige/1.0/r-library` when available. Use `--r-library` for a separate private library. The published container specifies the authors’ SKAT fork. Standard CRAN SKAT 2.2.5 lacks the required hybrid test. The adapter checks for that function at startup. See the runtime record for exact source and dependency pins. [Publication Dockerfile](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/Dockerfile) · [Original runtime and validation](ORIGINAL.md)

`results.tsv` is byte-identical to the original output when every requested mask and combined row is reportable. Each mask row must contain a finite probability in [0, 1], positive MAC and variant count, and an ultra-rare count within the total variant count. The combined probability is the value emitted by upstream. Meta-SAIGE combines intermediate test probabilities internally and can adjust the displayed individual mask probabilities separately. `mask-coverage.tsv` lists the expected and reportable mask counts for every requested gene. `ld-inputs.tsv` identifies the matrix used for each cohort/gene combination, its byte checksum and its presence in that cohort’s marker table. `R-session.txt`, `runtime.log`, `analysis-status.json` and `manifest.yaml` record the runtime, options and file identities.

**Partial result warning.** The publication release catches some errors inside gene and mask tests, then writes a combined row even when every mask failed. In the published two-ancestry GCK example this produces a numerical value of 0.5. When a run has some valid masks, the adapter retains the entire untouched table as `upstream-results.tsv`. It writes valid mask rows and only fully supported combined rows to `results.tsv`. Check `WARNINGS.md`, `mask-coverage.tsv` and `runtime.log` before using a partial result. [Archived GCK outcome](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/extdata/test_output/test_ancestry_multi_ancestry_chr7_GCK.txt)

**Exit 3 — analysis skipped.** Restore the missing cohort file, LD directory, publication R source or required R package identified in `WARNINGS.md`. If the installed SKAT lacks `Met_SKAT_Get_Pvalue_Hybrid`, use the authors’ fork in a dedicated library and pass its directory with `--r-library`. Rerun with a fresh `--out`.

**Exit 2 — analysis failed.** Inspect `runtime.log` and `mask-coverage.tsv` when present. Check the indicated cohort alignment, marker names, mask definitions and source error. If the command exhausted its time limit, increase `--timeout-seconds`. Any original table retained after a failure is diagnostic. Use a new output directory to retry.
