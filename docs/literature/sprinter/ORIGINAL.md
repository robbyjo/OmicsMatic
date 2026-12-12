# Original SPRINTER workflow

For eligible academic, noncommercial work, `sprinter run-original` runs SPRINTER on per-cell read counts. It estimates cell-cycle phase, assigns cells to copy-number clones and infers corrected single-cell and consensus clonal copy numbers. It also estimates replication timing when the data contain an eligible aneuploid clone with S-phase cells. [P079 paper](https://doi.org/10.1038/s41588-024-01989-z) · [Upstream documentation](https://github.com/zaccaria-lab/SPRINTER/tree/v1.0.0)

Supply your own private installation. The authors restrict use to personal academic noncommercial research and exclude research supported by commercial organizations. Consult their terms before obtaining the runtime. Where permitted, install the authors’ Bioconda package in its own Python environment. The distribution reports Python package version 1.0. OmicsMatic targets the packaged Git tag **v1.0.0** at commit `f75e87db86726176ca5ad00d5ed6d55ea3cbeddf`. It checks all 22 installed source and reference files against the published Git blob IDs and calls the registered console entry point. [License](https://github.com/zaccaria-lab/SPRINTER/blob/v1.0.0/LICENSE.txt) · [Tagged source](https://github.com/zaccaria-lab/SPRINTER/tree/f75e87db86726176ca5ad00d5ed6d55ea3cbeddf) · [Bioconda recipe](https://bioconda.github.io/recipes/sprinter/README.html)

```sh
java -jar omicsmatic.jar sprinter run-original \
  --python /path/to/sprinter-env/bin/python \
  --input gt_tetraploid.tsv.gz --out tetraploid-run \
  --jobs 8 --seed 42 --minreads 100000 --rtreads 200 --cnreads 1000 --minnumcells 15
```

Use the public diploid or tetraploid counts for the published demonstration. Supply `--reference /path/to/hg19.fa` with its `.fai` and installed bedtools for explicit FASTA-derived GC content. The command otherwise uses the packaged hg19 GC table. The reference option and other supplied scientific files are hashed in the manifest. Headerless counts require the order `CHR START END CELL NORM_COUNT COUNT RAW_RDR` with tab delimiters. Named columns can be reordered and accompanied by extra fields, as in the authors’ demo inputs. CHR, START and END must match the autosomal bins in the original timing resource. [Authors’ CLI demo](https://github.com/zaccaria-lab/SPRINTER/blob/v1.0.0/demos/run_sprinter/demo_run_sprinter.sh) · [Public input files](https://zenodo.org/records/14060548)

Use `--fixclones cells-and-clones.tsv` to supply existing CELL and CLONE labels, `--fixploidyref` for a reference ploidy, and `--minreads` or `--subsample` for cell selection. SPRINTER v1.0.0 does not expose per-cell fixed copy numbers or per-cell fixed ploidy as executable options. The adapter forwards scientific settings using the release's original argument names and places development options after its `dev` subcommand. The OmicsMatic CLI accepts `true` or `false` for original flags. Supplying `--fastsphase true` or `--fastcns true` passes upstream's flag that **turns off** the corresponding fast mode. The default uses one worker. Set `--jobs` for the resources available. Seeded parallel runs can vary, so retain the seed, job count and dependency profile with results. [Clone selection](https://github.com/zaccaria-lab/SPRINTER/blob/v1.0.0/doc/rec_selclones.md) · [Release CLI](https://github.com/zaccaria-lab/SPRINTER/blob/v1.0.0/sprinter/bin/sprinter.py)

| Product | Interpretation |
| --- | --- |
| `sprinter.output.tsv.gz` | Per-cell predictions, test statistics, probabilities and ploidy. Low-coverage excluded cells can appear with empty fields. |
| `cn_all_corrected.tsv.gz` | Per-cell genomic intervals, corrected copy numbers and clone information. |
| `cn_clones.tsv.gz` | Consensus copy number by genomic interval and clone. |
| `rtinferred_sample.tsv.gz` and `rtinferred_clones.tsv.gz` | Conditional replication-timing estimates. Original SPRINTER omits both when no eligible clone has S-phase cells. |
| `original.log`, `runtime.json` and `manifest.yaml` | Upstream diagnostics, exact runtime versions and provenance, effective arguments, cell and row counts, and checksums. |

**SKIP3 — missing prerequisites.** Read `WARNINGS.md`. Restore the required count file, optional input or reference index, or point `--python` to an eligible environment containing the specified release and dependencies. You can also set `SPRINTER_PYTHON` or supply its installed console script with `--executable`.

**FAIL2 — unsuccessful analysis.** Read `WARNINGS.md` and `original.log` when available. Check the count schema, genome and reference, the original Python exception, available RAM, worker count and timeout. Retry in a fresh output directory. A successful analysis can still carry a warning when SPRINTER omits replication-timing estimates. Inspect the original log before interpreting those estimates.

The distinct early `v1.0` Git tag lacks the packaged console interface and differs in defaults and flags. The manuscript reports SPRINTER v1.0. Record the comparison dataset, options, dependency versions and observed agreement when comparing the public release with the deposited study predictions. [Study deposits](https://zenodo.org/records/13754279) · [Earlier tag](https://github.com/zaccaria-lab/SPRINTER/tree/v1.0)

After a successful run, the following command compares phase calls, finite numeric measurements and clone co-assignment against the same population in the public deposit. It joins cells by identifier and copy-number calls by exact cell, chromosome and interval. Co-assignment compares pairs and therefore accommodates renumbered clone labels. The optional `--released-cn` comparison uses a temporary disk index. Differences can reflect cohort size, selected cells, runtime options and version.

```sh
python tools/literature/sprinter_original_compare.py \
  --run tetraploid-run \
  --released-cells /path/to/GT/tetraploid_sprinter_inf.tsv.gz \
  --released-cn /path/to/GT/tetraploid_sprinter_cns_agg.tsv.gz --scratch /private/scratch
```
