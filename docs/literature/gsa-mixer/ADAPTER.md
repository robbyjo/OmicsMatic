# GSA-MiXeR 2.1.1 original workflow

OmicsMatic runs the tagged GSA-MiXeR engine for partitioned heritability and competitive gene-set enrichment. P131 applied it to disease–MDD factors and univariate MDD, with MAGMA v1.10 as an independent significance filter. Genetic architecture and cross-trait overlap from MiXeR 1.3 have their own `mixer` command. [P131 methods](https://www.nature.com/articles/s41588-026-02735-3) · [Factor analysis scripts](https://github.com/damian-wo/MDD-pleio/tree/a288c76fa24fb17bedbdf4ff148d735bc5e2a9c8/GSA/Factors) · [Original release](https://github.com/precimed/gsa-mixer/tree/ab28c098d5394b1c95c0f3494915da4e825e0d3e)

## Install and restore inputs

Use the original 2.1.1 Python installation and its compiled `libbgmg` on a compatible system. The default runtime directory is `~/.local/opt/omicsmatic/gsa-mixer/2.1.1`, containing `bin/python`, `precimed/mixer.py`, and `lib/libbgmg.so`. Set `--runtime-dir` to relocate the layout, or use `--python`, `--mixer-py` and `--lib` individually. The adapter verifies the original Python files and records the native-library SHA-256. The tested Linux release library has SHA-256 `e53719b3ef26ea82f5a65a19a4545002d806a362f16f3b3b71986caba09411b3`. The separate MAGMA step requires an existing, authorized MAGMA 1.10 executable selected with `--magma` or placed at `bin/magma` in the runtime directory. [Tagged installation instructions](https://github.com/precimed/gsa-mixer/tree/v2.1.1#installing-docker-or-singularity-on-your-local-machine)

For each chromosome, supply a matching BIM, packed LD reference and LDSC-style functional annotation in the same SNP order. Use GWAS summary statistics with aligned A1/A2, N and Z, a variant identifier and a numeric CHR field. The released tutorial and P131 use tab-delimited summary statistics. GO files are tab-delimited and use GO, GENE, CHR, FROM and TO. The fitting annotation defines genes, while the test annotation defines gene memberships and optional leave-one-gene-out groups. Supply authorized membership files for any restricted sets such as DrugBank ATC. [Release reference files](https://github.com/precimed/gsa-mixer/tree/v2.1.1#perform-gsa-mixer-and-magma-analyses)

## Fit and test gene sets

Each command below follows `java -jar omicsmatic-0.4.1.jar`. Use a new output directory for each stage. `@` expands to the selected chromosome. `--chr2use` defaults to autosomes 1–22; examples include `21`, `21-22` and `1-5,9`. `split` reads a complete summary file and writes one actual gzip file per chromosome.

```text
gsa-mixer split --trait1-file factor.tsv.gz --out split

gsa-mixer prepare-ld --bim-file 1000G.EUR.QC.@.bim --ld-file 1000G.EUR.QC.@.ld --exclude-ranges [] --out packed

gsa-mixer baseline --trait1-file split/original/trait.chr@.sumstats.gz --bim-file 1000G.EUR.QC.@.bim --loadlib-file packed/original/reference.chr@.bin --annot-file baseline_v2.2_1000G.EUR.QC.@.annot.gz --go-file gsa-mixer-baseline-annot_10mar2023.csv --seed 1000 --exclude-ranges MHC --hardprune-r2 0.6 --threads 8 --out baseline

gsa-mixer full --trait1-file split/original/trait.chr@.sumstats.gz --bim-file 1000G.EUR.QC.@.bim --loadlib-file packed/original/reference.chr@.bin --annot-file baseline_v2.2_1000G.EUR.QC.@.annot.gz --go-file gsa-mixer-gene-annot_10mar2023.csv --go-file-test gsa-mixer-hybridLOO-annot_10mar2023.csv --load-params-file baseline/original/model.json --seed 1000 --exclude-ranges MHC --hardprune-r2 0.6 --threads 8 --out full
```

Skip `prepare-ld` when suitable, already packed `.bin` files exist. The operation uses original `plsa --savelib-file --use-complete-tag-indices`. It requires LD data already generated in the engine’s native format. For a new panel, the release documents the earlier `mixer.py ld` stage. `baseline` and `full` invoke `plsa --gsa-base` and `plsa --gsa-full` with complete tag indices. Keep `baseline/original/model.snps.csv` adjacent to `model.json` and use the same chromosome order, SNP order and LD panel in both fits. The baseline SNP table is indexed by reference order within each chromosome and has no rsID field. [Original getting-started workflow](https://github.com/precimed/gsa-mixer/tree/v2.1.1#getting-started-example)

P131 used seed 1000, excluded the MHC, set hard-pruning r² to 0.6 and used eight threads. These options are explicit in the examples. Omit `--adam-epoch` and `--adam-step` to use the original full optimizer schedule. The release's small tutorial uses `--adam-epoch 3,3 --adam-step 0.064,0.032`, `--chr2use 21-22`, `--seed 123`, a single pruning-list file with `--extract` (the original engine treats `@` literally in that filename), and `--exclude-ranges chr21:20-21MB,chr22:19100-19900KB`. Shortened schedules and chromosome-limited estimates are recorded in the warning report. The full model accepts `--se-samples` for original uncertainty draws (default 100) and `--annot-file-test` for a further functional-annotation enrichment table. Both fits support `--go-extend-bp`, `--go-all-genes-label` (default `coding_genes`), and `--make-snps-file true` to request additional original per-SNP diagnostics. [P131 baseline script](https://github.com/damian-wo/MDD-pleio/blob/a288c76fa24fb17bedbdf4ff148d735bc5e2a9c8/GSA/Factors/3_GSA_MiXeR_baseline.R) · [P131 GO script](https://github.com/damian-wo/MDD-pleio/blob/a288c76fa24fb17bedbdf4ff148d735bc5e2a9c8/GSA/Factors/4a_GSA_MiXeR_GO.pbs)

## MAGMA comparison

```text
gsa-mixer magma --magma /path/to/magma --trait1-file factor-clean.tsv.gz --bfile 1000G.EUR.QC.merged --gene-loc magma-gene-annot_10mar2023.csv --set-annot magma-geneset-annot_10mar2023.csv --out magma
```

This runs the original MAGMA `--annotate window=10`, gene analysis using `--pval` and a merged PLINK BED/BIM/FAM reference, and competitive analysis using `--gene-results` and `--set-annot`. The default SNP/P/N headers follow the P131 script. Use `--snp-column RSID` for the original GSA-MiXeR example's RSID/P/N file, or override `--snp-column`, `--p-column`, and `--n-column` to match your own inputs. Set `--window-kb` for a different symmetric annotation window. The adapter temporarily unpacks compressed summaries for MAGMA and removes the unpacked copy when the command exits. Preserve the original FULL_NAME field when joining long gene-set names.

## Outputs and warnings

| Operation | Original products under `original/` | `results.tsv` |
| --- | --- | --- |
| `split` | `trait.chr@.sumstats.gz` | Chromosome, row count and file |
| `prepare-ld` | `reference.chr@.bin` | Reference SNP count, size and SHA-256 |
| `baseline` | `model.json`, `model.snps.csv`, `model.done`, source log | Reference and tag counts, weight total, total heterozygosity and sample-size summary |
| `full` | `model.json`, `model.go_test_enrich.csv`, `model.done`, source log, and outputs from enabled optional flags | Complete original tab-delimited enrichment table |
| `magma` | `magma.step1.genes.annot`, `magma.step2.genes.raw`, `magma.step2.genes.out`, `magma.gsa.out`, source logs | MAGMA competitive results as TSV |

The original full model reports h², baseline h², fold enrichment, their available standard errors and the AIC difference. Some reference and zero-coverage rows can lack values. The adapter retains these fields and reports how many were undefined. The P131 exploratory rule uses AIC > 0 and enrichment > 1. For its additional conservative filter, use the independent MAGMA P values and the complete hypothesis-family size for the Bonferroni denominator. Native `partition`, `report` and `select` support the downstream analyses. [Native methods](NATIVE.md) · [Original result calculations](https://github.com/precimed/gsa-mixer/blob/ab28c098d5394b1c95c0f3494915da4e825e0d3e/precimed/mixer/cli.py)

**SKIP3.** Missing input, missing or incompatible runtime, and unavailable dependencies are reported to stderr and in `WARNINGS.md`. Restore the named release or reference file, or select the correct installation with `--runtime-dir`, `--python`, `--lib`, or `--magma`. Environments that prohibit the needed installation can retain the skipped record and continue other analyses.

**FAIL2.** Inspect the stage log and the stated input or schema problem. Check the input columns, chromosome overlap, reference order, and that the baseline JSON remains paired with its per-SNP table. Partial files from a failed original stage are retained in `diagnostic-original/`. Re-run into a new `--out`. `--timeout-seconds` applies per subprocess and defaults to 86,400. Successful runs with upstream numerical or coverage warnings return exit 0 with `completed-with-warnings` in `analysis-status.json`. Inspect the affected rows, model options and source log before interpreting them.

## What the packaged command reproduced

All 34,958 original tutorial summary rows and their fields matched the direct Python split after decompression. Six missing or incompatible prerequisite cases exited 3. Six invalid analyses exited 2. Reusing a successful output directory preserved its contents. [Packaged diagnostics](ADAPTER-DIAGNOSTICS.json)

For an independent P131 comparison, four public factor GWAS were tested against 503 European reference participants on chromosomes 21 and 22. Six Gene Ontology terms were selected in advance. Three had at least two regional members, with 41 genes for neuron projection, 33 for somatodendritic compartment and two for triglyceride metabolism. The remaining three had one or zero members and were skipped. The background comprised 635 regional coding genes, of which 624–631 were tested per factor. The released HapMap3 panel and open GOA memberships define this regional comparison.

The packaged and directly launched MAGMA 1.10 runs produced byte-identical gene annotations, raw gene statistics, gene tables and competitive-set tables for all four factors. Across 2,516 gene tests and 12 set tests, the smallest set P value was 0.084927, for triglyceride metabolism in the cardiovascular–MDD factor. No set crossed the three-test regional Bonferroni threshold. Accessible inputs, per-factor counts and all P values are identified in the study record. [Scientific comparison](STUDY-MAGMA.json) · [Private restoration receipts](STUDY-MAGMA-RETENTION.json)
