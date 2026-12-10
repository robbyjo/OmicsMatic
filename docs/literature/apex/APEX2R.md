# Apex2R all-but-one conditional summaries

`apex2r isolate-original` runs the original R helper on APEX cohort score and genotype-covariance stores. It holds out one selected signal at a time for each gene and estimates the association at every remaining candidate variant, conditional on the other selected signals. The authors of P212 used this operation for eGenes with at least two signals. They used marginal statistics for genes with only one signal. The publication gives no helper version or model setting. [Paper and deposited-output audit](PAPERS.md) · [Original MIT-licensed R code](https://github.com/lin-lab/apex/tree/c8ff6b38b202919c34df41bc94809e96fee857ff/src/R)

## Install and run

Use R with Rcpp, data.table, Matrix and R.utils, a working R C++ toolchain, and liblzma development headers and library. The source installer downloads the pinned R reader, conditional helper, C++ reader and MIT license. A run validates the three code hashes before R compiles the C++ reader. Source commit `c8ff6b38b202919c34df41bc94809e96fee857ff` is dated July 21, 2023. [Source installer](../../../tools/literature/apex/install_apex2r.py)

```sh
python3 tools/literature/apex/install_apex2r.py apex2r-source
java -jar omicsmatic.jar apex2r isolate-original \
  --source-dir apex2r-source --studies studies.tsv --signals signals.tsv \
  --model homogeneous --missing-covariance preserve --out new-result
```

The tab-separated study table begins with `study` and `prefix`. Each prefix points to one APEX run and resolves relative to the study table. Four files are required per prefix, with suffixes `.cis_sumstats.txt.gz`, `.cis_gene_table.txt.gz`, `.vcov.idx.gz` and `.vcov.bin`. The signal table begins with `gene` and `variant`. List at least two distinct selected variants per gene. Use the stored gene identifier and original `chromosome_position_ref_alt` variant identifier. Use one chromosome per set of cohort prefixes. The original intersects variants by position, reference and alternate alleles, includes cohorts with the requested gene, and expects their shared variants in a consistent order.

`--model homogeneous` uses the original pooled conditional estimator with a common allelic effect. `--model heterogeneous` computes conditional statistics separately within each cohort before combining them. The upstream demonstration selects the heterogeneous path. P212 does not specify which switch it used; the two models are available under explicit names. The default `--missing-covariance preserve` stops when the covariance required by the analysis is missing. Select `zero` only to apply the original optional approximation for missing long-range covariances.

`isolated.tsv` returns the gene, held-out lead and actual candidate allele identity together with the original score U, genotype variance V, residual sum S, beta, SE, df and P. Conditioning variants are excluded for each held-out lead. The upstream correlation guard can emit a row with beta, SE and df all zero and P=1. The status column flags that sentinel. Any nonfinite original estimate is also flagged. Exit 3 produces an actionable missing-prerequisite warning. Exit 2 reports invalid input, source hash mismatch, incomplete results or failed execution. Check `WARNINGS.md` and `analysis-status.json` when either occurs. Each invocation requires a fresh output directory.

## Verify on public human data

The public GEUVADIS test uses measured lymphoblastoid expression and genotype data from 445 independent donors in two disjoint cohorts. The 2021 APEX executable selected eight leads across three multisignal genes. The original R helper and the packaged command use those fixed leads. The gene-region set is prespecified from the published P212 lead table. Skeletal muscle and lymphoblastoid expression are distinct biological measurements. [Benchmark design and model comparisons](GEUVADIS.md)

The direct comparison reads each original APEX store through the upstream reader, exports its scalar and matrix components, and calls the upstream `loop_gene` independently for each gene and model. The study verifier compares every candidate/lead and their numerical fields and checks every exported score and upper-triangle genotype covariance against the direct original. Restore the two public cohort prefixes and their supplied stepwise lead file using the GEUVADIS guide. The input builder extracts the original gene and variant columns for multisignal genes and checks the required cohort-prefix members. Set `PKG_LIBS=-llzma` for direct R runs. Use absolute paths when invoking the direct script from the pinned source directory. [Direct R comparison and matrix export](../../../tools/literature/apex/study_apex2r_reference.R) · [Comparison script](../../../tools/literature/apex/study_apex2r_verify.py) · [Packaged run receipt](APEX2R-ORIGINAL.json)

Run the qualification with appropriately substituted absolute paths. The three packaged outputs and the direct reference each require a new directory.

```sh
repo=/absolute/path/to/OmicsMatic
jar=/absolute/path/to/omicsmatic.jar
source_dir=/absolute/path/to/apex2r-source
work=/absolute/path/to/qualification
script="$repo/tools/literature/apex"
mkdir -p "$work/packaged"
python3 "$script/study_apex2r_prepare.py" /absolute/path/to/original-2021 "$work/input"
(cd "$source_dir" && PKG_LIBS=-llzma Rscript --vanilla "$script/study_apex2r_reference.R" "$work/input/studies.tsv" "$work/input/signals.tsv" "$work/direct")
for model in homogeneous heterogeneous; do
  java -jar "$jar" apex2r isolate-original --studies "$work/input/studies.tsv" --signals "$work/input/signals.tsv" --model "$model" --source-dir "$source_dir" --out "$work/packaged/$model"
done
java -jar "$jar" apex-qtl import-original --studies "$work/input/studies.tsv" --genes "$work/input/genes.tsv" --build GRCh38 --source-dir "$source_dir" --out "$work/packaged/import"
python3 "$script/study_apex2r_verify.py" "$work/direct" "$work/packaged" "$jar" "$work/APEX2R-ORIGINAL.json"
```
