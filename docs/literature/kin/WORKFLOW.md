# KIN and KINgaroo

Use `kin prepare` to generate window matrices and optional runs of homozygosity from aligned BAMs. Use `kin infer` on a prepared directory to fit the original ten relationship models for every sample pair. Both operations use the installed Python software. `kin summarize` reconstructs the original relationship and IBD summary in Java from existing model outputs. `kin compare` compares a published relationship table with another report. [Upstream documentation](https://github.com/DivyaratanPopli/Kinship_Inference/tree/730066c8d5da174692c5fc66b7a276147e3a705f) · [KIN publication](https://doi.org/10.1186/s13059-023-02847-7)

## Install the original software

The qualified source is commit `730066c8d5da174692c5fc66b7a276147e3a705f`. The upstream environment file is named `kin-3.1.3-environment.yml`; both Python distributions report version `0.1.0`. OmicsMatic checks the nine stage-specific Python source files across both packages, so the package name or version alone is insufficient to substitute another implementation. The environment includes NumPy, SciPy, pandas and Numba. Preparation additionally uses pysam, pybedtools and SAMtools. VCF-based contamination correction also invokes BCFtools. [Environment](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/kin-3.1.3-environment.yml) · [Repository license](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/LICENCE) · [KIN package license](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/pypackage/kin/LICENSE) · [KINgaroo package license](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/pypackage/kingaroo/LICENSE)

If installation is permitted, install into a research environment using the released environment specification. Set `OMICS_JAR` to the packaged OmicsMatic JAR and `KIN_PYTHON` to its independent upstream interpreter. Alternatively supply `--python` on each preparation or inference command. The adapter adds the selected interpreter’s executable directory to PATH for the tools KINgaroo launches.

```bash
git clone https://github.com/DivyaratanPopli/Kinship_Inference.git
git -C Kinship_Inference checkout --detach 730066c8d5da174692c5fc66b7a276147e3a705f
conda env create --prefix "$PWD/kin-env" -f Kinship_Inference/kin-3.1.3-environment.yml
export KIN_PYTHON="$PWD/kin-env/bin/python"
"$KIN_PYTHON" -m pip install --no-deps ./Kinship_Inference/pypackage/kin ./Kinship_Inference/pypackage/kingaroo
"$KIN_PYTHON" -m pip check
```

## Prepare libraries

Supply at least three distinct sample names, one per line, matching `NAME.bam` in the specified directory. Supply filtered BAMs with duplicate reads removed. Chromosomes must use the numeric autosome labels selected by the upstream release. The tab-separated BED has chromosome, start, end, reference allele and alternate allele fields, with no header. Follow the site-coordinate convention in the original example. `--sort-index 1` runs the source indexing/split-sort steps on privately staged BAM names. `--sort-index 0` takes coordinate-ordered BAMs with existing readable indexes. The release still indexes its new per-chromosome split BAMs. Paths to input directories may contain spaces; KINgaroo’s tokenization requires sample names without whitespace. [BED example](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/example_files/bedfile.bed) · [Original input preparation](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/pypackage/kingaroo/KINgaroo/KINgaroo_scripts/helpers.py)

```bash
java -jar "$OMICS_JAR" kin prepare --bam-dir "$BAMS" --bed "$BED" --targets "$TARGETS" \
  --contamination 0 --cores 4 --roh 1 --out prepared
```

`--contamination` must be explicit. Zero disables correction. A supplied value strictly between zero and one is the assumed target–contaminant divergence. A value of one calculates that divergence using named samples in a compressed, indexed biallelic VCF. For either correction mode, provide `--estimates` with tab-separated `name` and `contamination` columns. The original divides the contamination values by 100, so enter percentages, e.g. `2` for 2%. The fixed-divergence argument is a proportion.

```bash
java -jar "$OMICS_JAR" kin prepare --bam-dir "$BAMS" --bed "$BED" --targets "$TARGETS" \
  --contamination 1 --estimates "$CONTAMINATION_TSV" --divergence-vcf "$PANEL_VCF_GZ" \
  --target-id "$VCF_TARGET_ID" --contaminant-id "$VCF_CONTAMINANT_ID" --cores 4 --out corrected
```

The original defaults are 22 autosomes, 10 Mb windows, a threshold of 10 informative windows for background-diversity estimation, and ROH estimation enabled. Both 1 Mb and 10 Mb transition matrices are supported. A library or pair must have *more than* the preparation threshold to contribute to its corresponding diversity estimate. `--noisy-windows` supplies zero-based window indices. For a separate background cohort, use its retained `filtered_windows.txt` and `hmm_parameters/p_0.txt` as described by the authors. Explicitly supply the chosen `--p0` to both stages when applicable. In preparation this override controls the ROH fit; the original also writes the p0 calculated from the supplied samples to its parameter file. [Original preparation command](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/pypackage/kingaroo/KINgaroo/__main__.py)

A designed six-library control verifies the VCF correction against original KINgaroo and a separate fixed-divergence execution. The input file ledger, complete output comparison and missing-index behavior are available for reproducing this route. [VCF control](VCF-CONTROL.json) · [Runnable verifier](../../../tools/literature/kin/vcf_control.py)

The complete original working directory is `prepared/results/`, including matrices, parameters, window and chromosome assignments, split BAMs, allele probabilities and any estimated ROH. Provision storage for the split and sorted BAMs and derived files. `hbd-status.tsv`, when ROH is enabled, counts usable and sentinel probabilities by sample through its window, sentinel and nonfinite columns. The original uses `g_noin=9` for unavailable ROH information. Inspect coverage, `goodpairs.csv`, `goodlibraries.csv`, and the HBD diagnostics if the background estimate is undefined or the correction step discarded comparisons.

## Fit relatedness and IBD

```bash
java -jar "$OMICS_JAR" kin infer --input prepared/results --cores 4 --out fitted
java -jar "$OMICS_JAR" kin summarize --input fitted/results \
  --targets prepared/results/target_samples.txt --out summarized
java -jar "$OMICS_JAR" kin compare --expected "$PUBLISHED_REPORT" --observed "$COMPARABLE_REPORT" --out checked
```

`--input` is the preparation root containing `target_samples.txt`, `interval.txt`, `input_diffs_hmm.csv`, `input_total_hmm.csv`, and the background estimate in `hmm_parameters/p_0.txt` unless `--p0` is supplied. For pairs with more than ten positive-overlap windows the model also uses `input_hbd_hmm_total.csv` and each participating sample’s `hbd_results/pw_<sample>.csv`. If those ROH probabilities were computed separately, `--roh-dir` points at their preparation root. The inference `--threshold` controls the minimum sites in a window before the corresponding ROH probability is used. The ten-window minimum for fitting a pair is fixed by the original and independent of that flag. The original model assumes one population and the source recommends using subpopulations separately when population structure is present. [Original inference controller](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/pypackage/kin/KIN/__main__.py) · [HMM and sentinels](https://github.com/DivyaratanPopli/Kinship_Inference/blob/730066c8d5da174692c5fc66b7a276147e3a705f/pypackage/kin/KIN/hmm_scripts/hmm_functions.py)

For `kin compare`, supply tab- or comma-delimited reports with `Pair` and `Relatedness`, or identify samples separately with `ID1` and `ID2`. Original KIN pair IDs use `sampleA_._sampleB`; reversed pairs match. Include any shared confidence and IBD fields to compare them. The output contains `pairs.tsv`, `field-differences.tsv` and `relationship-counts.tsv`.

The full original output in `fitted/results/` includes `likfiles/` for the ten-model likelihoods, `resfiles/` for Viterbi paths, `gammafiles/` for posterior probabilities, the intermediate annotated tables and the tab-delimited `KIN_results.csv`. Inspect `fitted/pair-status.tsv` before interpreting the top label. With ten or fewer informative windows, original KIN emits ten negative infinities and −9 posterior/state arrays. It can still print a relationship for that pair. `INSUFFICIENT_OVERLAP` identifies these uninformative labels. `NONFINITE_MODEL_SCORES` flags incomplete numerical evidence in a pair that had enough windows. The authors recommend assessing between-degree and within-degree log-likelihood ratios when interpreting weak or ambiguous results.

**SKIP3** identifies a missing input, index, compatible Python package or executable. Supply the named resource, or install the pinned software if permitted. **FAIL2** identifies invalid options, an original scientific error, input changes or incomplete outputs. Read `WARNINGS.md` and `runtime.log` before retrying in a fresh directory. Completed runs retain any relevant warnings alongside `runtime.json`, `input-sha256.json`, `invocation.json` and `manifest.yaml`. The runtime record captures model source identities, dependency versions and the inherited Python hash seed. Equal-likelihood second-guess ordering in the historical Python implementation can depend on that seed. For an explicitly repeatable software control, set `PYTHONHASHSEED` to the same value in both executions.

## Study scope

P025 selected specimens above 0.05× coverage and restricted the analysis to on-target 1240k sites. The authors used AuthentiCT and/or hapCon_ROH contamination estimates, merged specimens originating from the same individual and reran KIN. Reproducing that study requires its sample selection, site set, contamination estimates and merge decisions. P071 used KIN to test close relationships through the second degree in the Huangchengtai samples and assessed kinship alongside READ, lcMLkin and ancIBD. The reported high-confidence relationships reflect the study’s combined assessment. A report comparison tests only the pairs and fields present in the supplied tables. [P025 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839475/) · [P071 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/)
