# Replaying the publication release of Meta-SAIGE

Meta-SAIGE combines cohort-level variant scores and sparse linkage-disequilibrium matrices to test gene-based rare-variant associations. The publication release contains chromosome 7 GWAS summaries, marker metadata, sparse matrices, annotation masks and saved outputs for binary type 2 diabetes (T2D) and continuous LDL. Separate public deposits hold the paper's final meta-analysis tables and analysis scripts. [P106](https://doi.org/10.1038/s41588-025-02403-y) · [Software and chromosome 7 examples](https://doi.org/10.5281/zenodo.17292443) · [Analysis scripts](https://doi.org/10.5281/zenodo.17292474) · [Study results](https://doi.org/10.5281/zenodo.17292561)

## Original software

The October 2025 release tag is `v1.0` at `83700615c97d1b0eb2603378af64b9a37c2e2465`. Its R DESCRIPTION reports `0.0.1.0`. We ran the authors' unmodified `inst/scripts/RV_meta_GC.R` from a private installation. The Dockerfile requests the authors' SKAT fork. The stock CRAN SKAT 2.2.5 on this host lacks the internal function `Met_SKAT_Get_Pvalue_Hybrid`. We used the lab's SKAT 2.3.2 at `0af21aa712d2edab6e210c832f56a60b6aff3877`, with the other R packages already installed. The paper's UK Biobank/All of Us workflow records container `gcr.io/pheweb/meta-saige:0.3.0`. An anonymous manifest request returned HTTP 404 `MANIFEST_UNKNOWN` and its public tag list was empty. The historical container's dependency versions remain unknown. [Release source](https://github.com/leelabsg/META_SAIGE/tree/83700615c97d1b0eb2603378af64b9a37c2e2465) · [Dockerfile](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/Dockerfile) · [SKAT fork](https://github.com/leelabsg/SKAT/tree/0af21aa712d2edab6e210c832f56a60b6aff3877) · [Runtime and checksums](ORIGINAL-RUNTIME.json)

## Chromosome 7 comparisons

The direct runs used the original program's binary and continuous trait paths, both with MAC 10 for ultra-rare collapsing. T2D supplied 455,231 and 464,720 GWAS rows for two cohorts. LDL supplied 367,375, 370,206 and 373,987 rows for three cohorts. Each run used the matching original gene LD matrices and marker information for the same cohorts. The T2D example crossed two annotation masks with two MAF cutoffs. The LDL example crossed three masks with three cutoffs. Five additional controls covered a single gene, ancestry-specific collapsing and MAC sensitivity. Per-cell comparisons use the original text, exact chromosome, gene and mask, and explicit missing-value handling. [Author T2D example](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/extdata/test_run.R) · [Author LDL example](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/extdata/test_run_NPC1L1.R) · [Comparison procedure](../../../tools/literature/meta-saige/original_compare.py)

**Binary T2D.** The release computed 3,490 individual masks and 879 combined rows. The two equivalent chromosome-wide author files cover 4,343 rows. All their keys occurred in the release output, along with 26 additional masks. Across the 4,343 shared keys, 3,442 P values differed by more than 0.01 on the log10 scale, and four differed by more than a factor of ten. GCK's contemporaneous 2025 selected-gene control agreed across all five rows to relative tolerance `1e-6`. Its combined P was 1.33545 × 10⁻¹⁹ at MAC 5, 1.16318 × 10⁻²¹ at MAC 10 and 2.77678 × 10⁻²² at MAC 15. [Original result files](https://github.com/leelabsg/META_SAIGE/tree/83700615c97d1b0eb2603378af64b9a37c2e2465/extdata/test_output)

**Why the older file differs.** The chromosome-wide T2D fixtures were last changed on September 17, 2024. We matched all 1,769 relevant public input Git blobs across that commit and the publication tag. The old engine calls `SKAT_META_Optimal`. Subsequent revisions changed mask calculation, allele handling, GC adjustment and the SKAT method. A direct replay of the depositing commit on AASS, GCK and JAZF1, retaining the original complete cohort summaries, reproduced all 13 archived result rows and all count fields. Its largest absolute P-value difference was 3.40 × 10⁻¹⁵. For JAZF1's missense/LoF 1% mask the historical result was 0.0337973 and the publication release gave 0.984219. These checks attribute the discrepancy to the version used. Several changes separate the two versions. [Historical source](https://github.com/leelabsg/META_SAIGE/tree/f7f394f2ba8bad93b37a61c8c034fb2d5c7734ff) · [Historical comparison](ORIGINAL-HISTORY.json)

**Continuous LDL.** The release produced 8,733 rows across 882 genes, covering all archived keys in order. All three count fields matched throughout. Among the 8,733 P values, 8,732 agreed within relative tolerance `1e-6`. The largest absolute difference was 2.67 × 10⁻¹¹, for the CREB5 combined result. All 7,851 collapsed-variant probabilities agreed within that relative tolerance. The three-cohort NPC1L1 control yielded nine mask rows and a combined P of 1.62177 × 10⁻⁵. The smaller file named `GC_LDL_chr7_NPC1L1_only.txt` has a different four-mask grid, so this nine-mask control was checked against all NPC1L1 rows of the full LDL deposit.

**Dependency warning.** With stock SKAT 2.2.5, the original GCK command exited zero and silently dropped both missense/LoF tests. Its combined P from the two remaining LoF tests was 2.71522 × 10⁻¹⁰, compared with 1.16318 × 10⁻²¹ across the four masks with the authors' fork. Install the checksum-pinned SKAT fork and pass its library to the adapter using `--r-library`. The adapter checks for the required function before executing.

**Ancestry warning.** On two T2D cohorts assigned different ancestry codes, the original GCK test logged `missing value where TRUE/FALSE needed` in its covariance calculation, exited zero and emitted only a Cauchy P of 0.5. The corresponding archived example has the same solitary row. No mask statistic was produced. Inspect the raw upstream output and the mask coverage diagnostic before interpreting a combined P value. Select the ancestry labels implied by the cohorts and resolve the upstream failure to recover this requested analysis.

## Packaged commands

Across all 13,102 full-chromosome raw rows, the packaged adapter preserved the original row order, every gene and mask key, all count fields, and every collapsed-variant P value. One T2D and four LDL mask or combined P values differed in their last displayed digits. The largest absolute difference was 9.99 × 10⁻¹⁶ and the largest relative difference was 1.79 × 10⁻¹⁴. Three independent single-gene runs of the unmodified R driver each reproduced the packaged ANKIB1 value of 0.201173196883212. The comparison checks numeric agreement with relative tolerance `1e-10`, no absolute floor, and records each pair of differing values. All five selected-gene controls produced byte-identical raw files. [Complete results and individual differences](ORIGINAL-COMPARISON.json)

The adapter admitted 4,361 T2D rows and 8,721 LDL rows. It retained all 3,490 and 7,851 valid mask rows, respectively, and admitted combined tests only for the 871 T2D and 870 LDL genes with a complete requested mask set. The eight and twelve other combined rows remain visible in the original output. The distinct two-ancestry GCK control emitted exit 2 and retained raw diagnostics. [Command guide](README.md)

## Restore and replay

The two reference objects contain the original 2025 software and all bundled example inputs and expected results, plus the exact SKAT fork source. Read both objects using the generations recorded in the manifest. Set `CHECK` to a fresh absolute work directory and `OMICS_JAR` to the packaged executable. These commands require a Linux host with R, a C/C++/Fortran toolchain for SKAT, the listed R dependencies, Python 3.11 or later and the Google Cloud CLI. [Reference manifest](ORIGINAL-REFERENCES.json) · [Package versions](ORIGINAL-RUNTIME.json)

```sh
mkdir -p "$CHECK/inputs"
python3 - "$CHECK/inputs" docs/literature/meta-saige/ORIGINAL-REFERENCES.json <<'PY'
import hashlib, json, pathlib, subprocess, sys
dest, manifest = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
for name, row in json.loads(manifest.read_bytes())["files"].items():
    path = dest / name
    if not path.exists():
        subprocess.run(["gcloud", "storage", "cp", row["uri"]+"#"+row["generation"], path], check=True)
    assert path.stat().st_size == row["bytes"]
    with path.open("rb") as source:
        assert hashlib.file_digest(source, "sha256").hexdigest() == row["sha256"]
PY
python3 -B tools/literature/meta-saige/original_install.py --inputs "$CHECK/inputs" --prefix "$CHECK/runtime"
unzip -q "$CHECK/inputs/META_SAIGE-v1.0.zip" '*/extdata/*' -d "$CHECK"
EXAMPLES="$CHECK/leelabsg-META_SAIGE-8370061/extdata"
mkdir "$CHECK/direct" "$CHECK/packaged"
for name in t2d-all ldl-all t2d-gck ldl-npc1l1 t2d-gck-mac5 t2d-gck-mac15 t2d-gck-ancestry; do
  python3 -B tools/literature/meta-saige/original_run.py --inputs "$EXAMPLES/test_input" --runtime "$CHECK/runtime" --case "$name" --out "$CHECK/direct/$name"
  python3 -B tools/literature/meta-saige/original_run.py --inputs "$EXAMPLES/test_input" --runtime "$CHECK/runtime" --case "$name" --jar "$OMICS_JAR" --out "$CHECK/packaged/$name" || { test "$name" = t2d-gck-ancestry && test "$(cat "$CHECK/packaged/$name/exit.txt")" = 2 || exit 1; }
done
# To repeat the missing-fork control, the system library must supply stock SKAT 2.2.5.
mkdir "$CHECK/empty-r-library"
python3 -B tools/literature/meta-saige/original_run.py --inputs "$EXAMPLES/test_input" --runtime "$CHECK/runtime" --r-library "$CHECK/empty-r-library" --case t2d-gck --out "$CHECK/stock-gck"
python3 -B tools/literature/meta-saige/original_compare.py --stock-control "$CHECK/stock-gck/results.tsv" --direct "$CHECK/direct" --packaged "$CHECK/packaged" --jar "$OMICS_JAR" --fixtures "$EXAMPLES/test_output" --out "$CHECK/comparison.json"
python3 -B tools/literature/meta-saige/original_history.py --extdata "$EXAMPLES" --r-library "$CHECK/runtime/r-library" --out "$CHECK/fixture-history"
```
