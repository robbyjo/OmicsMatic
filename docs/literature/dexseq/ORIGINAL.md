# Original DEXSeq qualification

Eight packaged analyses were compared with direct DEXSeq 1.58.0 fits on three public RNA-seq experiments. All eight reproduced the complete count assay, every fitted size factor, the feature order and the placement of undefined statistics. Across the exported tables, 30,989 finite numbers agreed within a maximum absolute difference of 2.62 × 10⁻¹⁰ and 5,338 undefined entries matched. Seven comparisons also matched exactly for all tested scalar fields in the saved R result objects. For the independently filtered human transcript fit, the largest absolute difference in those fields was 2.42 × 10⁻¹⁰ and the largest gene q-value difference was 7.95 × 10⁻¹⁴. [Eight model comparisons](ORIGINAL-COMPARISON.json)

| Public input and contrast | Libraries | Features / genes | Finite raw / adjusted P values | Features / genes below 10% FDR |
|---|---:|---:|---:|---:|
| Pasilla, untreated versus treated, original vignette | 7 | 498 / 46 | 460 / 443 | 17 / 9 |
| Pasilla, same contrast with library type as a covariate, filtering disabled | 7 | 498 / 46 | 460 / 460 | 21 / 12 |
| Human airway, dexamethasone versus untreated, standard fit | 8 | 254 / 20 | 192 / 192 | 0 / 0 |
| Human airway, same contrast adjusted for donor, filtering disabled | 8 | 254 / 20 | 192 / 192 | 0 / 0 |
| Human Cuffdiff transcript data, H1 embryonic stem cells versus lung fibroblasts, standard fit | 4 | 1,203 / 400 | 900 / 861 | 243 / 106 |
| Same transcript contrast, filtering and fold-change estimation disabled | 4 | 1,203 / 400 | 900 / 900 | 237 / 105 |

The feature column counts adjusted P values below 0.1. The gene column counts original `perGeneQValue` results below 0.1. These are separate multiple-testing procedures. Results cover the features distributed with each example. The Indonesian whole-blood study P201 has separate evidence and input limitations. [Source models](ORIGINAL-SCIENCE.json) · [P201](PAPERS.md)

## Reproducing the published Pasilla example

The DEXSeq vignette loads a saved object containing 498 selected exon bins. Across seven libraries, each bin’s count agreed with the authors’ full HTSeq count files. The archived result matched 80 numeric cells in the published tables within their printed precision, 40 genomic coordinate fields and 30 displayed counts. It reproduced the 426 nonsignificant and 17 significant tested bins, and all nine genes counted below 10% FDR. The 55 other bins have undefined adjusted P values. [Original vignette](https://bioconductor.org/packages/3.23/bioc/vignettes/DEXSeq/inst/doc/DEXSeq.html) · [Vignette audit](ORIGINAL-SCIENCE.json)

The saved object uses `this` as the exon reference level. The 1.58.0 constructor uses `others` for new count matrices. This distinction affects numerical dispersion fitting even when the models span the same space. Reconstructing the standard model with the current constructor shifted individual raw P values by up to 2.47 × 10⁻⁵. Use `--exon-reference this` to reproduce the saved example from its count matrix. Both the standard and library-type-adjusted fits then matched the saved-object results exactly. The two additional packaged Pasilla fits in the eight-fit comparison exercised the current constructor default. [Source comparisons](ORIGINAL-SCIENCE.json) · [Package comparisons](ORIGINAL-COMPARISON.json)

## Recounted human airway and measured transcript inputs

The airway comparison used the distributed GRCh37.75 annotation and 134,327 alignment records in eight BAM slices from four donors. The original DEXSeq Python programs flattened the annotation and counted name-sorted pairs. HTSeq 2.0.9 returned separately quoted gene and bin identifiers such as `"gene":"001"`. The R count importer rejected that representation. The counting harness verifies the exact quoted pattern, converts it to the importer’s `gene:001` syntax and checks every count is an integer. It retains raw and converted files during the comparison. Some alignments in the released BAM slices lack their mate. Across the eight libraries 125,096 counts were assigned to the 254 bins. Both models retained the null result. [Airway data](https://bioconductor.org/packages/3.23/data/experiment/html/airway.html) · [Counting harness](../../../tools/literature/dexseq/original_airway.py)

The independent transcript experiment used Cuffdiff’s measured per-library `raw_frags` estimates and FPKM from the cummeRbund distribution. Two H1 and two fibroblast libraries had replicate-level observations. The harness preserves the unrounded estimates, uses R’s rounding to construct the DEXSeq integer assay, and keeps FPKM for isoform usage. It uses the original transcript-to-gene groups. The selected expression panel contains 4,016,995 rounded fragment counts. [cummeRbund release](https://bioconductor.org/packages/3.21/bioc/html/cummeRbund.html) · [Direct model harness](../../../tools/literature/dexseq/original_models.R)

## Runtime, restoration and commands

DEXSeq 1.58.0, GPL version 3 or later, was tested with R 4.6.2, Bioconductor 3.23 and DESeq2 1.52.0. The source commit is `847ca9b8fec10d109175501051311f6cca1453d7`. Eleven original constructor assertions passed. One emitted the source warning that character design variables were converted to factors. The 1.60.0 implementation of `perGeneQValue` from commit `983708e4aef339c60bdf2e8652e6e831605bee56` returned identical values for all 722 named genes across the ten direct result objects. The full model comparisons used 1.58.0. [Runtime and licenses](ORIGINAL-RUNTIME.json) · [Cross-release source checks](ORIGINAL-SOURCE-TESTS.json)

The reference receipt contains nine exact-generation restore commands, SHA-256 hashes and byte lengths for the six original source distributions and three Linux CPython 3.12 wheels. All 63,457,757 bytes were read back from GCS. The private scientific archive keeps the original fit and result objects and four numerical products per fit for eight experiment/model combinations. All 48 members were read back and checked against their original files. Its verified size is 4,328,208 bytes. [Reference restoration receipt](ORIGINAL-REFERENCES.json) · [Scientific retention receipt](ORIGINAL-SCIENCE.json)

On a Linux system with the R packages and samtools versions recorded in the runtime receipt, set `WORK` to a new work directory, `TOOLS` to this checkout’s `tools/literature/dexseq`, `RECEIPT` to the absolute path of `ORIGINAL-REFERENCES.json`, `DEXSEQ_HOME` to the intended runtime prefix, and `JAR` to the packaged OmicsMatic executable. The following commands assume Python 3.12, pip with the `--python` option, Python requests and an authenticated gcloud client with read access.

```sh
mkdir -p "$WORK/refs" "$DEXSEQ_HOME"
cd "$WORK"
python3 - "$RECEIPT" <<'PY'
import hashlib, json, pathlib, subprocess, sys
for item in json.loads(pathlib.Path(sys.argv[1]).read_text())["files"]:
    subprocess.run(item["restore"], check=True)
    data = pathlib.Path(item["path"]).read_bytes()
    if len(data) != item["bytes"] or hashlib.sha256(data).hexdigest() != item["sha256"]:
        raise ValueError(item["path"])
PY
python3.12 -m venv --without-pip "$DEXSEQ_HOME/python"
python3 -m pip --python "$DEXSEQ_HOME/python/bin/python" install --no-index \
  --find-links "$WORK/refs" HTSeq==2.0.9 numpy==2.5.5 pysam==0.24.1
export R_LIBS_USER="$DEXSEQ_HOME/library"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$TOOLS/original_runtime.py" --root "$WORK" --prefix "$DEXSEQ_HOME" --out runtime.json
R CMD INSTALL --library="$R_LIBS_USER" "$WORK/refs/pasilla_1.40.0.tar.gz"
python3 "$TOOLS/original_airway.py" --root "$WORK" --python "$DEXSEQ_HOME/python/bin/python"
for dataset in pasilla pasilla-matrix pasilla-legacy airway transcript
do
  Rscript --vanilla "$TOOLS/original_models.R" "$WORK" "$dataset" || exit 1
done
Rscript --vanilla "$TOOLS/original_tests.R" "$WORK" source-tests.json
python3 "$TOOLS/original_audit.py" --root "$WORK" --retained "$WORK/retained" --out science.json
python3 "$TOOLS/original_compare.py" --root "$WORK" --jar "$JAR" \
  --library "$R_LIBS_USER" --out "$WORK/packaged" --receipt comparison.json
```
