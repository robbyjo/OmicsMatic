# Original MAGMA.Celltyping execution

P035 reports MAGMA.Celltyping 2.0.15 and EWCE 1.16.0. The tested MAGMA.Celltyping GPL-3 source is commit `4e6725fe1a13a2f92836401139d9b013bc0a09f6`, which introduced version 2.0.15. The publication-date repository head, `db673da22b7e286fc3c362a2930bb9b034f0ef9d`, differs only in a CI configuration file. The private runtime pairs that R source with EWCE 1.16.0 and original MAGMA v1.10 (Linux static). Its R version is 4.6.2. [Paper](https://doi.org/10.1038/s41586-025-09820-3) · [R source](https://github.com/neurogenomics/MAGMA_Celltyping/tree/4e6725fe1a13a2f92836401139d9b013bc0a09f6) · [Commit comparison](https://github.com/neurogenomics/MAGMA_Celltyping/compare/4e6725fe1a13a2f92836401139d9b013bc0a09f6...db673da22b7e286fc3c362a2930bb9b034f0ef9d) · [MAGMA authors](https://github.com/cadeleeuw/MAGMA)

## Released Alzheimer’s disease example

The authors’ R distribution supplies gene statistics for the Lambert et al. Alzheimer’s GWAS (`ieu-a-298`, N = 74,046), together with their cell-type enrichment results. Its example includes 1,355 genes and a raw gene-statistics header of `VERSION = 109`. Its stored enrichment result records MAGMA 1.10. The original tutorial uses mouse cortex and hippocampus expression data from `ewceData::ctd()` (ExperimentHub EH5376), with 15,259 genes and two cell-type annotation levels. The original workflow standardised these data to human and fitted linear gene-property and competitive top-decile gene-set models. [OpenGWAS study](https://opengwas.io/datasets/ieu-a-298) · [Published example and code](https://github.com/neurogenomics/MAGMA_Celltyping/blob/4e6725fe1a13a2f92836401139d9b013bc0a09f6/vignettes/MAGMA.Celltyping.Rmd) · [Expression study](https://pubmed.ncbi.nlm.nih.gov/25700174/)

All **110 published cell-type results** reproduced exactly in direct original execution. There were seven broad types and 48 finer types, each fitted in both modes. The replay matched the published cell-type labels, model types, observed gene counts, coefficients, standardised coefficients, standard errors, P values and log10 P values. The linear models used 962 genes. Top-decile model counts varied by cell type. [Source and packaged comparisons](ORIGINAL-COMPARISON.json)

**The exact expression reference matters.** The authors also distribute a preconverted `ctd_Zeisel2015.rds` with 15,596 genes and human symbols. This file yielded 1,103 genes in the linear models. All 110 P values differed from the canonical vignette and the largest absolute difference was 0.517. We retained this as a separate reference sensitivity. The deposited human AIBS data represent adult medial temporal gyrus and contain 12,756 genes across six cell types. With the same GWAS, its linear models used 968 genes. [Author-distributed references](https://github.com/neurogenomics/MAGMA_Celltyping/releases/tag/v2.0.8) · [AIBS study](https://doi.org/10.1038/s41586-019-1506-7)

| Packaged example | Annotation levels | Enrichment results checked |
| --- | --- | ---: |
| Raw mouse EH5376 with original ortholog conversion | 1 and 2 | 110 |
| Authors’ preconverted Zeisel reference with human symbols | 1 and 2 | 110 |
| Human AIBS, default preparation | 1 | 12 |
| Human AIBS, original prepared quantiles and deciles | 1 | 12 |

Six packaged invocations returned exit 0 and reproduced all **244** direct fitted results. All 12 raw MAGMA output files and all 12 original intermediate covariate or marker-set files matched byte for byte. The canonically raw RDA requires RDS serialisation for the Java interface. During verification the original plotting environments received new in-memory identities. The runner checks identical serialised bytes across both complete CTD objects, including both levels, plots and expression matrices. P035 factor-specific evidence is reported separately. [Original comparison](ORIGINAL-COMPARISON.json) · [P035 analysis and available inputs](README.md)

## Private installation and reference restoration

The private Linux runtime is `/home/joehanesr/.local/opt/omicsmatic/magma-celltyping/2.0.15`. The authors prohibit redistribution or modification of the MAGMA program/source. Its unmodified executable was downloaded directly from their pinned repository and is stored privately. The GPL R packages and public expression/GWAS inputs are separate. [Original MAGMA terms and source provider](https://github.com/cadeleeuw/MAGMA/tree/dbaa4ff9e17853a1a82131666e5a1549b28a9baf) · [Runtime and source hashes](ORIGINAL-RUNTIME.json)

Five public reference objects totaling 34,850,070 bytes reside under `gs://fhs-data/joehanes/omicsmatic/references/magma-celltyping/original-v1/`. Each object was read back completely from its pinned GCS generation. The reference receipt supplies per-object SHA-256, size, MD5, CRC32C and exact restoration arguments. The separate source dependency receipt records the R dependency sources downloaded on the qualified host. [Generation-pinned restore commands](ORIGINAL-REFERENCES.json) · [R dependency sources](ORIGINAL-DEPENDENCIES.json)

From the repository root on an authorised x86-64 Linux host with R and its build prerequisites, set `JAR` to the OmicsMatic package. The private installer reuses the host R libraries and restores the additional pinned packages. Use a fresh directory. When installation is unavailable, the Java command records a skipped analysis, returns 3 and identifies the dependency to supply. [Adapter and required actions](ADAPTER.md)

```bash
set -eu
tool="$PWD/tools/literature/magma-celltyping"
docs="$PWD/docs/literature/magma-celltyping"
scratch="$(mktemp -d)"
python3 - "$docs/ORIGINAL-REFERENCES.json" "$scratch" <<'PY'
import json, hashlib, subprocess, sys
from pathlib import Path
for name, row in json.loads(Path(sys.argv[1]).read_bytes())["files"].items():
    subprocess.run(row["restore"], cwd=sys.argv[2], check=True)
    with (Path(sys.argv[2])/name).open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest() == row["sha256"]
PY
python3 "$tool/original_install.py" --inputs "$scratch" --runtime "$scratch/runtime" \
    --dependencies "$docs/ORIGINAL-DEPENDENCIES.json"
export R_LIBS_USER="$scratch/runtime/Rlib"
export R_USER_CACHE_DIR="$scratch/r-cache"
cache="$(Rscript --vanilla -e 'cat(tools::R_user_dir("MAGMA.Celltyping","cache"))')"
mkdir -p "$cache/magma_v1.10"
ln -s "$scratch/runtime/bin/magma" "$cache/magma_v1.10/magma"
Rscript --vanilla "$tool/original_run.R" "$scratch/ctd-EH5376.rda" mouse Zeisel2015 "$scratch/direct-canonical"
Rscript --vanilla "$tool/original_run.R" "$scratch/ctd_Zeisel2015.rds" human Zeisel2015 "$scratch/direct-Zeisel2015"
Rscript --vanilla "$tool/original_run.R" "$scratch/ctd_AIBS.rds" human AIBS "$scratch/direct-AIBS"
python3 "$tool/original_packaged.py" --scratch "$scratch" --runtime "$scratch/runtime" --jar "$JAR" --out "$scratch/packaged"
python3 "$tool/original_compare.py" --scratch "$scratch" --runtime "$scratch/runtime" --jar "$JAR" \
    --packaged "$scratch/packaged" --out "$scratch/comparison.json"
```
