# BridgePRS original workflow qualification

P076 cites BridgePRS v0.1. The primary replay uses the authors’ Zenodo ZIP, version DOI `10.5281/zenodo.8385984`, commit `fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b`. The deposited ZIP matches Zenodo’s MD5 `968cb40dc96b399a4a21cadb7353acfe`. A second replay uses the November 13, 2023 revision `e441bccdc5b831b9e32796933ade05acd3c55e99`. The authors’ deposited biobank-analysis scripts refer to an older `~/BridgePRS/bin/BridgePRS.sh` layout. The archived release and its example scripts establish the tested code and inputs. [P076](https://doi.org/10.1038/s41588-023-01583-9) · [Cited software record](https://doi.org/10.5281/zenodo.8385983) · [Versioned archive](https://doi.org/10.5281/zenodo.8385984) · [November revision](https://github.com/clivehoggart/BridgePRS/tree/e441bccdc5b831b9e32796933ade05acd3c55e99) · [Study analysis scripts](https://github.com/clivehoggart/BridgePRS_data)

## Data and execution

Both distributions contain the same 117 files used by the full two-population example. The files cover 22 autosomes, 19,734 genotype markers and 3,000 example participants. The EUR and AFR summary files contain 19,711 and 19,685 records. Each population supplies 1,000 LD reference IDs. The authors provide separate EUR and AFR model-selection tables and an AFR validation table, each with 1,000 participants. The held-out table contains 491 cases for the binary phenotype. Both author scripts use the same quantitative-trait GWAS summary files. The binary example changes the outcome used for selection and evaluation. These are the release’s example outcomes. The deposited study weights, public 1000 Genomes genotypes and paper figure estimates have their own evidence. [Runtime and input inventory](ORIGINAL-RUNTIME.json) · [Study evidence](PAPERS.md)

Each direct command runs the original full Bash driver, PLINK 1.90b7.2 and the original R scripts. The workflow clumps loci, fits the first population, estimates its prior precision, transfers the prior to the second population, fits the second population alone, selects models and combines predictions. We used the authors’ chromosome-specific files, `Fst=0.15`, strand matching and `y` or `y.binary` as in their example scripts. We chose two worker cores, single-thread BLAS and R seed 25176 at the start of each R stage to permit controlled comparison of model selection and bootstrap intervals. The v0.1 direct command uses a private `HOME/BridgePRS` link because the archived Bash driver resolves its R files there. Runtime R was 4.6.2 and glmnet was 5.0. The release README names BEDMatrix 2.0.3. Both qualification runs used BEDMatrix 2.0.4, and their complete dependency versions are recorded. [Complete software versions and source fingerprints](ORIGINAL-RUNTIME.json)

| Original held-out weighted model | Estimate | Original 95% bootstrap interval | Final SNP weights |
| --- | ---: | ---: | ---: |
| Continuous adjusted partial R² | 0.03545012 | 0.01190411–0.05736681 | 3,976 |
| Binary Nagelkerke R² | 0.03250380 | 0.00631783–0.05632520 | 3,967 |

The four packaged runs matched **13,090 of 13,090 scientific products** from the original commands. V0.1 produced 3,273 per trait, including the original plot. November produced 3,272 per trait with its default plot switch off. Each comparison included 3,050 per-locus precision files, 110 other model files, 88 clumping products and every final score, fitted weight and performance file. Gzip files were compared after decompression. All other products matched by exact bytes. Diagnostic logs contain run-specific paths and times and were checked separately for the original warnings. [Packaged and original comparison](ORIGINAL-COMPARISON.json)

For all four runs the comparator matches validation IDs and outcomes to the original input, independently recalculates the four reported R² estimates using adjusted linear R² or logistic maximum likelihood, and reconstructs each combined prediction from the three model probabilities. The two original revisions produce identical final SNP weights, performance tables and prediction data rows on these examples. The v0.1 prediction column names carry a `prs.` prefix. November changed these labels. [Comparison and original column names](ORIGINAL-COMPARISON.json)

**Original warnings.** In every direct run PLINK reported missing sex during 44 clumps and identified `rs4535615` and `rs16952825` as absent top variants. The final R combination emitted `NAs introduced by coercion`. The source logs preserve these warnings. The original and independent validation estimates and final effect checks cover the reported example results. Inspect `runtime.log`, `WARNINGS.md` and the SNP overlap on new inputs before interpreting scores. [Adapter operation and errors](ADAPTER.md)

## Restoring and replaying the qualification

The reusable source and dependency archives are stored at `gs://fhs-data/joehanes/omicsmatic/references/bridgeprs/p076-original-v1/`. The reference receipt provides a generation-pinned read command, size, SHA-256, MD5 and CRC32C per archive. A full remote read verified all five generations (110,057,759 bytes). A fresh private v0.1 installation and example-data restoration passed the source and data fingerprint checks. The two deployed runtimes can be reused on the authorized Linux host. [Generation-pinned restore commands](ORIGINAL-REFERENCES.json) · [Runtime locations](ORIGINAL-RUNTIME.json)

From the repository root on Linux, choose a fresh scratch directory, populate `$scratch/inputs` by running the receipt’s five `restore` argument arrays there, and set `JAR` to the built OmicsMatic JAR. The installed R must provide data.table, optparse, MASS, boot, parallel, doMC and glmnet. The restore adds the pinned BEDMatrix, crochet and PLINK to the private runtime. Python 3.11 or later, Bash, GNU gzip, dpkg-deb, a working R build toolchain and an x86-64 Linux environment are required for this procedure.

```bash
set -eu
tool="$PWD/tools/literature/bridgeprs"
receipt="$PWD/docs/literature/bridgeprs/ORIGINAL-REFERENCES.json"
scratch="$(mktemp -d)"
mkdir "$scratch/inputs"
python3 - "$receipt" "$scratch/inputs" <<'PY'
import json, subprocess, sys
from pathlib import Path
from hashlib import file_digest
for name, row in json.loads(Path(sys.argv[1]).read_bytes())["files"].items():
    subprocess.run(row["restore"], cwd=sys.argv[2], check=True)
    with (Path(sys.argv[2])/name).open("rb") as f:
        assert file_digest(f, "sha256").hexdigest() == row["sha256"]
PY
for mode in paper direct; do
    if [ "$mode" = paper ]; then
        release=0.1
        source=publication
    else
        release=2023-11-13
        source=BridgePRS-e441bccdc5b831b9e32796933ade05acd3c55e99
    fi
    runtime="$scratch/runtime-$mode"
    data="$scratch/$source/data"
    python3 "$tool/original_install.py" --inputs "$scratch/inputs" --release "$release" \
        --runtime "$runtime" --example-data "$data"
    for trait in continuous binary; do
        python3 "$tool/original_run.py" --runtime "$runtime" --release "$release" \
            --data "$data" --trait "$trait" --out "$scratch/$mode-$trait"
        python3 "$tool/original_packaged.py" --jar "$JAR" --runtime "$runtime" \
            --release "$release" --data "$data" --trait "$trait" \
            --out "$scratch/packaged/$mode-$trait"
    done
done
python3 "$tool/original_compare.py" --scratch "$scratch" --packaged "$scratch/packaged" \
    --jar "$JAR" --out "$scratch/comparison.json"
```
