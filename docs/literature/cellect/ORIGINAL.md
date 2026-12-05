# CELLECT 1.3.0 original software

CELLECT assigns a cell-type specificity to each SNP, then tests whether the annotation predicts human GWAS heritability after adjustment for baseline annotations and the experiment's all-genes control. The original workflow uses human GRCh37 coordinates and an ancestry-matched European 1000 Genomes Phase 3 reference. The reported enrichment coefficient, standard error and one-sided P value come from the release-pinned LDSC fork. The tested operation accepts prepared specificity scores and munged GWAS summary statistics. [CELLECT 1.3.0 rules](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/cellect-ldsc.snakefile) · [Original LDSC regression](https://github.com/pascaltimshel/ldsc/blob/d869cfd1e9fe1abc03b65c00b8a672bd530d0617/ldscore/sumstats.py)

## Install on Linux x86-64

With Python 3 and micromamba available, run from the project checkout

```sh
python3 tools/literature/cellect/install_cpu.py \
  --prefix "$HOME/.local/opt/omicsmatic/cellect/1.3.0" \
  --micromamba "$(command -v micromamba)" --cache /path/to/download-cache
```

The installer downloads the two pinned upstream archives and checks each selected file before accepting the runtime. The 51-package annotation environment uses Python 3.6, pandas 0.24.2, NumPy 1.16.3, pybedtools 0.8.2, BEDTools 2.27.1 and BEDOPS 2.4.37. The 34-package LDSC environment uses Python 2.7, NumPy 1.12.1, SciPy 0.18.1, pandas 0.20.3, bitarray 0.8.3 and libgfortran 3.0.0 for the historical OpenBLAS binary. The installer checks all package archive identities, imports the annotation libraries, invokes the interval executables and starts the original LDSC entry point before writing `RUNTIME.json`. Rerun with `--verify-existing` to verify an installation in place. Reinstalling from the two complete locks produced the same original runtime manifest and identical results for all 141,123 variants in each of the three public mousebrain-example annotation tables. [Installation comparison](ORIGINAL-INSTALLATION.json) · [Runtime and software checksums](ORIGINAL-RUNTIME.json) · [CELLECT installation instructions](https://github.com/perslab/CELLECT/tree/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931#readme) · [Fork license](https://github.com/pascaltimshel/ldsc/blob/d869cfd1e9fe1abc03b65c00b8a672bd530d0617/LICENSE)

Release 1.3.0 provides public installation instructions without a repository license declaration. The installer retrieves CELLECT directly from the authors. The linked LDSC fork includes GPLv3 terms. Installation creates two separate private environments. Keep the original sources, compiled dependencies and original license notices together on the analysis host.

## Restore the reference

From the authorized project bucket, use the 158 generation-pinned entries in the reference receipt to restore the exact chromosome sizes, Ensembl 91 coordinates, SNP lists, PLINK data, LDSC baseline v1.1 and regression weights. Each entry carries a restore command, expected length, generation and SHA-256. Starting in an empty reference directory, create the listed local parent directories before running those commands. [Complete reference receipt](ORIGINAL-REFERENCES.json) Alternatively, restore the original authors' files from the tagged Git LFS pointers

```sh
python3 tools/literature/cellect/restore_reference.py \
  --archive /path/to/verified/CELLECT.tar.gz --destination /path/to/reference
```

The optional `map-genes` operation also uses the release's Ensembl 90 name crosswalk. Restore it from its separately verified object under the same local reference directory. [Crosswalk and GWAS source receipt](P192-PUBLIC-REFERENCES.json)

```sh
mkdir -p data/maps
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/cellect/P192-v1/Homo_sapiens.GRCh38.ens_v90.ensembl2gene_name_version.txt#1796491129769826' data/maps/Homo_sapiens.GRCh38.ens_v90.ensembl2gene_name_version.txt
```

The crosswalk is 2,703,884 bytes with SHA-256 `a83f34f08b8deff94243e83d08d0dcaf60c9e2e5e06b4fcaf6bec3f662954b56`.

## Run and reuse the original analysis

The original backend runs four unmodified CELLECT Python annotation and splitting scripts, BEDOPS partition and BEDMAP overlap, and the release LDSC commands. Specify a CSV headed `gene` followed by the cell-type labels. Use the CELLECT Ensembl identifiers with their original spelling. Repeated gene identifiers produce a visible warning because the source uses the last score for each repeated identifier.

```sh
java -jar omicsmatic.jar cellect annotate --backend original --chrom 22 \
  --reference reference --specificity KOBS.csv --out chr22-annotations

mkdir -p blocks
for chromosome in $(seq 1 22); do
  java -jar omicsmatic.jar cellect ld-scores --chrom "$chromosome" \
    --reference reference --specificity KOBS.csv --out "blocks/chr$chromosome" || exit 1
done

java -jar omicsmatic.jar cellect prioritize --ld-scores blocks \
  --reference reference --sumstats GWAS.sumstats.gz --out trait-run
```

Each successful chromosome directory contains `results/run.json` and three original LDSC files per cell type and control. The default window extends both flanks of each gene by 100 kb. The release computes LD in a 1 cM window and applies the release's printed SNP list. Each block names the original PLINK, gene-coordinate, chromosome-size and SNP-list digests. Reuse requires 22 complete autosomes from the same expression experiment, with matching reference inputs, cell types and window settings. The all-autosome shortcut accepts `--specificity KOBS.csv --threads N` in place of `--ld-scores blocks`.

The project keeps the original regression table, log and raw field strings in the output. The canonical table columns are `annotation`, `beta`, `beta_se` and `pvalue`. When the original fit yields an undefined coefficient, nonpositive standard error or invalid P value, inspect the warning, the affected annotation and the original LDSC log. Check GWAS coverage, allele alignment and redundant or invariant annotations. A run with no usable estimate is marked `unreportable`. A missing dependency or reference produces `SKIP3`; install or restore the named input and retry with a new output directory. [Technical result handling checks](ORIGINAL-RESULT-STATUS.json)

## Numerical comparison

An independent run of the original CELLECT Snakemake workflow processed the KOBS specificity matrix and the public Pulit waist-to-hip ratio GWAS. The packaged chromosome jobs matched all 792 original files, covering 11 cell-type annotations and one control for each of the 22 autosomes. Comparison included every SNP and every LD value in the 14,284,116 LD-table lines, including headers, plus all 528 M and M_5_50 files. The final package also recomputed all 36 chromosome 22 files and reproduced the full set of 11 ordered cell-type coefficients, standard errors and P values from the independent regression. The public author example matched at every SNP across the three chromosome 22 annotation tables. [Complete numerical comparison](ORIGINAL-PACKAGED.json)

The final package's recovery tests changed one reference identity, altered one real LD-score file, and supplied an incomplete chromosome cache. Each test produced the expected exit code and a recovery instruction in the terminal and warning file. [Packaged recovery checks](ORIGINAL-RECOVERY.json)
