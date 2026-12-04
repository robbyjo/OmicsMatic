# Stereopy in the facial and adrenal atlases

## Warnings and required actions

The original craniofacial tissue GEF archive was unavailable. The authors' public bin-50 H5AD supports checks of retained counts and coordinates. Replaying their initial bin-30 conversion or checking molecules within a bin requires the original tissue GEF. [Facial study deposit](https://doi.org/10.5061/dryad.7m0cfxq8t)

The adrenal study released tissue GEM counts and separately segmented cell H5ADs. A tissue bin and a segmented cell represent different observations. Comparing a bin-40 output with a deposited cell-level matrix would mix the two resolutions. [Adrenal GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253852)

## How the authors used Stereopy

| Study | Inputs and operations |
| --- | --- |
| Facial development, P094 | SAW performed mapping, counting and segmentation. Stereopy converted spatial expression to H5AD. The methods report 0.12.1. The notebook reads eight tissue GEFs at bin sizes 30 and 50, takes a raw checkpoint and writes AnnData. Its environment specifies Stereopy 1.5.1 with GEFpy 1.1.20. CellTypist annotation and COMMOT signaling followed conversion. [Paper](https://doi.org/10.1038/s41588-026-02748-y) · [Notebook](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/00_Reading_the_file.ipynb) · [Environment](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/st.yml) |
| Adrenal tissue, P117 | The paper specifies Stereopy 1.1.0, SAW-prepared tissue GEF at bin size 40, segmented-cell expression, AnnData and an upstream R script to create Seurat objects. The notebook covers nine bin sizes from 20 to 60 on three chips and records QC, raw checkpoints and Seurat-flavor conversion. Two segmented branches begin from intermediate H5AD and one begins from adjusted cell GEF. [Paper](https://doi.org/10.1038/s41588-026-02737-1) · [Notebook](https://gitlab.com/MaksimovDenis/adrenalglandscatlas/-/blob/5eb548cf9eaa330819fe6441bebefdacbb2dfbf1/Adrenal2/StereoSeq/DataConversion_to_Seurat_h5.ipynb) |

The source review checked all 250 frozen full texts. The two matching methods paragraphs, their checksums and the interpretations used here are available in the [source record](literature/stereopy/SOURCE-ROLES.json).

## What the published facial matrix establishes

The C01939A4 atlas contains 32,841,794 nonzero spot–gene pairs across 41,442 bin-50 spots and 25,417 genes. For each spot, reversing the logarithm and dividing by its smallest nonzero value yielded integers. Their sum lay within the deposited pre-filter library total, and doubling their sum would exceed that total in every spot. This fixes the integer scale under the authors' count normalization. Applying the forward normalization reproduced every stored value to a maximum absolute error of 8.89 × 10⁻¹⁶. Mitochondrial totals agreed in all 41,442 spots. [Full count check](literature/stereopy/FACE-COUNTS.json)

The matrix retained 73,530,498 molecules. At 32,381 spots it accounted for the complete deposited library count. The remaining 9,061 spots had a combined difference of 14,215 molecules and 10,462 spot–gene detections. Their identities and positions cannot be recovered from the filtered matrix. [Published H5AD](https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/2026_Erickson_Gerstein_Galimullina/StereoSeq/C01939A4.h5ad)

For a same-resolution comparison we selected 512 evenly spaced atlas rows, including both endpoints, and re-encoded the recovered counts at the observed bin origins with the upstream GEF writer. The two original Stereopy versions read this size-50 GEF using the notebook's raw checkpoint. After matching spot and gene identifiers, both versions reproduced all 409,755 nonzero pairs, all 918,493 molecules, all 512 coordinate pairs and every raw-checkpoint count. The versions returned different spot orders. [Comparison](literature/stereopy/FACE-DIRECT.json) · [Count recovery program](../tools/literature/stereopy/face_counts.py) · [GEF preparation](../tools/literature/stereopy/face_gef.py) · [Independent comparison](../tools/literature/stereopy/compare_face.py)

## Reference recovery

The original facial H5AD and two source-derived comparison inputs have verified, immutable GCS generations. The three adrenal tissue GEMs and GSM8874478 segmented H5AD have complete byte-count and SHA-256 readbacks. Use the destination path appropriate to your analysis when restoring a reference. [Original facial section](literature/commot/REFERENCE-GCS.json) · [Facial comparison references](literature/stereopy/FACE-REFERENCE-GCS.json) · [Adrenal original references](literature/stereopy/ADRENAL-REFERENCE-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/stereopy/facial-bin50-excerpt-v1/counts/retained-bin50-excerpt.gem.gz#1796410302579507' retained-bin50-excerpt.gem.gz
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/stereopy/facial-bin50-excerpt-v1/data-derived/face-bin50.gef#1796410312376875' face-bin50.gef
```

## Running the conversions

The native Java command reads plain or gzip-compressed tissue GEM and writes a sparse Matrix Market count matrix with spot and gene tables. It implements the default 1.1.0 tissue-binning rules. In the public facial excerpt, the native output and both packaged upstream profiles matched all 409,755 retained spot–gene counts and every coordinate. The upstream outputs also preserved the raw checkpoint. [Packaged comparison](literature/stereopy/FACE-PACKAGED.json)

```sh
java -jar omicsmatic.jar stereopy-bin-gem --input tissue.gem.gz --bin-size 40 --out new-bin40
java -jar omicsmatic.jar stereopy-convert --input tissue.gef --format gef --version 1.1.0 --bin-size 40 --cal-qc --raw-checkpoint --flavor seurat --python /path/to/python --out new-tissue
java -jar omicsmatic.jar stereopy-convert --input adjusted.cellbin.gef --format gef --version 1.1.0 --bin-type cell_bins --flavor seurat --python /path/to/python --out new-cells
```

The adrenal notebook invokes `docs/source/_static/h5ad2rds.R` by filename. The Python 1.1.0 tag contains a differently named `annh5ad2rds.R` that failed on the public cell-bin file. For the named script we pinned the last upstream change to that path before the notebook appeared. Its exact SHA-256 is `509cf94a0aca7065533476d4389410b97ca86788e50a144bfc823a71c9ac0565`. The paper does not specify the authors' R script commit. [Named upstream R script](https://github.com/STOmics/Stereopy/blob/562aa735af849ef3753a38acd701a91ef78969ca/docs/source/_static/h5ad2rds.R) · [Study notebook](https://gitlab.com/MaksimovDenis/adrenalglandscatlas/-/blob/5eb548cf9eaa330819fe6441bebefdacbb2dfbf1/Adrenal2/StereoSeq/DataConversion_to_Seurat_h5.ipynb)

```sh
curl -fL https://raw.githubusercontent.com/STOmics/Stereopy/562aa735af849ef3753a38acd701a91ef78969ca/docs/source/_static/h5ad2rds.R -o h5ad2rds.R
java -jar omicsmatic.jar stereopy-seurat --input section.h5ad --script h5ad2rds.R --rscript /path/to/Rscript --out new-seurat
```

**If conversion is skipped**, inspect `WARNINGS.md` in the output directory. Select the required Python or R environment and rerun in a new directory. The R command validates the script digest before execution. The tested R environment used R 4.3.3, Seurat 4.4.0, SeuratObject 4.1.4, SeuratDisk 0.0.0.9021 and Bioconductor rhdf5 2.46.1. The original script’s dependencies also include dplyr, rjson, ggplot2, argparser, hdf5r and stringr. The OmicsMatic runtime report uses jsonlite.

The public adrenal cell file yielded a Seurat object with 147,301 cells, 30,048 genes and 22,558,910 molecules. All 13,344,526 nonzero counts, the ordered cell and gene axes, 294,602 coordinate values and six deposited metadata fields agreed with the original H5AD. The directly invoked upstream script and the packaged command produced identical count and assay-data matrices. This input contains no tissue image. Five controls covered missing or mismatched scripts, a missing R executable, an incompatible R environment and an invalid H5AD. [Complete comparison](literature/stereopy/ADRENAL-RDS.json) · [Runtime and controls](literature/stereopy/RDS-QUALIFICATION.json)

A Linux x86-64 installation can be restored using the exact package lock. The dedicated host's working installation is `~/.local/opt/omicsmatic/stereopy-seurat/4.4.0/bin/Rscript`. The same complete RDS comparison passed after reinstalling the locked packages at this location. [Runtime lock](../tools/literature/stereopy/seurat-linux-64.explicit.txt)

```sh
micromamba create -y -p "$HOME/.local/opt/omicsmatic/stereopy-seurat/4.4.0" --file tools/literature/stereopy/seurat-linux-64.explicit.txt
```

**Stereopy 0.12.1 requires a raw checkpoint for AnnData conversion.** Add `--raw-checkpoint` when using this release. Without it the command returns exit 2, displays the original exception and writes the required flag to `WARNINGS.md`. The successful repeat reproduced both the matrix and its raw counts. [Warning and positive control](literature/stereopy/CHECKPOINT-WARNING.json)

**GEF integrity warning.** Stereopy 1.1.0 with GEFpy 1.1.1 returned erroneous expression counts on a segmented GEF and erroneous primary gene identifiers on a legacy tissue GEF. The adapter checks segmented cell–gene counts and available source tissue gene identifiers before publishing an H5AD. An inconsistent result produces an error and a warning file. Use the validated GEFpy 1.1.20 profile for those 1.1.0 conversions. For a dynamically generated bin without a stored gene table, inspect the explicitly unverified gene-axis status in `runtime.json`. [Java safeguards and source comparison](literature/stereopy/JAVA-QUALIFICATION.json)

The final public adrenal RDS is available at GCS generation `1796411558760151`, with 76,690,670 bytes and SHA-256 `18992fdbb8ae9123132a94e2472743a1c4a436b905ca1cfe2ab4088ff209d8cf`. The permanent Linux R runtime keeps the pinned converter at `share/omicsmatic/h5ad2rds.R` under its installation prefix. [Full generation readback](literature/stereopy/RDS-REFERENCE-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/stereopy/adrenal-seurat-v1/section.rds#1796411558760151' GSM8874478.section.rds
```

## Whole adrenal tissue comparison

All three original GEO tissue GEMs were binned at the paper's size 40. An independent SQL aggregation, direct Stereopy 1.1.0, the packaged Stereopy command and native Java agreed on every occupied bin, gene identifier, coordinate and nonzero count. The direct and packaged AnnData paths also agreed with the independent per-bin QC and raw-count checks. The final qualified JAR repeated both full conversions on GSM8874478. [Study comparisons, package identities and recovery commands](literature/stereopy/ADRENAL-STUDY.json)

| GEO sample | Occupied bins | Genes | Nonzero bin–gene pairs | Molecules |
| --- | ---: | ---: | ---: | ---: |
| GSM8874476 | 73,989 | 31,269 | 81,929,933 | 172,684,692 |
| GSM8874477 | 74,336 | 29,850 | 76,901,737 | 173,729,096 |
| GSM8874478 | 120,272 | 29,813 | 53,538,980 | 102,756,352 |
| **Across sections** | **268,597** | | **212,370,650** | **449,170,140** |

Three independently restorable Linux Python profiles are available at `~/.local/opt/omicsmatic/stereopy/VERSION/bin/python` for versions 0.12.1, 1.1.0 and 1.5.1. Each permanent installation reproduced original H5AD counts, coordinate and identifier axes, annotations and checkpoint behavior on a version-appropriate input. [Restoration procedure and verification](literature/stereopy/UPSTREAM-DEPLOYMENT.json) · [Source and dependency pins](literature/stereopy/UPSTREAM-RUNTIMES.json)
