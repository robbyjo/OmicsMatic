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
