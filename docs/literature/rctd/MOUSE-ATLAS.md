# Mouse brain Slide-seq mapping in P055

**Modified RCTD fitting remains pending.** The authors describe an OSQP optimizer, Rcpp implementations of two fitting loops, ridge preselection, regional references and a likelihood-based confidence score. Their linked repository points to ordinary spacexr. The first author’s three public RCTD branches use quadprog. The alternate atlas `figures` branch contains code to analyze the finished confidence maps. A refit needs the versioned modified solver or executable workflow, regional model inputs and its options. [Study methods](https://www.nature.com/articles/s41586-023-06818-7) · [Author source audit](MOUSE-SOURCE.json) · [Figure code](https://github.com/MacoskoLab/brain-atlas/blob/fed9a9ee177a9720aa34d06faa7f3eadf0895b94/figures/main_figures/D13_Cortex.forExport.Rmd)

## Deposited confidence scores

The 101 sections contain 4,833,773 bead rows, 1,937 cluster columns and 204,160,977 stored confidence scores. A confidence score is a cell type’s share of appearances in well-fitting pairs. The paper’s Figure 1 caption uses a strict cutoff above 0.3. On the per-puck matrices this retains 833,408 bead–cluster assignments on 806,777 distinct bead rows. At the inclusive boundary there are 862,596 assignments on 831,871 rows. These counts have specified denominators. The manuscript separately describes mapping across more than 1.7 million beads. [Per-puck counts](MOUSE-ATLAS.json) · [Author downloads](https://docs.braincelldata.org/downloads/)

On section 1 the original Matrix Market release and the lab viewer agreed on zero status and confidence classification for every one of 84,071,611 bead–cluster pairs. The largest score difference was 0.000000503 between the exported decimal scores and the viewer’s float32 values. All 1,937 labels agreed in order. The two publications also agreed on the anatomical region of every bead when their two representations of a missing region were recognized. [Independent viewer comparison](MOUSE-VIEWER.json)

| Figure | Cell type | All arrays with a confident bead | All confident beads | Caption arrays | Caption beads |
| --- | --- | ---: | ---: | ---: | ---: |
| 1e | Ex_Rorb_Ptpn20 | 64 | 3,203 | 35 | 3,140 |
| 1f | Ex_Ebf2_Iigp1_1 | 6 | 88 | 2 | 84 |
| 1g | SerEx_Fev_A2m | 19 | 235 | 6 | 201 |
| 1h | Inh_Nrk_Kctd16 | 31 | 4,934 | 25 | 4,918 |

Requiring at least 9, 10 or 11 confident beads of the corresponding cell type per array recovers all eight caption numbers. The matching lower bounds were identified from the released data. The caption specifies the bead confidence threshold and leaves the minimum array count unspecified. [Caption comparison with all matching lower bounds](MOUSE-FIGURE-COUNTS.json)

## Cortical radial depth in Figure 1b

The authors’ global QS matrix reproduced the per-puck strict-confidence counts, including all four caption comparisons. Applying the authors’ Figure 1b integration rules to their deposited cortical depths yielded 42 neuronal types and 22,572 bead–type depth observations. The median radial depth ranged from 0.160 for the top cluster to 0.945 for the bottom cluster. All 42 rows occupied the expected positions. At position 33 the printed label is `Ex_ezf2_Sebox` and the deposited cluster is `Ex_Fezf2_Sebox`. The remaining 41 labels match literally. The comparison covers cell selection, spatial depth summaries and ordering. The deposited depths already incorporate the authors’ cortical geometry. [Reconstructed summaries](MOUSE-CORTEX.json) · [Publisher figure labels](MOUSE-PUBLISHED-FIGURE.json) · [Published PDF](https://www.nature.com/articles/s41586-023-06818-7.pdf)

## Reproduction

All eight input references are in `gs://fhs-data/joehanes/omicsmatic/references/rctd/P055-mouse-brain-v1/`. Each record provides a generation-pinned restore command, byte size, MD5, SHA-256 and CRC32C. The viewer snapshot also contains the original lab bucket’s 1,940 object generations and checksums. [Matrix release and viewer snapshot](MOUSE-REFERENCE-GCS.json) · [Global maps and depth inputs](MOUSE-CORTEX-GCS.json) · [Open-access publisher PDF](MOUSE-PAPER-GCS.json)

Restore the referenced files to `data/`. Run from the repository root with fresh output paths. The matrix and viewer checks used Python 3.12, NumPy 1.26.4 and numcodecs 0.16.3. The figure-label check uses pypdf.

```sh
python tools/literature/rctd/mouse_maps.py data/Mapping_Matrices.tar.gz atlas.json
python tools/literature/rctd/mouse_viewer.py compare data/Mapping_Matrices.tar.gz data/viewer-puck-1.zip viewer.json
python tools/literature/rctd/mouse_figure_counts.py PMC10719111.xml.gz atlas.json figure-counts.json
python tools/literature/rctd/mouse_figure_labels.py data/P055-article.pdf paper-labels.json
```

The cortical-depth calculation uses the deposited bead depths, the two global QS objects, the excitatory-cell integration and the cell-type annotation file. Download the pinned `D13_Cortex.forExport.Rmd` from the author link above. The script checks its SHA-256 and reads the authors’ original integration rules. The QS files were read with qs 0.27.3 under the project’s R 4.2.3 profile, using RApiSerialize 0.1.4 and stringfish 0.16.0. Building qs 0.27.3 with the host’s R 4.6.2 failed because that R version removed C API functions used by qs. Select the compatible R executable and library for this step.

```sh
Rscript --vanilla tools/literature/rctd/mouse_cortex.R data D13_Cortex.forExport.Rmd paper-labels.json docs/literature/rctd/MOUSE-CORTEX-GCS.json cortex.json
```
