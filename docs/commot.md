# Spatial cell–cell signaling with COMMOT

The `commot` command uses COMMOT 0.0.3 to estimate ligand–receptor transport between spatially located cells or spots. The result contains a directed, weighted spot-by-spot matrix for each ligand–receptor pair, pathway sums, and sent and received totals per spot. Each run uses one tissue section. [COMMOT release](https://pypi.org/project/commot/0.0.3/)

## Run a section

```sh
java -jar omicsmatic.jar commot \
  --input section.h5ad --spatial-key spatial --distance 500 \
  --min-cell-pct 0.05 --database-name cellchat --out section-communication
```

Supply normalized, nonnegative expression in `AnnData.X`, unique gene symbols in `var_names`, unique spot identifiers in `obs_names` and the physical coordinates in the selected `obsm` slot. The radius uses the units of those coordinates. The example’s radius of 500 comes from the human facial Stereo-seq authors’ code. Select a radius appropriate to the sampling geometry of another section. [Craniofacial analysis script](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/pipeline_commot/commot_stereoseq.py)

The default input is the release’s 1,199-row human CellChat secreted-signaling table. COMMOT filters pairs by the expression fraction, allows heteromeric complexes, and calculates pathway sums. To use another table, supply `--ligrec pairs.tsv` with tab-separated columns `ligand`, `receptor`, `pathway` and an optional fourth column `signaling_type`. The `--database-name` value identifies the result keys in the AnnData file.

Under `results/`, `augmented.h5ad` contains the full matrices, `sender.tsv` and `receiver.tsv` contain spot totals, and `matrices.tsv` summarizes the matrices. The run records the filtered pair list in `ligand-receptors.tsv` and the settings and package versions in `runtime.json`. The private Linux runtime is available at `~/.local/opt/omicsmatic/commot/0.0.3/bin/python`. Use `--python` to select a matching installation on another machine.

**Warnings and required actions.** Exit 3 records a skipped analysis when the requested interpreter or compatible COMMOT installation is unavailable. Supply a working Python environment with COMMOT 0.0.3. Exit 2 reports invalid input or a failed analysis. Check `WARNINGS.md` and `commot.log`, correct the indicated problem and rerun in a new output directory. For a run with no transport, check the coordinate units, radius, gene symbols and coexpression. A ligand–receptor pair listed in multiple pathways contributes to its first listed pathway under this release.

## Calculate sender and receiver directions

Use the transport matrix from a completed section run. For the craniofacial study’s top-five-neighbor setting, the following command returns PDGF and PTN sender and receiver vectors for each spot.

```sh
java -jar omicsmatic.jar commot-direction --input C01939A4-communication/results/augmented.h5ad \
  --database-name cellchat --pathway PDGF --pathway PTN --k 5 --out C01939A4-directions
```

Use `--ligand RSPO3 --receptor LGR6` for the liver study pair or `--total` for aggregate signaling. Use the database name recorded in the original transport run. The command writes vector components in input spot order to `results/directions.tsv`. The direction uses up to `k` strongest connections and the vector length reflects transport across all connections. Self-edges can contribute transport while yielding a zero vector. All 11,248 vector components in the four targeted liver comparisons matched both the original COMMOT calculation and a separate numerical check. [Command qualification](literature/commot/DIRECTION-PACKAGE.json) · [Liver vector comparisons](literature/commot/LIVER-DIRECTIONS.json)

## Human craniofacial development

The authors inferred spatial signaling from Stereo-seq and Visium expression. Figure 6d shows predicted PDGF activity in a midcaudal section. Figure 7b ranks predicted recipient populations and pathways for neuronal signaling, and Figure 7c maps NRG and PTN directionality. The authors also used tradeSeq downstream to rank genes associated with pathway activation. Reproducing those panels requires the corresponding section, annotations and downstream plotting or target-gene analysis. [Paper](https://doi.org/10.1038/s41588-026-02748-y) · [Direction-field plots](https://github.com/TBouderlique/human_face_development/tree/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts) · [Downstream gene analysis](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/pipeline_commot/downstream_deg.py)

The authors’ portal supplies the processed section `C01939A4` with 41,442 spots and 25,417 genes. The published object stores spot positions in packed bin identifiers. The preparation script checks the source SHA-256 and decodes those identifiers into coordinate pairs on the observed 50-unit grid. The inverse log-transformed expression sums to 10,000 per spot. Run the following from the repository root after restoring the input. [Public section](https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/2026_Erickson_Gerstein_Galimullina/StereoSeq/C01939A4.h5ad) · [Section checks](literature/commot/SECTION.json) · [GCS restore command](literature/commot/REFERENCE-GCS.json) · [Stereopy identifier encoding](https://github.com/STOmics/Stereopy/blob/3985f46d8a0411af76612b3a2519a8a530243b43/stereo/io/reader.py#L1473)

```sh
python3 tools/literature/commot/prepare_face_section.py --source C01939A4.h5ad --out prepared
java -jar omicsmatic.jar commot --input prepared/C01939A4-spatial.h5ad \
  --distance 500 --min-cell-pct 0.05 --out C01939A4-communication
```

The packaged command and a direct run of COMMOT 0.0.3 retained 34 ligand–receptor pairs across eight pathways in C01939A4. On 41,442 spots and 25,417 genes, all 43 transport matrices agreed at every entry, including 24,618,708 nonzero entries. The largest difference between spot totals was 2.14 × 10⁻¹⁴. With the authors’ choice of five neighbors, all 1,326,144 sender and receiver direction components matched both the original package and an independent calculation exactly. The filtered pathways were BMP, IGF, MK, PDGF, PERIOSTIN, PTN, SEMA3 and SPP1. NRG did not pass the filter in this section. [Transport comparison](literature/commot/FULL-SECTION.json) · [Direction comparison](literature/commot/FULL-DIRECTIONS.json) · [Recover the complete vectors](literature/commot/FULL-DIRECTION-GCS.json)

The authors’ preprocessing notebook names C01939A4. Their example pathway-overlay script selects C01939B2. Supplementary Table 3 lists C01939A4 in its section-level comparison of spatial gene modules. The paper and code provide no explicit specimen-to-panel crosswalk. The Figure 7c tissue and cell-type comparisons below support two section assignments. [Preprocessing](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/01_preprocessing_for_commot.ipynb) · [Overlay sample selection](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts/run_multiple_pathways.sh) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/41588_2026_2748_MOESM4_ESM.xlsx)

Figure 7b ranks predicted recipient populations for neuronal signaling. In descending order, the first ten are PRCs, glia, interneurons, epithelia, neural progenitors, FOX⁺ mesenchyme, erythrocytes, melanocytes, perivascular cells and EBF⁺ mesenchyme. The corresponding pathway ranking is MK, PTN, IGF, NRG, ncWNT, PDGF, SEMA3, BMP, GRN and VEGF. Measuring the vector bars against their axis ticks gives approximate scores of 20.2 for the highest-ranked recipient (PRCs) and 127 for the highest-ranked pathway (MK). The source record gives measurements for all 20 bars. The archived scripts leave the pooling of samples and the denominator for these scores unresolved. For C01939A4, the deposited `obs['labels']` contains 4,285 spots labeled `neruons` and 16,370 labeled `mesenchyme`. That column does not distinguish FOX⁺ and EBF⁺ mesenchyme. [Figure 7, PDF page 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/PMC13649600.1.pdf#page=12) · [Plotted ranks and measured bars](literature/commot/SOURCE-ROLES.json) · [Archived study code](https://doi.org/10.5281/zenodo.21825224)

Run `python tools/literature/commot/check_rank_figure.py` with pypdf installed to recover the 20 scores from the original PDF. The script verifies the published file’s SHA-256 and measures the filled bar rectangles on PDF page 12. It calibrates each height to the vertical span between the lowest and highest labeled axis ticks. Use `--pdf FILE` to check a local copy. [Figure verification script](../tools/literature/commot/check_rank_figure.py)

For the pathway overlays, the authors called `communication_direction` with `k=5`. The example displays sender vectors on a grid at density 0.6 and scale 0.00003, normalizing lengths by their 99.5th percentile. It transfers the labels by spot ID, collapses labels containing `mesen`, and plots selected cell types. Figure 7c specifically marks FOX⁺ mesenchyme. Its NRG and PTN maps embed arrows and colored tissue together as raster images, so their spot-level vector coordinates cannot be read from the PDF. Identical figure colors and cell assignments would require the annotation used for that panel. [Overlay code and parameters](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts/plt_commot_signals_overlaid_on_celltypes.py#L287-L346)

### Which sections appear in Figure 7c?

The printed NRG map most closely matches **C01939B2**, and the PTN map most closely matches **C01939A4**. Across all eight deposited sections, both candidates ranked first at each of four ink thresholds, with and without affine alignment. The authors’ example overlay script selects C01939B2 for every pathway. The publication supplies no specimen key for these panels. [Published Figure 7, PDF page 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/PMC13649600.1.pdf#page=12) · [Deposited sections](https://adameykolab.hifo.meduniwien.ac.at/cellxgene/filecrawl.html) · [Example overlay batch](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts/run_multiple_pathways.sh)

| Printed panel | Best section | Tissue intersection over union, affine alignment | Best competing section | Color and deposited cell-type correlations at fixed alignment |
| --- | --- | --- | --- | --- |
| NRG | C01939B2 | 0.963–0.970 | A02989E1, 0.865–0.873 | Mesenchyme 0.758, osteogenic 0.569 |
| PTN | C01939A4 | 0.827–0.857 | C01939B2, 0.739–0.776 | Neurons 0.953, chondrocytes 0.695, osteogenic 0.654, mesenchyme 0.331 |

The color check fixed each section’s position using its outline, then compared the authors’ six named colors with the corresponding deposited cell types in spatial tiles. Two NRG colors and four PTN colors had enough tissue coverage. The remaining colors were too sparse for a correlation. Cropping, scaling and overplotted arrows can affect both checks. The public annotations also pool mesenchymal subtypes. Figure 7b’s contributing specimens and score calculation remain unassigned. The Figure 7c comparisons identify candidate tissue sections for a signaling analysis. Recovering the published arrows still requires the historical numerical results or a comparable registered rendering. [Measurements and source-range checksums](literature/commot/FIGURE-7C-OUTLINES.json) · [Authors’ cell-color mapping](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts/plt_commot_signals_overlaid_on_celltypes.py#L287-L346)

The following commands extract the two embedded rasters from the checksum-verified PDF, then read the deposited spot identifiers and category labels by HTTP range. The comparison records the ETag, size, byte ranges and SHA-256 values for every section. The extraction used pypdf 6.21.4, Pillow 13.0.0 and NumPy 2.3.5. The comparison used OpenCV 4.7.0, NumPy 1.21.6, h5py 3.8.0 and requests 2.28.2. The commands may use separate Python environments. [Panel comparison script](../tools/literature/commot/check_section_outlines.py)

```sh
python tools/literature/commot/check_section_outlines.py extract --out figure-7c-panels.npz
python tools/literature/commot/check_section_outlines.py compare --panels figure-7c-panels.npz --out figure-7c-outlines.json
```

## Human metabolic dysfunction-associated steatotic liver disease

The authors present RSPO3–LGR6 signaling in two advanced-fibrosis (F3) MASH biopsies. Figure 6g shows sender arrows, and Extended Data Figure 5e shows receiver arrows. Their public source workbooks contain RSPO3 and LGR6 expression and Visium array row and column coordinates for 805 spots from MASH-3096 and 601 from MASH-9136. These values support a targeted comparison of the two genes’ spatial distributions. The workbooks omit the authors’ numerical sender and receiver vectors and the full section expression matrices. Array row and column numbers also need a documented conversion before interpreting distances in physical units. [Figure 6g source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695644.1/41588_2025_2407_MOESM10_ESM.xlsx) · [Extended Data Figure 5e source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695644.1/41588_2025_2407_MOESM16_ESM.xlsx)

The Figure 6g and Extended Data Figure 5e worksheets give identical expression values and array coordinates for both biopsies. We ran a targeted test on the published spot counts with RSPO3–LGR6 as the only ligand–receptor pair. The two radii below are in Visium nearest-neighbor spacings on the array lattice. The minimum expression fraction was zero so both biopsies could be evaluated. At a 5% filter LGR6 would exclude the pair in MASH-3096 (38 of 805 spots positive) and retain it in MASH-9136 (37 of 601 positive). [Public maps and targeted comparisons](literature/commot/LIVER-MAPS.json) · [Recovery](literature/commot/LIVER-REFERENCE-GCS.json)

| Biopsy | Spots | Radius (neighbor spacings) | Directed edges | Sending spots | Receiving spots |
| --- | ---: | ---: | ---: | ---: | ---: |
| MASH-3096 | 805 | 1.25 | 44 | 33 | 21 |
| MASH-3096 | 805 | 2.25 | 116 | 63 | 33 |
| MASH-9136 | 601 | 1.25 | 39 | 24 | 23 |
| MASH-9136 | 601 | 2.25 | 103 | 51 | 36 |

In all four comparisons the adapter and a direct run of COMMOT 0.0.3 agreed exactly on transport values and spot-level sent and received totals. Independent checks verified ligand expression at each edge’s origin, receptor expression at its destination, and distance within the selected radius. The public expression maps locate the pair in the biopsies. Full-transcriptome competition among pairs and the authors’ plotted arrow coordinates remain unresolved.

**Full-transcriptome Visium rerun skipped.** The study used COMMOT 0.0.3 for spatial communication. Its methods describe the settings as defaults. The corresponding 14 scripts and notebooks in the authors’ GitHub repository match the Zenodo release by byte size and MD5. Their source code contains no COMMOT invocation. To repeat the analysis, obtain the original sections, coordinate units, radius, expression preparation, ligand–receptor list and filter settings from the authors. The CellPhoneDB permutation and expression thresholds in the same paragraph apply to their separate single-cell analysis. [Paper and methods](https://doi.org/10.1038/s41588-025-02407-8) · [Authors’ repository](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/tree/85767ada483db0d326477b7b3d5d8d355426664b) · [Archived code](https://doi.org/10.5281/zenodo.17192831)

OMIX lists all 35 spatial samples under controlled accession `OMIX010136-02`. Its data request page and the contact listed on the HMSMA download page are the routes for requesting access. The HMSMA atlas offers public visualization. Clicking a filename in its download catalog displays the authors’ controlled-access notice. [OMIX access request](https://ngdc.cncb.ac.cn/omix/release/OMIX010136) · [HMSMA downloads and access contact](https://db.genomics.cn/stomics/hmsma/download/) · [Public spatial viewer](https://db.genomics.cn/stomics/hmsma/stomics/)

## Upstream runtime check

On the four-spot example from the release, both ligand–receptor matrices had one nonzero edge from spot 0 to spot 2. The values were 0.600000000000005 for the receptor complex and 0.9000000000039632 for the single receptor. The pathway and overall totals both equaled 1.5000000000039682. All sender and receiver totals agreed with the corresponding matrix sums. The Linux environment uses Python 3.7.12. The craniofacial authors specified Python 3.7.16, and the tested runtime matched their COMMOT, AnnData, Scanpy, NumPy, SciPy and POT versions. [Published release](https://pypi.org/project/commot/0.0.3/) · [Authors’ package versions](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/commot.yml)

## Reproduce the full craniofacial section

Restore `C01939A4.h5ad` with the generation-specific command and run the study replay using the isolated COMMOT Python interpreter. It prepares every spot, runs the original solver independently and compares all transport matrices and per-spot sender and receiver totals against the packaged command. Both solvers compute distances on the full section. [Reference recovery](literature/commot/REFERENCE-GCS.json) · [Replay script](../tools/literature/commot/replay_full_section.sh)

```sh
bash tools/literature/commot/replay_full_section.sh C01939A4.h5ad omicsmatic.jar \
  ~/.local/opt/omicsmatic/commot/0.0.3/bin/python new-section-run
```
