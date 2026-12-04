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

## Human craniofacial development

The authors inferred spatial signaling from Stereo-seq and Visium expression. Figure 6d shows predicted PDGF activity in a midcaudal section. Figure 7b ranks predicted recipient populations and pathways for neuronal signaling, and Figure 7c maps NRG and PTN directionality. The authors also used tradeSeq downstream to rank genes associated with pathway activation. Reproducing those panels requires the corresponding section, annotations and downstream plotting or target-gene analysis. [Paper](https://doi.org/10.1038/s41588-026-02748-y) · [Direction-field plots](https://github.com/TBouderlique/human_face_development/tree/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts) · [Downstream gene analysis](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/pipeline_commot/downstream_deg.py)

The authors’ portal supplies the processed section `C01939A4` with 41,442 spots and 25,417 genes. The published object stores spot positions in packed bin identifiers. The preparation script checks the source SHA-256 and decodes those identifiers into coordinate pairs on the observed 50-unit grid. The inverse log-transformed expression sums to 10,000 per spot. Run the following from the repository root after restoring the input. [Public section](https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/2026_Erickson_Gerstein_Galimullina/StereoSeq/C01939A4.h5ad) · [Section checks](literature/commot/SECTION.json) · [GCS restore command](literature/commot/REFERENCE-GCS.json) · [Stereopy identifier encoding](https://github.com/STOmics/Stereopy/blob/3985f46d8a0411af76612b3a2519a8a530243b43/stereo/io/reader.py#L1473)

```sh
python3 tools/literature/commot/prepare_face_section.py --source C01939A4.h5ad --out prepared
java -jar omicsmatic.jar commot --input prepared/C01939A4-spatial.h5ad \
  --distance 500 --min-cell-pct 0.05 --out C01939A4-communication
```

The authors’ preprocessing notebook names C01939A4. Their example pathway-overlay script selects C01939B2. Supplementary Table 3 lists C01939A4 in its section-level comparison of spatial gene modules. The checked paper and code leave its identity relative to the published COMMOT figure panels unresolved. [Preprocessing](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/01_preprocessing_for_commot.ipynb) · [Overlay sample selection](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/05_cmt_sig_overlaid_on_cts/run_multiple_pathways.sh) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/41588_2026_2748_MOESM4_ESM.xlsx)

## Human metabolic dysfunction-associated steatotic liver disease

**Original Visium analysis skipped.** The study used COMMOT 0.0.3 for spatial communication. Its methods describe the settings as defaults. The corresponding 14 scripts and notebooks in the authors’ GitHub repository match the Zenodo release by byte size and MD5. Their source code contains no COMMOT invocation. To repeat the analysis, obtain the original sections, coordinate units, radius, expression preparation, ligand–receptor list and filter settings from the authors. The CellPhoneDB permutation and expression thresholds in the same paragraph apply to their separate single-cell analysis. [Paper and methods](https://doi.org/10.1038/s41588-025-02407-8) · [Authors’ repository](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/tree/85767ada483db0d326477b7b3d5d8d355426664b) · [Archived code](https://doi.org/10.5281/zenodo.17192831)

OMIX lists all 35 spatial samples under controlled accession `OMIX010136-02`. Its data request page and the contact listed on the HMSMA download page are the routes for requesting access. The HMSMA atlas offers public visualization. Clicking a filename in its download catalog displays the authors’ controlled-access notice. [OMIX access request](https://ngdc.cncb.ac.cn/omix/release/OMIX010136) · [HMSMA downloads and access contact](https://db.genomics.cn/stomics/hmsma/download/) · [Public spatial viewer](https://db.genomics.cn/stomics/hmsma/stomics/)

## Upstream runtime check

On the four-spot example from the release, both ligand–receptor matrices had one nonzero edge from spot 0 to spot 2. The values were 0.600000000000005 for the receptor complex and 0.9000000000039632 for the single receptor. The pathway and overall totals both equaled 1.5000000000039682. All sender and receiver totals agreed with the corresponding matrix sums. The Linux environment uses Python 3.7.12. The craniofacial authors specified Python 3.7.16, and the tested runtime matched their COMMOT, AnnData, Scanpy, NumPy, SciPy and POT versions. [Published release](https://pypi.org/project/commot/0.0.3/) · [Authors’ package versions](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/commot.yml)

## Reproduce the full craniofacial section

Restore `C01939A4.h5ad` with the generation-specific command and run the study replay using the isolated COMMOT Python interpreter. It prepares every spot, runs the original solver independently and compares all transport matrices and per-spot sender and receiver totals against the packaged command. Both solvers compute distances on the full section. [Reference recovery](literature/commot/REFERENCE-GCS.json) · [Replay script](../tools/literature/commot/replay_full_section.sh)

```sh
bash tools/literature/commot/replay_full_section.sh C01939A4.h5ad omicsmatic.jar \
  ~/.local/opt/omicsmatic/commot/0.0.3/bin/python new-section-run
```
