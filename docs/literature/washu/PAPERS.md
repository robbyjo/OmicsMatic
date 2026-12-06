# WashU browser views in the 250-paper review

The source audit found **four articles that used WashU to make genomic views** and a fifth that distributed its processed tracks in a saved session. P089 reported version 54.0.4. The other papers left their browser versions unspecified. The comparisons use that pinned release for all five papers. The Java queries, independent file readers, original browser results and published images have separate measurements. [Full-text audit](PAPERS-SOURCE-ROLES.json) · [Paper measurements](STUDY-COMPARISON.json) · [Original application comparison](ORIGINAL-COMPARISON.json)

## P089 · Lymphoma contact maps

Figure 5b–d shows GM12878 contacts at the DTX1, BCL2 and PAX5–ZCCHC7 loci. The paper names WashU 54.0.4 and links to the GRCh38/MboI 4DN experiment. Its public contact file has a version 8 Hi-C header and a pipeline path in the assembly-name field. The reference chromosome dictionary and accession metadata establish hg38. A separate methods paragraph describes two hg19 datasets for selecting a 4C bait. [Paper and Fig. 5](https://www.nature.com/articles/s41588-023-01561-1/figures/5) · [GM12878 contact map](https://data.4dnucleome.org/files-processed/4DNFI1UEG1HD/) · [WatchDHL source](https://github.com/ForceField17/WatchDHL/tree/0c2acf16705d189007f140e2b210c2b900994892)

| Panel | Published hg38 view, one-based closed | 5 kb raw contact rows with both bin starts inside | Browser rows with both bins overlapping | Finite 5 kb KR rows with both starts inside |
|---|---|---:|---:|---:|
| 5b | chr12:112974640–113249925 | 1,540 | 1,596 | 1,540 |
| 5c | chr18:62993557–63447650 | 4,185 | 4,277 | 0 |
| 5d | chr9:36520268–37655536 | 25,758 | 25,984 | 25,758 |

All genomic keys and unnormalized scores agreed with hictk. The largest relative difference on finite normalized scores was below 1.1 × 10⁻⁷. The original browser displays contacts whose first bin overlaps the left viewport edge. This accounts for the additional 56, 92 and 226 rows in those three windows. Its data loader also fetches flanking regions. The literal GRCh37/GSE63525 DpnII and GSE80820 cohesin HiChIP files were checked separately over the previously published 5 kb GM12878 comparator window at chr9:36950001–37450000. They yielded 4,816 and 4,576 raw contacts, respectively. The released files yielded zero and 4,576 finite KR values. [DpnII deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525) · [HiChIP deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80820)

The three printed heatmaps have red intensity scales spanning 10–200. We located the triangular data area in each original raster and sampled its color at genomic bin-pair centers, excluding diagonal and edge cells. We compared 1, 2, 5 and 10 kb using raw and KR scores. For 5b, the 5 kb KR scores agreed closely with the printed colors (Spearman 0.997). For 5c, 5 kb raw scores gave 0.890, and the 4DN file had no finite KR scores at any tested resolution for this view. For 5d, 10 kb KR gave 0.954. The raster comparisons support the locus-scale patterns. The authors did not deposit the exact session, normalization and grid for each panel. [All 24 configurations](STUDY-COMPARISON.json)

## P126 · Chromatin states at the type 2 diabetes locus

The authors used WashU to display the hg38-lifted, 12-mark, 25-state Roadmap model in 127 reference epigenomes. Extended Data Fig. 6a identifies four mesenchymal tissues. The paper credits UCSC for other chromatin and promoter-contact displays, including Fig. 2b. The tested P126 inputs are the original 127 indexed segmentation files and the official state legend. All 2,874 complete feature intervals, state labels, colors and clipped endpoints agreed with independent tabix queries across the SNP, a 1,200 bp check and a 44 kb view. All 381 coverage records agreed. The original browser showed 2,473 intervals in the exact 44 kb view. [Paper and Extended Data Fig. 6](https://www.nature.com/articles/s41588-024-01947-9/figures/11) · [Official track descriptions and colors](https://egg2.wustl.edu/roadmap/web_portal/imputed.html)

At **rs147287548**, chr7:128323039 on GRCh38, E026 and E025 carried state 13, E049 carried 11 and E023 carried 9. The exact one-base call across the 127 tracks was 97 state 7, 27 state 11, two state 13 and one state 9. In the printed inset, E026 and E025 are solid gold, E049 crosses from lime to gold and E023 crosses from gold to lime and back. The 10 kb scale and E049 boundary locate the inset at approximately chr7:[128322547,128323747) on the source 200 bp grid. All four color sequences matched. The largest transition discrepancy was 0.67 raster pixel. The quantitative figure test reports which row was used to locate the interval. [Inset observations](STUDY-COMPARISON.json) · [Variant record](https://www.ensembl.org/Homo_sapiens/Variation/Explore?v=rs147287548)

## P053 · Alignment of four mammalian motor-cortex genomes

Figure 1e shows aligned human and macaque chromatin contacts, RNA, accessibility and methylation for L2/3 IT neurons across the ETV1–DGKB–AGR3 region. Figure 5h shows FOXP2 and RYR3 across human, macaque, marmoset and mouse. The study portal builds each hub from user-selected species and assays and directly names the hg38-to-rheMac10, hg38-to-calJac4 and hg38-to-mm10 alignment tracks. Its live track files and two complete L2/3 IT accessibility tracks were recovered. [Paper](https://www.nature.com/articles/s41586-023-06819-6) · [Comparative cortex portal](https://epigenome.wustl.edu/BrainComparativeEpigenome/) · [Application source](https://epigenome.wustl.edu/BrainComparativeEpigenome/static/js/main.e525b898.js)

We read all seven printed secondary-genome coordinate labels. We inferred one human interval per panel using the macaque label and its nearby primary alignment block ends, then applied the same interval to the other species. All 2,567 rough blocks agreed with the pinned original JavaScript. Nine fine-scale blocks and all 14,174 gapped columns agreed in independent 2 kb windows near the three named genes. The RYR3 marmoset and mouse display labels matched all four printed endpoints. At FOXP2, the mouse label matched both endpoints and the marmoset display ended 3,845 bp beyond the print. The complete original browser also rendered the genuine human and macaque L2/3 IT ATAC tracks. The archived measurements keep the visible browser labels distinct from the extrema of individual source blocks. The original human view coordinates and saved session were unavailable. [All projections and label differences](STUDY-COMPARISON.json)

## P003 · Chromatin profiles around replication initiation zones

Figure 7f combines Hi-C, initiation zones, replication timing, compartments, SPIN states, transcription and histone tracks in H1 cells. The methods name both WashU and IGV and give the chromosome 2 interval 20,404,583–58,108,703. A separate methods paragraph describes downloading EpiMap bigWigs from a WashU-hosted resource. The authors also used HOMER and R for averaged profiles. The 4DN accession description identifies **4DNFI22FB8HD** as H1 and **4DNFITDBR2LR** as HFFc6. [Paper and Fig. 7](https://www.nature.com/articles/s41586-025-09890-3/figures/7) · [H1 SPIN segmentation](https://data.4dnucleome.org/files-processed/4DNFI22FB8HD/) · [H1 compartment scores](https://data.4dnucleome.org/files-processed/4DNFIOUDCJRH/) · [Authors’ analysis deposit](https://doi.org/10.5281/zenodo.17467184)

The Java interval query reproduced all 25 SPIN intervals and all 1,509 signed 25 kb compartment intervals in the full published viewport. Original WashU rendered the same 25 categorical records and 1,509 numeric records. We separately used the figure’s own nine labeled legend swatches to decode the middle of the printed state band, and measured the signed area of the adjacent compartment profile. The archived 4DN SPIN file agreed with the named color in 558 of 960 covered raster columns. The numeric compartment profile agreed in direction at 919 of 959 columns with nonzero source scores (Spearman 0.930). The deposited H1 segmentation alone therefore only partially recovers the printed band. [Source and figure checks](STUDY-COMPARISON.json)

The authors’ own Zenodo input archive contains a different H1 segmentation, `input_data/SPIN/H1_SPIN_merge.bed`. Its README credits the Ma lab. These 40 intervals cover all 960 tested raster columns and match the published state in 861. The 4DN and author segmentations assign the same state at 550 columns. The archive’s complete February 2022 reoriented compartment bedGraph is byte-identical to 4DNFIOUDCJRH, so the whole-track and figure measurements above apply to that author file as well. [Historical track and figure comparison](STUDY-H1-HISTORICAL.json) · [Original input-data archive](https://zenodo.org/records/17467184/files/input_data.tar.gz)

## P046 · Saved session for a developmental glia atlas

The authors distributed a 35-track hg38 browser session in their data-availability statement. Their saved viewport translates to chr11:[60858809,61088944). The restored session contained four processed PLAC-seq tracks. Original and native indexed queries returned 69 vRG, 66 oRG, 51 OPC and 120 microglial contacts with exact coordinates, order and scores. Requiring both anchors to be visible yields 20, 16, 8 and 30, respectively. The authors identify the session as a public atlas and give no corresponding printed figure. [Article](https://www.nature.com/articles/s41586-026-10987-6) · [Original saved session](https://shen-ijones.s3.us-west-1.amazonaws.com/NH_Final_Brower/eg-session-w0V39y_qR-fedd6750-1956-11f0-b3b4-fffa1c45cca7.json) · [Indexed track comparison](NATIVE-CONTACT-INDEXED.json)

## Reproduction and recovery

Each original source has a URL, size, SHA-256, GCS object generation and full-generation readback. The `restore` array contains the exact `gcloud storage cp` command. Use the reference filenames in the manifest. The archive contains public original inputs. Replays use an analyst-selected private output directory. [Source locks and restore commands](STUDY-REFERENCES.json) · [Command guide](README.md)

```sh
python study_materials.py "$REFS" metadata
python study_materials.py "$REFS" roadmap
python study_materials.py "$REFS" 4dn
python study_materials.py "$REFS" geo
python study_materials.py "$REFS" comparative
python study_materials.py "$REFS" cortex
python study_materials.py "$REFS" P046
python study_materials.py "$REFS" H1
python study_materials.py "$REFS" H1-archive
python study_states.py "$REFS" "$STUDY_DIR/states" "$JAR"
python study_inset.py "$REFS" "$STUDY_DIR/inset.json"
python study_contacts.py "$REFS" "$STUDY_DIR/contacts" "$JAR"
python study_h1.py "$REFS" "$STUDY_DIR/h1" "$JAR"
python study_historical.py "$REFS" "$STUDY_DIR/h1-historical.json"
python study_hubs.py "$REFS" "$STUDY_DIR/hubs"
python study_session.py "$REFS" "$STUDY_DIR/session" "$JAR"
python study_align.py "$REFS" "$STUDY_DIR/alignments" "$JAR" "$NODE" "$SOURCE_ORACLE" "$ORIGINAL_FRONTEND"
```

Use hictkpy 1.3.0 for the independent contact matrices, pysam 0.23.3 for tabix, PyMuPDF 1.25.5 for original PDF layers and Pillow/NumPy/SciPy for pixels and ranks. The `study_*.py` programs and source projection oracle are in the literature tools directory. The browser guide describes the original renderer, runtime and input contracts. The aggregate records name each actual producer. [Study programs](../../../tools/literature/washu/) · [Exact original browser revision](https://github.com/lidaof/eg-react/tree/97a18543afb410c8b03785a37bd22c88082a45e9)
