# ggtree in three published studies

P235 provides two complete printed human mucin phylogenies and an association panel. The study comparison checks their displayed annotations and reproduces a separate MUC5B tree using public sequences from 44 of the study donors. P041 supports an aggregate comparison of its published mitochondrial figure. P037 documents a software use. [Comparison](STUDY-COMPARISON.json) · [Source audit](PAPERS-SOURCE-ROLES.json)

## P235 · Human mucin gene trees

Plender and colleagues visualized phylogenies with ggtree 3.2.1. Their Methods print R 1.4.2 and assign tree estimation to IQ-TREE 1.6.12. They selected noncoding sequence with reference to linkage disequilibrium, aligned sequences, manually removed misaligned regions and used 1,000 bootstrap replicates. Figures 1A and 2A depict MUC5AC and MUC5B from 206 human haplotypes with chimpanzee as the outgroup. The figure captions describe roughly 27 and 26.5 kb respectively. The authors also report 24.6 kb for MUC5B in the Results. Across the article and 21 supplementary tables we found assembly accessions, group summaries, variant statistics and the published figures. An original Newick tree, manually curated alignment and plotting script are unavailable in those deposits. [Article and figures](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) · [Tables S1–S21](https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx)

**The published tree drawing repeats across two panels.** An affine registration of the MUC5AC tree in Figures 1A and 5D used alternating quarters of the image for fitting. In the withheld quarters, 385 of 466 candidate feature pairs agreed within three pixels at seven pixels per PDF point. Over the entire tree crop, 99.998% of Fig. 1A ink lay within one PDF point of Fig. 5D ink, and 99.53% agreed in the reverse direction. The 95th-percentile distance in each direction was 0.286 points. The crop includes the branches, tip marks and asterisks. [Figure registration, calibrated bounds and thresholds](STUDY-COMPARISON.json)

**The source heatmap contains 18 printed squared correlations.** Figure 5D gives six GWAS SNPs across H1, H2 and H3. One of these six also occurs in Table S4. Its three full-precision values, 0.898649, 0.561159 and 0.131274 for rs28729516, round to the displayed 0.90, 0.56 and 0.13. The complete 18-value matrix passed both packaged renderers against direct ggtree 3.2.1 using a three-group display with unit branches and an unresolved root. [Figure 5D and Table S4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/#fig5)

**The coloured print strips have limited row resolution.** At 206 equally spaced positions, the MUC5B haplogroup strip yields H1 = 37 and H2 = 169, matching the authors. The MUC5AC strips in Figures 1A and 5D agree at 205 of 206 positions. Their counts are 104/75/27 and 105/74/27 respectively, compared with the paper’s 103/78/25. In Figure 5D a quarter-row shift changes 52 or 48 of the 1,236 sampled SNP colours, depending on direction. Only three of 18 haplogroup–colour correlations round to the published PLINK values. The image lacks donor pairing and the overlapping colour marks obscure boundaries. Rendering all 1,236 sampled values against direct ggtree checks their plotted order, fill and geometry. This reconstruction uses ordinal row IDs and leaves relationships within each colour band unresolved. Use the figure’s printed statistics for study-specific LD. [Numerical sensitivity and plotting comparisons](STUDY-COMPARISON.json)

**An independently constructed MUC5B tree uses genuine study-overlap haplotypes.** Coauthor Timofey Prodanov’s later Locityper v3 archive supplies MUC5B alleles for a 39,106-bp GRCh38 reference interval. Joining the released sequence IDs to P235 Table S1 identifies 44 of 47 HPRC donors, with 88 phased haplotypes across five superpopulations. Eight published aliases share a sequence with another haplotype. We computed all 3,160 global edit distances among the 80 distinct study sequences, expanded them to 3,828 labeled pairs and applied average linkage to edit distance divided by the longer allele length. This full-locus tree uses a different interval, estimator and donor set from the 206-haplotype historical phylogeny. An independent average-linkage calculation in R reproduces 3,805 of the 3,828 pairwise tree distances within 1e-12. The other 23 differ by at most 0.0000342 in normalized-distance units. On the same supplied tree, both packaged renderers reproduce direct ggtree for all 175 nodes, 350 branch segments and 176 numeric annotation cells. The annotation columns are sequence GC fraction and length relative to the longest study allele. [Public locus release](https://doi.org/10.5281/zenodo.14861498) · [Full study comparison](STUDY-COMPARISON.json)

## P041 · Australian mitochondrial lineages

Supplementary Note 7 states that the authors used ggtree to visualize the mitochondrial tree and compared the result with PhyloTree. The passage appears on printed page 24, PDF page 25, and gives no ggtree version. Four already-published aggregate markers in Extended Data Fig. 10 read approximately 30.81 and 18.15 ka for P3, 28.49 ka for N13 and 23.95 ka for Q2. Seven time-axis ticks calibrate the measurement. Corresponding estimates in the publisher PDF and standalone JPEG differ by at most 13.2 years. Marker width gives approximately 1.01 ka of graphical reading uncertainty in the higher-resolution image. These are readings of the released figure. The historical tree and individual mitochondrial records were outside this public comparison. [Supplementary Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf) · [Extended Data Fig. 10](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/) · [Figure measurements](../treeannotator/STUDY-COMPARISON.json)

## P037 · Published methods

The Methods explicitly identify ggtree 3.2.1 for visualizing the already inferred and rooted microbial phylogeny. P037 contributes a methods attribution. Numerical validation for this feature uses the human data and figures described above. [Article methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764277/)

## Reproduce the human controls

Restore the original source files under their recorded names using their generation-specific locations. The Locityper records are the complete original `db/loci/MUC5B/{haplotypes.fa.gz,discarded_haplotypes.txt,ref.bed}` members of the CC BY 4.0 public archive. Keep the local `Locityper-MUC5B-` prefix from the receipt. The study scripts use Python 3.12, PyMuPDF 1.25.5, NumPy, SciPy, OpenCV, OpenPyXL, Pillow and edlib 1.3.9.post1. Point `R_GGTREE` at an installation of ggtree 3.2.1. Use a fresh working directory for each set of inputs. The accession-level distances, tree and figures are research outputs and belong in the approved study workspace. [Reference generations](STUDY-REFERENCES.json) · [Command guide](README.md)

```sh
mkdir -p "$STUDY_WORK"
python3 tools/literature/ggtree/study_figures.py \
  --refs "$REFS" --work "$STUDY_WORK" --out "$STUDY_WORK/figures.json" \
  --p041-reader tools/literature/treeannotator/study_figure.py
python3 tools/literature/ggtree/study_haplotypes.py \
  --refs "$REFS" --work "$STUDY_WORK/hprc" --threads 4 --out "$STUDY_WORK/hprc.json"
python3 tools/literature/ggtree/study_compare.py \
  --work "$STUDY_WORK" --jar "$JAR" --rscript "$R_GGTREE" --out "$STUDY_WORK/comparison.json"
```
