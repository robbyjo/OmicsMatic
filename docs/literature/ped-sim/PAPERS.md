# Ped-sim in the 250-paper review

Two studies name ped-sim. P078 used it to simulate biological relatives for Figure 3b. P025 used the resulting relationship distributions as a comparison for three ancient DNA pairs in Extended Data Fig. 2. Its citation alongside “Ped-sim” points directly to P078. The P025 statement occurs in a figure caption, outside the methods-paragraph extraction. We verified the XML hashes and searched all 250 full texts, including captions and references. [P078 article](https://doi.org/10.1038/s41588-023-01582-w) · [P025 Extended Data Fig. 2](https://www.nature.com/articles/s41586-024-08420-x/figures/6) · [Corpus screen and evidence hashes](SOURCE-ROLES.json)

## P078 simulation and study inputs

P078 simulated autosomal IBD sharing through six degrees of relatedness. Supplementary Note 8 specifies 100 pairs per relationship class, the Bhérer sex-specific maps across the 22 autosomes and the Campbell crossover-interference model. The ancestral simulations span degrees one to four. The simulations connected through full siblings span degrees one to six. The alternate first-degree placements are parent–offspring and full siblings, and second-degree placements include grandparent–grandchild and aunt/uncle–niece/nephew. The empirical ancient pairs in Figure 3a were analyzed separately with ancIBD. [Supplementary Note 8, PDF pages 24–25](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=24) · [Previous empirical Figure 3a analysis](../ancibd/P078.md)

**Version discrepancy.** The article’s Code availability gives v1.4, Supplementary Note 8 gives v1.0.6, and the saved output for three simulation commands gives v1.1.16 (8 February 2021). All three commands name `refined_mf.simmap` and `interfere/nu_p_campbell.tsv`. They simulate transmissions without an input VCF. Their seeds were printed by the executable. The wrapper command supplies no seed argument. The exact executable used for the other classes remains undetermined. [Code availability](https://doi.org/10.1038/s41588-023-01582-w) · [Publication-era notebook with saved command output](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/pedsim/run_pedsim.ipynb)

| Saved run | Pedigree parameter file | Assigned seed | Founders the executable would need for optional VCF output |
| --- | --- | ---: | ---: |
| Parent–offspring | `par/ibd/parent.def` | 3,075,670,188 | 300 |
| Full siblings | `par/ibd/sib.def` | 3,038,461,378 | 200 |
| Sixth degree through full siblings | `par/ibd/av5.def` | 1,933,301,268 | 700 |

The 2023 publication-era repository exposes the run, postprocessing and plotting notebooks. The `.def` family definitions, original per-replicate `.seg` files, filtered per-class tables and the authors’ chromosome HDF5 marker arrays referenced by those commands are absent from that tree. The study’s Zenodo deposit contains the empirical ancient IBD segments. Exact historical replay of all ten simulated classes requires the missing original files, per-class seeds, and corresponding simulator build. The notebook output and source worksheet independently establish the following pair identities. [Repository at publication](https://github.com/hringbauer/ancIBD/tree/96cba990b29fde5b0e2a8275a05463a34e86e898) · [Zenodo deposit](https://doi.org/10.5281/zenodo.8417049)

## Released pair coordinates

Table2_3b contains 901 uniquely identified simulated pairs. Each of the nine non-parent classes contains replicate numbers 1 through 100. The plotting code selects a single parent row (`[1:2]`), takes every other ancestral summary row (`[::2]`), and uses every designated full-sibling and avuncular row. The notebook loads half-sibling output separately and omits it from the final figure and exported table. Its export message records 901 pairs. [Figure 3 source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM6_ESM.xlsx) · [Original plotting and export notebook](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/figs/plot_ibd_scatter.ipynb)

| Source worksheet label | Pair prefix | First and second simulated person suffixes | Rows |
| --- | --- | --- | ---: |
| Full Sib | sib | g2-b1-i1 → g2-b2-i1 | 100 |
| Uncle/Aunt | av1 | g2-b2-i1 → g3-b1-i1 | 100 |
| Via Full Sib Deg. 3 | av2 | g2-b2-i1 → g4-b1-i1 | 100 |
| Via Full Sib Deg. 4 | av3 | g2-b2-i1 → g5-b1-i1 | 100 |
| Via Full Sib Deg. 5 | av3 | g2-b2-i1 → g6-b1-i1 | 100 |
| Via Full Sib Deg. 6 | av5 | g2-b2-i1 → g7-b1-i1 | 100 |
| Parent | par | g2-b1-i1 → g3-b1-i1 | 1 |
| Great Parent | gp1 | g1-b1-i1 → g3-b1-i1 | 100 |
| Ancestral Deg. 3 | gp2 | g1-b1-i1 → g4-b1-i1 | 100 |
| Ancestral Deg. 4 | gp3 | g1-b1-i1 → g5-b1-i1 | 100 |

“Great Parent” is the authors’ label for the two-generation ancestral pairing (grandparent). Both degree-four and degree-five full-sibling lines have literal `av3` identifiers in the deposited workbook. The second person’s generation distinguishes them. The plotted ancestral triangle and full-sibling-path circle also distinguish pedigrees of the same degree. [Complete class and row checks](STUDY-FIGURES.json)

## Counts, map, and filtering

The plotting function uses the two worksheet fields `sum_IBD>12` and `n_IBD>12`. The summary function explicitly uses strict thresholds of 8, 12, 16 and 20 cM. The manuscript caption also uses the phrase “at least 12 cM”; the source comparator is strictly greater. For full siblings, the processing notebook first joins consecutive records for the same ordered pair and chromosome where the next physical start equals the previous end plus one. This can join IBD1 and IBD2 intervals. The other filtered class calls use the default of no merging. [Postprocessing notebook](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/pedsim/process_pedsim.ipynb) · [Imported pair-summary implementation](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/package/ancIBD/IO/ind_ibd.py)

The filtered path clamps genetic endpoints to the first and last 1240k AADR v54.1 marker positions for each chromosome, removes zero-width intervals, and linearly interpolates fractional zero-based marker indices. The literal implementation stores the clipped genetic width in `LengthM` and uses the original lower-case `lengthM` for the density denominator, cutoff and sum. A joined segment’s lower-case length is recomputed when it is merged. The index difference divided by segment length in cM must exceed 220 and the segment must exceed 4 cM before reporting-bin thresholds are applied. The maximum reported length is calculated from the first reporting bin (>8 cM). Note 8 says whole-chromosome segments on chromosomes 19 and 22 fail the density filter. It gives 3,346.3 cM for the sex-averaged Bhérer map and 3,537.0 cM for the empirical deCODE map. [Supplementary Note 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=24) · [Processing notebook](https://github.com/hringbauer/ancIBD/blob/96cba990b29fde5b0e2a8275a05463a34e86e898/notebook/pedsim/process_pedsim.ipynb)

## What the two published figures show

**The original paper’s source worksheet differs from its Figure 3b.** For the same parent pair `par100_g2-b1-i1` / `par100_g3-b1-i1`, the worksheet gives **22 segments and 3,346.298892 cM**. The authors’ saved filtered notebook row gives **20 segments and 3,174.062140 cM**, a difference of 172.236752 cM. Both give the same maximum segment (261.713366 cM). In the published P078 figure, the isolated blue triangle spans approximately 3,157–3,200 cM and 19.56–20.24 segments, which identifies the filtered result. Each of the five saved marker-filtered grandparent examples also landed on visible marks in P078 at a one-point tolerance. Their worksheet rows have different length totals, and the saved unfiltered examples also differ from the worksheet. The other rows require original class-level outputs for an exact filtered replay. [Published Figure 3b, page 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/PMC10786714.1.pdf#page=4) · [Per-example coordinates and figure measurements](STUDY-FIGURES.json)

**P025 used the worksheet distribution as its reference.** At all 901 P078 worksheet coordinates, a colored or dark mark occurs within 0.5 PDF points in P025 Extended Data Fig. 2. The isolated parent triangle spans approximately 3,325–3,372 cM and 21.60–22.42 segments and agrees with the worksheet. All 100 full-sibling coordinates align in P025. Eighteen of those 100 align in P078 at the same tolerance. Across all classes, 579/901 worksheet coordinates align in P078. Using one-point and two-point tolerances raises the P078 counts to 612 and 651. The independently calibrated axes and shifted-coordinate controls are in the report. In dense clusters, the procedure detects marks shared by multiple coordinates and cannot identify an individual simulation by its pixel. [P025 Extended Data Fig. 2, PDF page 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839475.1/PMC11839475.1.pdf#page=12) · [Source-coordinate and offset checks](STUDY-FIGURES.json)

P025 subtracts expected background IBD under a homogeneous population with effective size 299.7 from the empirical Ranis and Zlatý kůň observations before displaying them with these simulated relationships. Its Supplementary Information describes a separate msprime/tskit analysis for evaluating a demographic method. The ped-sim figure establishes use of the reference distribution. The available records do not identify a fresh P025 ped-sim run or version. [Primary caption and methods](https://www.nature.com/articles/s41586-024-08420-x/figures/6) · [Supplementary Information §§7–8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839475.1/41586_2024_8420_MOESM1_ESM.pdf#page=49)

## Reproduce

The two reference receipts give exact immutable GCS generations, checksums, byte counts and restore commands for all ten source inputs. The figure script uses Python 3 and PyMuPDF 1.26.5. It verifies its byte-sensitive inputs and opens the result as a new file. Restore the objects into the same empty directory, then run the comparison. [P078 reference generations](P078-REFERENCES.json) · [P025 reference generations](P025-REFERENCES.json)

```bash
python3 tools/literature/ped-sim/study_figure.py /path/to/restored-sources figure-report.json
python3 tools/literature/ped-sim/study_roles.py /path/to/250/xml-cache source-roles.json
```
