# ColabFold in the 250-paper review

Four papers explicitly name ColabFold in their methods. P028 and P232 provide human structural observations that can be checked against deposited coordinates or published confidence measurements. P017 used ColabFold for a protein catalogue and P026 reported version 1.5.2 for its protein-complex analysis. Both are recorded at the literature level. A fifth paper, P052, cites the ColabFold method at the point where it describes extracting structures from AlphaFold2 predictions. Its text leaves the software used to generate those predictions unconfirmed. All 250 archived article XMLs were checked against their frozen SHA-256 values. [Article and paragraph provenance](PAPERS-SOURCE-ROLES.json)

## P028 · Human apoB100

The authors predicted three overlapping fragments of the 4,563-residue apoB precursor using AlphaFold2 through ColabFold. The fragments cover residues 1–1,820, 1,681–3,500 and 3,361–4,563, with 140 residues in each overlap. For each fragment they selected the less compact of the two highest-ranking predictions. The paper leaves the ColabFold version and the selected rank for each fragment unspecified. Its PDB entries contain subsequent molecular-dynamics and cryo-EM refinements. The two full deposited models each have 4,526 observed Cα positions, spanning precursor residues 38–4,563. The truncated model has 3,715, all coincident with the primary model at the stored coordinate precision. The source sequence includes the 27-residue signal peptide. [Paper](https://www.nature.com/articles/s41586-024-08467-w) · [Primary model 9EA7](https://www.rcsb.org/structure/9EA7) · [Alternative model 9EAG](https://www.rcsb.org/structure/9EAG) · [Truncated model 9E9R](https://www.rcsb.org/structure/9E9R)

The authors released five tables of PhoX crosslinks and the code used to analyze them. The small- and large-particle samples contain 350 and 358 pairs, respectively, with 262 shared and 446 distinct pairs overall. We retained the reported residue identifiers throughout, including a 768→141 pair that maps to Lys→Val in both the authors’ and UniProt’s precursor sequences. All other pairs have two lysine endpoints. [Versioned author code and measurements](https://github.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/tree/9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391) · [UniProt P04114](https://www.uniprot.org/uniprotkb/P04114/entry)

| Measured outcome | Result |
|---|---:|
| Primary-model distances that reproduce the authors’ 0.1 Å precision | 446 / 446 |
| Alternative-model distances that reproduce that precision | 21 / 446 |
| Median and maximum absolute alternative-model discrepancy | 0.733 Å and 4.41 Å |
| Pairs with both Cα coordinates present in the truncated deposit | 284 / 446 |
| Cα RMSD between the complete primary and alternative refinements | 10.8 Å across 4,526 positions |

The paper also states that 848 distinct lysine pairs in apoB100 are within 20 Å. All 356 lysines have Cα coordinates in both full deposits. The native calculation checked all 63,190 possible pairs in each model and recovered **848** in the primary and **865** in the alternative, with 822 shared. This geometric denominator includes lysines regardless of whether a crosslink was observed. [Results for both models](STUDY-COMPARISON.json)

For Supplementary Fig. 2E the authors retained the 145 shared pairs with mean spectral count ≥20 and used the shorter distance from their two models. Their table gives **88/145 within 20 Å** and **132/145 within 50 Å**, reproducing the paper’s approximate 60% and above-90% figures. Recalculating from the two deposited models gives **86/145** and **132/145**, respectively. Both full deposits list only citation and citation-author revisions after their first release. The available sources do not explain the alternative-model discrepancies. The reported distances and the calculated classifications are both retained. [Numerical comparison](STUDY-COMPARISON.json) · [Supplementary information](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839476.1/41586_2024_8467_MOESM1_ESM.pdf)

Extended Data Fig. 5d preserves the rank-one predicted aligned error (PAE) images for all three ColabFold fragments. We sampled 32,761 pixels per panel on a regular grid and calibrated each against its adjacent 0–30 Å color scale. Near-diagonal median estimates were 3.79, 4.89 and 3.04 Å. Estimates at separations of at least half the matrix width were 28.9, 28.5 and 27.9 Å. These are measurements from rendered pixels, with several residues contributing to each pixel in the printed image. The published code repository and supplements contain no ranked ColabFold coordinate files, numerical PAE arrays or per-residue pLDDT files. The B factors in these cryo-EM refinements are distinct from the historical prediction confidence. [Figure calibration and accepted pixels](STUDY-P028-PAE.json) · [Published figure](https://www.nature.com/articles/s41586-024-08467-w/figures/9)

## P232 · Human JAG1 and NOTCH2

The study used ColabFold 1.5.5 with MMseqs2 and AF2 to model the human JAG1 C2–EGF3 region bound to human NOTCH2 EGF8–12. The authors report pTM **0.777** and interface pTM **0.795** for Fig. 4D. Applying the multimer weighting to those rounded numbers gives 0.7914. The data-availability statement points to membrane-expression measurements, and the pinned author repository contains scripts for the assay. The original complex coordinates, rank files, MSA and unrounded confidence arrays were unavailable there and in the paper supplements. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339624/) · [Versioned repository](https://github.com/tris-10/JAG1-Membrane-Expression-Assay/tree/f7d75684b291b0619ed77d46099f04511c374914)

Table S4 reports a second ColabFold analysis of JAG1 folding. Its eight cysteine-to-tryptophan variants and wild-type pTM values were recovered directly from the original table.

| JAG1 | WT | C234W | C238W | C245W | C251W | C253W | C262W | C271W | C284W |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Published pTM | 0.665 | 0.686 | 0.666 | 0.666 | 0.584 | 0.584 | 0.640 | 0.653 | 0.589 |

The first three variants exceed the wild-type value at the authors’ printed precision. A 0.001 score difference between rounded values supplies no estimate of model uncertainty. [Table S4, PDF page 14](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339624.1/mmc1.pdf#page=14)

The results paragraph calls the comparison crystal a NOTCH2 complex. The methods and the actual 5UK5 deposit identify **rat NOTCH1** in chain A and **rat JAG1** in chain B. Human apo JAG1 is available in 4CBZ chains A and B. The Cα distances from Trp167 to Gln182 and Arg184 are 5.82 and 5.23 Å in human chain A and agree within 0.003 Å in human chain B. The experimental 5UK5 Jagged1 construct carries five deposited substitutions, including Q182R. Its Arg182 therefore reflects an engineered reference residue. The human 4CBZ copies retain Gln182. We measured all 28 pairwise Cα separations among the eight positions highlighted in Fig. 4D–G in each of those three chains. This checks the local reference geometry. Neither crystal contains the paper’s predicted human complex. [4CBZ](https://www.rcsb.org/structure/4CBZ) · [5UK5](https://www.rcsb.org/structure/5UK5)

A global sequence alignment followed by a proper rigid-body fit gave 0.806 Å RMSD for the two human apo copies over 252 observed Cα positions. The human apo-to-rat bound JAG1 comparison gave 5.70 Å over 289 observed aligned positions, 278 with identical parent residue identity. The original rat structure explicitly designates nine modified lysines (MLY) with parent LYS. The comparison used their available Cα coordinates. These two reference comparisons have different inputs from the historical human JAG1–NOTCH2 alignment in Fig. 4. [Coordinate measurements, mappings and fitting rule](STUDY-COMPARISON.json)

Across both papers, the packaged Java commands checked eight distance tables containing 127,802 ordered pair requests. Every coordinate identifier, present amino acid and missing-position call agreed with the independent source reader. The largest absolute Cα distance difference was 5.69 × 10⁻¹⁴ Å. All four rigid fits agreed on every one of 8,782 residuals to within 9.73 × 10⁻¹³ Å. [Packaged comparisons and exact producer](STUDY-COMPARISON.json)

### Fresh prediction of the 496-residue human complex

ColabFold 1.5.5 processed a newly assembled 37,799-record alignment for human JAG1 residues 34–334 and human NOTCH2 residues 298–492. This run used one multimer-v3 model, seed 0, one recycle, up to eight cluster and 16 extra sequences, and no templates or relaxation. Its pTM was **0.20**, interface pTM **0.15**, and mean pLDDT **21.0**. The paper reported 0.777 and 0.795 for the two TM measures. Its exact historical alignment, run configuration and predicted coordinates remain unavailable. [Fresh prediction receipt](STUDY-P232-PREDICTION.json)

We compared sequence-aligned Cα atoms with the deposited rat JAG1–NOTCH1 crystal structure 5UK5. Fitting each chain separately gave RMSDs of 45.5 Å for 301 ligand positions and 38.0 Å for 191 receptor positions. Fitting the ligand and measuring the held-out receptor gave 45.3 Å. Among 57,491 comparable interchain residue pairs, the human prediction had 707 Cα contacts within 8 Å, the rat structure had 60, and none were shared. The low confidence and large structural differences leave this fresh model unsuitable for inferring the interface. The experimental comparison spans species, receptor paralogs and the five substitutions in the deposited rat ligand. [Mapping, confidence and independent fit](STUDY-P232-PREDICTION.json) · [Rat crystal structure](https://www.rcsb.org/structure/5UK5)

## Reproduction and recovery

The reference manifest records 26 unmodified public inputs, 66,344,897 bytes, including all five coordinate entries, the original figures and the authors’ exact code revisions and numeric tables. Every input has a SHA-256, an immutable GCS generation and a full-generation readback. Use each entry’s `restore` command to reconstruct the original file under its recorded name. The study driver retains per-pair and per-residue results in the chosen analysis directory and writes the compact report to `aggregate.json`. The independent comparison uses Biopython 1.85, NumPy 1.26.4 and SciPy 1.13.1. The PDF checks use PyMuPDF 1.25.5. [Reference and restore commands](STUDY-REFERENCES.json) · [Study programs](../../../tools/literature/colabfold/)

```sh
python study_materials.py "$REFS" sources.json
python study_models.py "$REFS" "$STUDY_DIR/coordinates" --jar "$JAR"
python study_pae_figure.py "$REFS/P028.pdf" "$STUDY_DIR/printed-pae.json"
python study_complex.py --refs "$REFS" --pdb "$PDB" --scores "$SCORES" --a3m "$A3M" --jar "$JAR" --prediction-jar-sha256 "$PRODUCER_SHA256" --out "$STUDY_DIR/fresh-fit"
```
