# HDP in two mutational-signature studies

The review located two uses of the `hdp` R package in the 250 archived articles. P036 extracted treatment-associated mutational signatures from normal tissues. P146 extracted signatures on phylogenetic branches of skin biopsies. P146 also describes a separate Dirichlet-process method for clustering variant allele fractions. [Full-text audit](PAPERS-SOURCE-ROLES.json) · [P036](https://doi.org/10.1038/s41586-025-09792-4) · [P146](https://doi.org/10.1038/s41588-023-01545-1)

## P036 — assigning signatures to individual mutations

Supplementary Table 4 supplies 16 single-base substitution signatures across 96 contexts for 168 tissue specimens, seven indel signatures across 83 contexts for 168 specimens, and six doublet signatures across 78 contexts for 91 specimens. Supplementary Table 3 supplies 16 signature probabilities for each of 157,429 single-base substitutions. Its 18,040 indels have no reported probabilities. OmicsMatic and the authors’ Figure 5 notebook agreed on all 258,048 values computed from the displayed SBS exposures and profiles, with maximum absolute error of 6.67 × 10⁻¹⁶. [Original data and measurements](STUDY-COMPARISON.json) · [Authors’ notebook](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/analyses/selection/figure5_2.ipynb)

**The published mutation-level probabilities use an additional denominator.** The 16 probabilities sum to between 0.842390 and 0.999998 per mutation. Comparing their raw values with the displayed profiles alone gives a maximum difference of 0.0707754. Dividing the published values by their row sum reproduced all 2,518,864 conditional probabilities within 6.67 × 10⁻¹⁶. For an independent check on the raw probabilities, we inferred one unassigned profile value per context from the positive remainder of the published sample exposure. Each of 96 contexts used the sample with the largest remainder, breaking ties by sample label. All contexts had an eligible sample. The inferred profile summed to one within 8.1 × 10⁻¹⁴. With those 96 sample–context pairs excluded, the model predicted 2,495,424 raw probabilities on 155,964 mutations in 14,325 other sample–context pairs, with a maximum error of 1.58 × 10⁻¹⁴. This profile is a reconstruction from observed data. [Validation code](../../../tools/literature/hdp/study_p036.py) · [Aggregate comparison](STUDY-COMPARISON.json)

The authors report 100 independent chains and patient and tissue layers. The paper names SBS92 as a prior. The deposited R script loads nine SBS priors and omits SBS92. It adds the prior count to its initial cluster setting when activating the model. For SBS, indels and doublets respectively, the paper gives initial settings of 25, 30 and 30, while the deposited script passes 33, 58 and 57 to activation. The paper gives doublet burn-in of 50,000 and prior weight 20,000, while the script sets 100,000 and 50,000. The paper and source agree on SBS burn-in of 500,000, 100 posterior draws spaced 2,000 sweeps apart, and SBS prior weight 1,000. [Study methods](https://doi.org/10.1038/s41586-025-09792-4) · [Deposited extractor](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/signatures/HDP_extractor.R)

We rebuilt the preactivation state with the authors’ code, reference priors and all 157,429 released SBS calls. This yields 156 samples, 21 patients, 16 tissues, 204 process nodes, nine frozen priors and 194 nodes to activate. We verified the full rounded pseudocount vector for each prior. The original prior-initialization RNG state was unavailable, so we recorded seed 1. Running the original sampler directly and through the packaged command from this state produced identical values in all 15 slots of both chains, using seeds 666 and 1,332, three burn-in sweeps, four draws and spacing two. These short chains validate source-compatible execution. The original 100-chain fit and its posterior were unavailable for direct comparison. [Short-chain reconstruction](../../../tools/literature/hdp/study_p036_sampler.R) · [Package and runtime](WORKFLOW.md)

## P146 — psoriasis, psoralen and ultraviolet signatures

The authors released an R workspace with 20 original `hdpSampleChain` objects. It contains 103,301 mutations from 152 phylogenetic branches across 16 patients. Each chain contains 100 posterior draws after 100,000 burn-in sweeps, with spacing 2,000 and three concentration updates. The hierarchy contains 182 process nodes, including 12 frozen COSMIC prior nodes. The authors specify 10,000 pseudocounts per prior. Extracting all 2,000 stored draws with the original `hdp` 0.1.5 and merge cosine 0.9 reproduced all 2,224 category and node component means exactly through the packaged command. The Java posterior summary agreed with the original on all 6,672 means and interval endpoints to within 6.67 × 10⁻¹⁶, with identical draw counts. [Study workspace and scripts](https://github.com/Solafsson/somaticPsoriasis/tree/98bd7ff8f1afc777962c4fe411b8e49eb6acf868/07_signature_extraction) · [Numerical checks](STUDY-COMPARISON.json)

**The saved-chain result covers a different analysis set from the published figure.** It extracts seven signatures plus the unassigned component. Extended Data Fig. 2 supplies ten spectra. Only 63 of the 152 branch labels occur among the 1,139 published clone identifiers. Branch profiles and adjusted clone burdens are distinct quantities. A one-to-one assignment maximizing total cosine across the two collections gives cosines of 0.998945 for psoralens, 0.998795 for SBS2 and 0.989847 for SBS13. All eight assignments are reported, including weaker matches. [Published spectra](https://pmc-oa-opendata.s3.amazonaws.com/PMC10632143.1/41588_2023_1545_MOESM10_ESM.txt) · [Complete comparison](STUDY-COMPARISON.json)

The psoralen spectrum in Supplementary Table 5 agrees with the Mendeley spectrum across all 96 categories within 2.78 × 10⁻¹⁷. The Extended Data Fig. 2 version differs in every category at a threshold of 10⁻¹², with maximum absolute difference 0.00715017 and cosine 0.999150. The 1,139 clones in Extended Data Fig. 3 match Fig. 2a and all corresponding Supplementary Table 3 rows on 11 numeric burden fields within 1.82 × 10⁻¹². Table 3 contains 57 additional clones. The Mendeley burden table shares 343 clone identifiers with Extended Data Fig. 3 and agrees exactly on their 3,773 values. Using all 1,139 Extended Data Fig. 3 clones and the summed adjusted burden as denominator gives SBS7b at 80.0108% and SBS7c at 0.14695%. [Paper and supplements](https://doi.org/10.1038/s41588-023-01545-1) · [Mendeley data v1](https://doi.org/10.17632/phvh82vd9g.1)

## Reproduce the checks

Work in a private analysis directory. Set `REF` to a new or empty input directory, `RESULT` to an existing private output directory and `JAR` to the qualified OmicsMatic JAR. Run from the repository root. `R40` and `LIB40` identify R 4.0.5 and its installed original `hdp` library for fresh priors. `RS` and `LIB` identify the verified R and library for extracting existing chains. The restoration helper verifies SHA-256 for the original publications, study code and data, including two retrieved members of the 350 MB Mendeley archive. Study-level outputs stay in the selected directory. [Exact generations and sources](STUDY-REFERENCES.json) · [Runtime instructions](ORIGINAL.md)

```sh
D=tools/literature/hdp
python3 "$D/study_references.py" --refs "$REF" --restore docs/literature/hdp/STUDY-REFERENCES.json
python3 "$D/study_p036.py" prepare --workbook "$REF/41586_2025_9792_MOESM3_ESM.xlsx" \
  --notebook "$REF/P036-figure5_2.ipynb" --out "$RESULT/p036-prepared"
python3 "$D/study_p036.py" compare --prepared "$RESULT/p036-prepared" \
  --notebook "$REF/P036-figure5_2.ipynb" --jar "$JAR" --out "$RESULT/p036-attribute"
R_LIBS_USER="$LIB40" PATH="$(dirname "$R40"):$PATH" "$R40" --vanilla "$D/study_p036_sampler.R" \
  "$RESULT/p036-prepared" "$REF/P036-HDP_extractor.R" "$REF/P036-COSMIC_v3.4_SBS_GRCh38.nanos.txt" \
  "$REF/P036-patient_tissue_layer.tsv" "$RESULT/p036-direct"
S="$RESULT/p036-direct"
java -jar "$JAR" hdp sample-original --state "$S/reconstructed-state.rds" --categories "$S/categories.tsv" \
  --nodes "$S/nodes.tsv" --chains "$S/chains.tsv" --burnin 3 --space 2 --draws 4 --cpiter 3 \
  --initial-clusters 33 --rscript "$R40" --r-library "$LIB40" --out "$RESULT/p036-sampled"
R_LIBS_USER="$LIB" "$RS" --vanilla "$D/study_p146.R" "$REF/P146-workspace.RData" "$RESULT/p146-direct"
T="$RESULT/p146-direct"
java -jar "$JAR" hdp extract-original --posterior "$T/author-chains.rds" --categories "$T/categories.tsv" \
  --nodes "$T/nodes.tsv" --cos-merge 0.9 --rscript "$RS" --r-library "$LIB" --out "$RESULT/p146-extracted"
java -jar "$JAR" hdp summarize --category-counts "$RESULT/p146-extracted/category-counts.tsv.gz" \
  --dp-counts "$RESULT/p146-extracted/dp-counts.tsv.gz" --out "$RESULT/p146-summary"
python3 "$D/study_compare.py" --references "$REF" --p036-attribute "$RESULT/p036-attribute" \
  --p036-direct "$S" --p036-sampled "$RESULT/p036-sampled" --p146-direct "$T" \
  --p146-extract "$RESULT/p146-extracted" --p146-summary "$RESULT/p146-summary" \
  --r40 "$R40" --r40-library "$LIB40" --jar "$JAR" --out "$RESULT/STUDY-COMPARISON.json"
```
