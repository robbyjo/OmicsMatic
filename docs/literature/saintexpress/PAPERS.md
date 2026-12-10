# P032 spectral-count scores and the Figure 5a cutoff

P032 used SAINTexpress 3.6.1 to score protein interactions against IgG controls. Figure 5a describes enrichment in either state at Bayesian false discovery rate (BFDR) ≤ 0.05, using three donors. Applying that rule to the authors’ table gives **269 state–protein pairs and 203 unique protein IDs**. Running original 3.6.1 on the recoverable count vectors gives **257 pairs and 190 unique IDs**. All 1,789 reconstructed fold changes agree with the publication. [Paper Methods and Figure 5](https://doi.org/10.1038/s41586-024-08314-y) · [Figure comparison](STUDY-FIGURE.json)

## Available inputs

The 250 frozen article XMLs contain one direct SAINTexpress use. P029 separately used SAINTq on peptide-fragment intensities. Its tool name, citation and version evidence are recorded in the [P029 source audit](STUDY-SAINTQ-ROLE.json). P032 Methods paragraph 47 identifies MaxQuant spectral counts as its input. MSstats through artMS quantified the separate intensity-based comparison between states. Cytoscape produced the visualization. [Frozen source audit](STUDY-SOURCE-ROLES.json) · [P032 MSstats audit](../msstats/P032.md)

Journal Supplementary Table 4 and Zenodo Table S15 agree on row order and all 32,202 values in their 18 shared columns. The journal adds a condition label. Both PRIDE sample designs identify three test and three control runs for each condition. Each published count triplet has an order, but its mapping to physical run identifiers is unreported. PRIDE contains 12 RAW files and 12 pepXML files whose headers identify MSFragger 3.8. The original MaxQuant protein table, submitted SAINT files and options, and any prepublication row filters remain unavailable. None of the 17 released figure scripts or ten analysis scripts contains a SAINT scoring command. [Journal supplementary archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC11754113.1/41586_2024_8314_MOESM3_ESM.zip) · [Zenodo release](https://doi.org/10.5281/zenodo.13924126) · [PRIDE PXD056255](https://www.ebi.ac.uk/pride/archive/projects/PXD056255) · [Source checksums](STUDY-REFERENCES.json)

The converter assigns anonymous prey IDs by first appearance, preserving identity across conditions. T1 denotes resting and T2 stimulated. The 1,789 pairs cover 1,047 distinct prey, with 742 appearing in both states. Original protein lengths and any known-interaction input are unreported. The reconstruction uses a constant placeholder length of one, anonymous gene labels and the ordinary spectral-count fit. Five log-odds cells contain the Excel formula `=-Inf` with the cached error `#NAME?`. One cell contains the string `Inf`. The verifier checks the formula and cached error explicitly before interpreting negative infinity. [Input converter](../../../tools/literature/saintexpress/study_prepare.py) · [Workbook comparison](../msstats/P032-SOURCES.json)

## Direct numerical comparison

| Original 3.6.1 fit | Pairs | Published calls | Recalculated calls | Selected in both | Different decisions |
| --- | ---: | ---: | ---: | ---: | ---: |
| T1, matched IgG | 859 | 194 | 178 | 178 | 16 |
| T2, matched IgG | 930 | 75 | 79 | 75 | 4 |
| Both baits, all six controls | 1,789 | 269 | 231 | 203 | 94 |
| Both baits, largest three of six controls for scoring | 1,789 | 269 | 184 | 176 | 101 |

The matched fits recover both test and control triplets, spectral-count sums and averages, replicate counts and fold changes on every row. At the published precision, 92 T1 and 220 T2 SaintScores differ, by at most 0.01 and 0.03, respectively. Applying Figure 5a’s either-condition rule to these fits gives 188 distinct IDs in common with the published selection. Fifteen appear only in the published selection and two only in the reconstruction. The article supplies no machine-readable final Figure 5a node set or layout. [All fields and sensitivities](STUDY-DIRECT.json) · [Figure 5a table-based union](STUDY-FIGURE.json)

The primary reconstruction fits each state separately under source defaults `-f 0.5 -R 100 -L 100`. The state-specific IgG labels and three-component control vectors support this choice. The pooled sensitivity leaves 305 missing state–prey combinations unsubmitted. The original program initializes absent counts to zero. The pooled writer reports all six control values even when `-L3` restricts the controls used for scoring. Applying `-L3` to the separate three-control fits produces byte-identical results to their defaults. Submitting measured zeros explicitly or omitting them gives identical values by pair in all groups. It changes the row order for T2 and the pooled fit. [Nine direct fits](STUDY-DIRECT.json)

**The published BFDR values cannot all be recovered from the displayed rows under the matched-fit assumptions.** The original writer computes the mean of one minus the unrounded AvgP values strictly greater than the focal AvgP. An empty set gives zero. Accounting for both columns’ two-decimal rounding and every ordering of ties in the printed AvgP, **309 of 859 T1 rows and 302 of 930 T2 rows** have published BFDR outside the feasible range. On the direct software outputs, the same check passes every row. A different full scoring universe or postprocessing could explain the discrepancy. The deposited data cannot distinguish these possibilities. Use the original BFDR column to recover the authors’ selection. [Bounds and positive controls](STUDY-DIRECT.json) · [Implementation of the bounds](../../../tools/literature/saintexpress/study_compare.py)

## Final packaged results

Native Java and the original adapter both reproduced **all 17 reported columns byte-for-byte, in order**, against direct SAINTexpress 3.6.1. This covers 5,367 rows across the two state-matched fits, the pooled six-control fit and the pooled three-largest-control sensitivity. The final package corrected the initial native optimizer’s printed discrepancies of up to 0.01. One T1 BFDR differed at that precision in the initial build. Every threshold decision already agreed with the executable. The corrected package continues to reproduce the measured differences from the published workbook. [Final packaged qualification](STUDY-QUALIFICATION.json) · [Initial numerical regression control](STUDY-CANDIDATE.json)

## Run the comparisons

Set the paths to the project, the JAR, the verified original 3.6.1 executable and a new private working directory. The public reference bundle contains the two original workbooks and two sample designs. [Original runtime guide](ORIGINAL.md) · [Matrix preparation and selection](TABLES.md)

```sh
: "${REPO:?set the project checkout}" "${OMICS_JAR:?set the packaged JAR path}"
: "${SAINT_SPC:?set the original 3.6.1 binary}" "${WORK:?set a new private directory}"
mkdir -m 700 "$WORK"
cd "$WORK"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/saintexpress/p032-spectral-count-v1/p032-public-sources.zip#1796930108284019' p032-public-sources.zip
echo '5a9eb9050c7ce0fa0407d93e90f02e16300d8333dc603794690ce6d66fd93af9  p032-public-sources.zip' | sha256sum -c -
unzip -q p032-public-sources.zip
scripts="$REPO/tools/literature/saintexpress"
python3 -B "$scripts/study_run.py" direct --stage . --binary "$SAINT_SPC"
python3 -B "$scripts/study_compare.py" --stage . --out direct.json
python3 -B "$scripts/study_compare.py" --stage . --figure --out figure.json
python3 -B "$scripts/study_run.py" packaged --stage . --binary "$SAINT_SPC" --jar "$OMICS_JAR" --out verified
```

The packaged verifier runs the two matched fits and both pooled sensitivities through `prepare`, `score-original` and `score`. It applies `select --max-bfdr 0.05` to published and recalculated tables and checks each selected row and its order. Nine T1 and three T2 published rows fall exactly on the cutoff. [Final packaged selection results](STUDY-QUALIFICATION.json)
