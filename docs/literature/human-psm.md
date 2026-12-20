# Human spectral counts for P032

**Check which error rate you need.** [P032 spectrum-level q-values](human-psm-qvalue.md) concern existing interact reports only. Keep them separate from the SAINTexpress interaction BFDR and the paper’s original MaxQuant search.

**Licensed searches were skipped.** This Java command counts existing peptide-spectrum matches in 12 human immunoprecipitation reports and compares them with published MED12 and IgG spectral counts. It does not read raw spectra, identify peptides, estimate false discovery rates or infer label-free intensities. No licensed executable is needed for the count comparison.

**Check provenance before using the results.** The [Nature paper](https://doi.org/10.1038/s41586-024-08314-y) describes MaxQuant 2.4.7 and SAINTexpress 3.6.1 with IgG controls. The [PRIDE PXD056255](https://www.ebi.ac.uk/pride/archive/projects/PXD056255) interact reports identify the search engine as `X! Tandem` and the version as `MSFragger-3.8`. They list Percolator in the analysis summaries and store a probability under `peptideprophet_result`. The field name alone cannot establish which algorithm calculated or calibrated that value. Use the thresholds below only to assess sensitivity. Reproducing the original searches requires an eligible installation, raw files, database and study settings. See the [P032 analysis limits](msstats/P032.md).

## Run the comparison

1. Create an empty `inputs` directory. Use [sources.json](human-psm/sources.json) for the exact public URLs, filenames, lengths and checksums. Download the 12 plain interact reports and the two SDRF sample descriptions. For each workbook, extract only the indicated `member` from its source archive and save it using the manifest's `name` field. The expected lengths and hashes refer to extracted files. Keep all 16 files together.
2. Run from the project root with Python 3.11 or later, Java 17 or later and the executable JAR. Change the JAR path if needed. Use fresh output paths. The preparation step verifies all input pins, then compares the count fields in the journal and Zenodo releases by state and accession. It uses only the Python standard library.
3. Check `WARNINGS.md`, `analysis-status.json`, `provenance.tsv` and `runs.tsv` before comparing protein counts.

```sh
python docs/literature/human-psm/verify.py --prepare-only --inputs inputs --out published.tsv
java -jar omicsmatic-0.4.1.jar human-psm count --reports inputs --design inputs/2024-09-21-sdrf-2.sdrf.txt --check-design inputs/PXD056255_community_annotated.sdrf.tsv --published published.tsv --min-probability 0.9 --out counts
```

For the independent check of all three probability thresholds, run the following command. It recomputes assignments and compares every run summary, protein row, count triplet and global ordering score against the JAR. The JSON records counts, disagreements and hashes. A verified result means Java and Python agree on this calculation. Differences from the released counts remain visible.

```sh
python docs/literature/human-psm/verify.py --inputs inputs --jar omicsmatic-0.4.1.jar --out audit.json
```

## What a count represents

Both designs must match by raw filename, cell state, pulldown and biological replicate. Java reads one plain or gzip-compressed `interact-lu*.pep.xml` per run. The profile expects one top hit per scan and the P032 search metadata. It rejects duplicate scans and repeated assignments. No row sorting is used to infer sample identity. A header-only run is incomplete. A run with observations but no retained hits contributes zero counts and a warning.

* `spectra.tsv` preserves the ordered protein IDs and scores for each match. The first applicable decision wins. Exclude rejected matches, assignments mixing target and decoy, decoy-only matches, any remaining contaminant assignments and probabilities below the threshold. The default threshold is zero. The residual is precursor neutral mass minus calculated peptide mass minus the recorded mass difference. Absolute residuals above 0.001 Da are flagged without changing the match.
* `proteins.tsv` lists each observed run and accession. **Primary** credits the first protein. **Unique** credits only a sole assignment. **Inclusive** gives one count to each distinct target accession, so this sum can exceed the number of spectra. Use the original accession including any isoform suffix.
* Omit `--published` for counts only. For comparisons supply tab-separated `Bait`, `Prey`, `Spec`, `SpecSum` and `ctrlCounts` in that order. Use one `R_MED12` or `S_MED12` row per accession per state, with pipe-separated triplets for the bait and IgG. `SpecSum` must equal the sum of the three bait counts.
* `comparison.tsv` compares published rows only. An accession with no retained hit in a measured run contributes zero under that assignment. Absent publication rows are unobserved. Ordered comparisons assume SDRF replicate order. Unordered comparisons ignore order within one triplet. The publication does not confirm the mapping. `permutations.tsv` tests all six global replicate orders for each state, assay and assignment without choosing one. Order 213 swaps the first two measured replicates.

## What the public files show

The two published workbooks agree on 1,789 accession and state pairs covering 1,047 accessions. There are 859 resting and 930 stimulated rows. The other 305 combinations have no published row. Each assignment compares 3,578 triplets across the two pulldowns.

Of 174,196 spectra, 6,483 are decoy only, 210 mix targets and decoys and 2,463 more contain contaminants. At threshold zero, 32,623 retained spectra have multiple assignments. The following matches ignore replicate order.

| Minimum probability | Retained spectra | Run and accession rows | Primary matches | Unique matches | Inclusive matches |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 165,040 | 20,172 | 1,502 | 1,425 | 1,477 |
| 0.9 | 146,291 | 14,215 | 1,774 | 1,667 | 1,774 |
| 0.99 | 105,915 | 10,755 | 650 | 646 | 627 |

**Similar totals conceal substantial differences.** At zero, primary assignments on published rows total 149,553 compared with 149,693 published. The net difference is only 140 counts, but summing absolute differences between triplet totals gives 22,380. Even at 0.9 only 1,774 of 3,578 primary triplets agree after ignoring order. This comparison cannot identify the authors’ search or scoring settings.

## Warnings and recovery

* **SKIP3** means an input or required program was unavailable. Restore the file named in the diagnostic and verify its checksum. If unavailable, skip this analysis.
* **FAIL2** means the options, destination, provenance checks or data failed validation. Check both designs, duplicate files, report metadata and triplets. For a verifier disagreement, inspect the Java tables and input versions. Retry with a fresh output path.
* **NO_RESULT** means every measured run was filtered to zero. Inspect the threshold and decisions before interpreting counts. The command returns zero and omits comparisons.
