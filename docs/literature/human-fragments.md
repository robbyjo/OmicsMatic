# Check and score human MS2 fragments

**Licensed MSFragger searches are skipped.** This Java command calculates the published fragment score and checks existing human data. A high score alone cannot establish peptide identity or a false discovery rate (FDR). For the three paper searches, see the [study inputs and licensing requirements](msfragger/README.md). Keep the original results for comparison.

Use a new output directory for each run. Read `WARNINGS.md` and `analysis-status.json` before using the tables. Substitute the path to your JAR.

## Choose the input

```sh
java -jar omicsmatic.jar human-fragments export --input run.tsv --out export-check
java -jar omicsmatic.jar human-fragments match --spectra run.mzML --input candidates.tsv --da 0.02 --exclude-precursor 1.5 --out strict
java -jar omicsmatic.jar human-fragments match --spectra run.mzML --precursors precursor-output --ppm 10 --details true --out from-precursors
```

* **Export** checks the 29-column MSFragger profile in [the pinned TSVs](msfragger/prepare_human_controls.py). The [required names](../../src/main/java/org/jlinalg/cli/HumanFragmentExport.java) include complete localization columns. Supply all localization fields together or leave all blank. The parallel `fragments` and `fragment_intensities` lists end in semicolons. Each unique `ntermN^Z` (b) or `ctermN^Z` (y) label gives the ion length and charge. Intensities are positive and printed to two decimal places. Read `export.tsv` for discrepancies.
* **Match from a table** accepts a tab-separated header with `scannum`, `precursor_neutral_mass`, `charge`, `hit_rank`, `peptide` and `modification_info`. Scan, charge and rank form a unique key. Use resolved peptides of 2–200 residues. Leave the last field blank for unmodified peptides. List every applicable shift explicitly, e.g. `N-acetyl, 3C(57.02146), 7M(15.9949)` for a peptide with C at position 3 and M at 7. Positions start at one. The available candidates determine the competition. No precursor search is performed here.
* **Match from [human-precursors](human-precursors.md)** consumes both `matches.tsv` and `candidates.tsv` created with `--emit-candidates`. Each query must have the recorded number of target and decoy entries. The code expands the methionine oxidation placements, applies fixed carbamidomethyl-C and honors the acetyl flag. Use numeric scan IDs or a consistent `run.scan.scan.charge` scheme. Split mixed runs into separate jobs.

**Supply one matching centroided mzML run.** Check the run identity yourself. Scan numbers can recur across files. The reader handles inline, uncompressed or zlib-compressed 32/64-bit little-endian arrays. Convert unsupported or profile data first. Split large candidate tables on scan boundaries before exceeding two million localized candidates or available heap.

## Score and inspect the results

For b and y counts B and Y with summed intensities Ib and Iy, the direct score is
`ln(B!) + ln(Y!) + ln(Ib) + ln(Iy)`. Both series must contribute. See [Kong et al., Methods 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC5409104/). The export check also reports an **empirical diagnostic** using at least one for each intensity sum, following the log convention in [PTM-Shepherd](https://github.com/Nesvilab/PTM-Shepherd/blob/069b040e2d62cbf8ebee82a52ba53be03ebc9fa5/src/edu/umich/andykong/ptmshepherd/core/Spectrum.java#L220-L303). It allows ±0.005 per printed intensity and compares with `score_without_delta_mass` within 0.00001 when populated, otherwise `hyperscore` within 0.00101. It checks the maximum of the two supplied unshifted and best localized scores. It does not infer a modification site.

In match mode, precursor masking uses a closed radius in Da around the m/z calculated from the supplied mass and charge. Zero intensities are discarded. Retain up to `--top-peaks 150` peaks at or above `--min-ratio 0.01` of the remaining base peak, preferring lower m/z at equal intensity. Scale the base peak to 100. The default minimum is `--min-peaks 1`. The fragment charge limit is the smaller of `--max-charge` (default 1) and the precursor charge minus one, with a minimum of one. Specify exactly one inclusive half-width with `--da` or `--ppm`. The ppm denominator is observed m/z. Signed errors are observed minus theoretical.

Read `matches.tsv` and `summary.tsv`. Rank is by descending direct score per scan and charge. Ties share rank and leave gaps. In strict mode a many-to-one or one-to-many pairing withholds the candidate score. Inspect pairings with `--details true`. A separate run with `--unique-only true` scores only isolated pairs and can change ranks. No recalibration, isotope or neutral-loss removal, shifted-ion search, database-wide competition or FDR estimation is included. See the [upstream parameters](https://github.com/Nesvilab/MSFragger/wiki/Setting-the-Parameters) before comparing search settings.

| Outcome | Action |
|---|---|
| Exit 3, skipped | Restore readable inputs. If scans are missing, the tables are partial. Check every `MISSING_SCAN` row and the run identity before retrying. |
| Exit 2, failed | Correct identifiers, modifications, array lengths or encoding. For option or destination errors check stderr. Retry in a new directory. |
| Exit 0, no_result | There were no eligible comparisons. Review the tolerances, filters and ion series. |
| Exit 0, completed | Check withheld rows, ties, ion counts and diagnostic disagreements. Preserve the original calls. |

## Reproduce the independent checks

The [Buur, Winkler and Dorfer controls, v3](https://zenodo.org/records/21902795) (CC BY 4.0) are independent of P027, P038 and P133. Run from the repository root with Python 3.11+ and the standard library. The download selects six ZIP members by byte range and verifies the pinned hashes. Reuse a verified local directory for offline checks. The final command separately needs network access to the paper deposits.

```sh
python -B docs/literature/msfragger/prepare_human_controls.py --out controls
python -B docs/literature/msfragger/prepare_human_controls.py --verify controls
python -B docs/literature/msfragger/verify_human_fragments.py --inputs controls --jar omicsmatic.jar --out control-report.json
python -B docs/literature/msfragger/verify_p027_deposit.py --out deposit-report.json
```

| Export | Rows | Direct scores | Different reported ion count | Outside empirical bounds |
|---|---:|---:|---:|---:|
| HeLa | 158,013 | 146,018 | 62,061 | 1,894 |
| Histone | 29,599 | 23,179 | 15,115 | 166 |

All 178,505 populated localization maxima agreed at the checked precision. The separate HeLa FragPipe pepXML and PIN agree on top score and ion count for 18,152 hits. On 1,581 hits the PIN delta differs from the top score minus `nextscore`. Of 17,409 shared scan and charge keys across FragPipe and the standalone TSV, 11,434 agree on peptide sequence and top score. Keep the two searches separate.

The strict 0.02 Da HeLa check with a 1.5 Da precursor mask found all 17,410 requested scans. The independent Python implementation reproduced all row classifications and ranks. The maximum numerical difference was below 3 × 10⁻¹³. Of 158,013 candidates, 126,574 were scored, 16,568 had ambiguous matches, 12,636 lacked b ions, 2,128 lacked y ions and 107 had no matches. Of 17,085 ranked groups, 357 had tied leaders.

**Differences from deposited results are substantial.** Among scored candidates, 74,089 were within 0.01 of the reference score and 52,485 were outside. Only 9,431 groups included the original leader at the top. The verifier reports the largest differences. Treat the new ranks as a sensitivity analysis.
