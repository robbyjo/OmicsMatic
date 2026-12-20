# Check target–decoy q-values in deposited human spectrum reports

**The results describe the observed peptide-spectrum matches (PSMs).** A q-value here estimates the error fraction at a score threshold under a target–decoy model. It is not the probability that one identification is wrong. Do not apply it to proteins or interactions.

## What the P032 files support

The [Nature study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) reports a MaxQuant 2.4.7 search and SAINTexpress 3.6.1 interaction scoring. Its 5% Bayesian FDR concerns interactions. The [PXD056255](https://www.ebi.ac.uk/pride/archive/projects/PXD056255) interact reports instead name X! Tandem with MSFragger-3.8 in the version field. Their analysis summaries include Percolator. The probability element alone cannot establish calibration or the original selection. [FragPipe documents these outputs](https://fragpipe.nesvilab.org/docs/tutorial_fragpipe_outputs.html) as validated reports. Earlier processing can remove low-scoring candidates.

**Check your assumptions first.** The calculation assumes one winning hit per spectrum, a matched target and decoy search space, and comparable opportunities for incorrect target and decoy matches at each score. The deposits cannot establish complete competition or these assumptions. If the reports were filtered, treat estimates strictly as sensitivity checks on surviving hits. Pooling also assumes a common score scale. A small per-run decoy count can make estimates unstable.

## Run offline

Use the 12 original interact reports and both SDRFs in the [input manifest](human-psm/sources.json). See [spectral count preparation](human-psm.md) to restore the files. To compare counts, also restore the exact journal and Zenodo workbook members, then prepare their common triplets. Otherwise omit the first command and `--published`. Substitute the actual JAR path and use a fresh output folder.

```text
python -B docs/literature/human-psm/verify.py --prepare-only --inputs inputs --out published.tsv
java -jar omicsmatic.jar human-psm qvalue --reports inputs --design inputs/2024-09-21-sdrf-2.sdrf.txt --check-design inputs/PXD056255_community_annotated.sdrf.tsv --score probability --scope pooled --correction plus-one --max-q 0.01 --published published.tsv --out checked
```

Choose all four options explicitly. The example's 1% threshold is a diagnostic choice. Do not select a threshold or score by maximizing agreement with the published counts.

| Option | Interpretation |
| --- | --- |
| `--score` | `probability` and `hyperscore` rank larger values first. `expect` ranks smaller values first. |
| `--scope` | `pooled` estimates one curve across the 12 reports. `run` estimates a separate curve per report. Repeated scan numbers between runs are allowed. |
| `--correction` | `none` estimates D/T. `plus-one` uses (D+1)/T. T and D count target and decoy spectra at least as good as the score. |
| `--max-q` | Accept targets with q at or below the supplied number from zero to one. Keep the existing `human-psm count` command for direct probability cutoffs. |

### Classification and ties

1. Exclude rejected hits, then mixed target and reverse assignments, then all remaining hits containing any contaminant, including reversed contaminants. Use the entire assignment list. A decoy must have only `rev_` assignments. Each eligible spectrum contributes one vote even if shared. Never apply a minimum probability before this calculation.
2. Admit all exact score ties together. Compute cumulative ratios without clipping values above one. A raw ratio with zero cumulative targets is unavailable. The q-value is the smallest ratio at this or any less stringent complete threshold. A leading decoy can therefore have a finite q-value. The overall pool needs both target and decoy hits.
3. Apply the q-value criterion to targets only. Keep the original primary, unique and inclusive protein assignments for retained spectra. Retain every exclusion decision in the output.

## Read warnings before using any counts

**Open `WARNINGS.md` and `analysis-status.json` first.** Inspect `provenance.tsv` for the recorded search metadata, `pools.tsv` for the worst accepted target score per pool and `curve.tsv` for complete tiers and suffix minima. In `spectra.tsv`, the score is printed for every hit. Exclusions have `NA` q-values. `runs.tsv` separately counts rejected targets above the q threshold and targets without an estimate. Read [the count guide](human-psm.md) for `proteins.tsv`, `comparison.tsv` and `permutations.tsv`.

* **UNESTIMABLE** means a pool lacks one or both classes. Its q-values are unavailable, and its targets receive no counts. Retrieve full reports before comparing published triplets. The comparison is withheld if any pool is unavailable.
* **NO_RESULT** means no targets passed. Review the input scope, scores and threshold before interpreting any zero counts.
* **SKIP3** means the required reports, designs or workbook counts are unavailable. Restore the exact permitted files or skip the operation.
* **FAIL2** indicates incompatible options, malformed data, changed inputs or a failed calculation. Check the named field and sample assignments. Retry in a new directory.

## P032 comparison

All 174,196 spectra were classified. There were 165,040 targets, 6,479 decoys, 210 mixed assignments and 2,467 other contaminant assignments. The original probability-count operation places four reversed contaminant assignments with the decoys. Both operations exclude them from protein counts. No original spectrum-level q-value field was found among the deposited score names or per-hit parameters.

The two released workbooks agreed on 1,789 accession and state pairs. Each protein-assignment rule was compared against 3,578 published triplets that allow replicate reordering. Triplets in the table count exact unordered matches. All six global replicate orders are checked separately. The order used by the authors is unconfirmed.

| Score | Scope | Correction | Accepted targets | Primary | Unique | Inclusive |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| probability | pooled | plus-one | 151,932 | 2,455 | 2,246 | 2,524 |
| probability | pooled | none | 151,934 | 2,454 | 2,245 | 2,523 |
| probability | run | plus-one | 151,539 | 2,837 | 2,558 | 2,980 |
| probability | run | none | 151,552 | 2,842 | 2,562 | 2,985 |
| hyperscore | pooled | plus-one | 112,827 | 640 | 645 | 618 |
| hyperscore | pooled | none | 112,827 | 640 | 645 | 618 |
| hyperscore | run | plus-one | 113,167 | 653 | 657 | 633 |
| hyperscore | run | none | 113,424 | 654 | 658 | 634 |
| expect | pooled | plus-one | 121,662 | 712 | 713 | 694 |
| expect | pooled | none | 121,694 | 712 | 713 | 694 |
| expect | run | plus-one | 121,220 | 711 | 713 | 688 |
| expect | run | none | 121,541 | 712 | 713 | 689 |

### Recheck with Pyteomics

The [comparison script](human-psm/qvalue.py) parses the reports independently, checks every score tier against [Pyteomics](https://pyteomics.readthedocs.io/en/stable/_modules/pyteomics/auxiliary/target_decoy.html) using formula 1, a ratio of one and both corrections, and checks the exported spectrum decisions and protein counts. It compares every published triplet and all 72 order summaries for each of the twelve settings. Java itself needs neither Python nor a licensed search engine.

Use a private Python environment with NumPy 2.4.2 and Pyteomics 5.0.2 for this optional check. Install them only if permitted. If unavailable, skip the independent comparison. The verifier performs no network requests.

```text
python -B docs/literature/human-psm/qvalue.py --inputs inputs --jar omicsmatic.jar --java java --out verification.json
```
