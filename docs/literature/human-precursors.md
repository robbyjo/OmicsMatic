# Human precursor candidates and MSFragger 4.1 results

**[Score the candidates against human MS2 spectra](human-fragments.md).** Use `--emit-candidates`, keep a single run per directory and pass that directory to `human-fragments match --precursors`. Review the unranked candidates and ties before using a result. The calculation does not estimate FDR.

[Compare deposited P032 peptide assignments with published spectral counts](human-psm.md). This comparison uses existing reports. The licensed searches remain pending and spectral counts cannot recover label-free intensities.

**Licensed MSFragger searches were skipped.** This native Java command enumerates tryptic peptide candidates from a human protein database using precursor mass. It also checks the original top hits in a specific pepXML profile. It does not calibrate instrument data, score fragment peaks, rank candidates or estimate a false discovery rate. A mass match alone cannot identify a peptide.

The [three catalog studies](msfragger/README.md) searched human databases using MSFragger. P027 reported a 10 ppm precursor window. Its protein counts cannot reconstruct individual matches. P038 has no confirmed gel-search hit table in the reviewed release. P133 deposited six RAW files but the purported FASTA contains no protein records. The comparison below uses **independent** human data from [PRIDE PXD083610](https://www.ebi.ac.uk/pride/archive/projects/PXD083610). None of the three catalog searches is credited as reproduced.

## Warnings and recovery

| Outcome | What to do |
| --- | --- |
| **SKIP3** (exit 3) | Supply the missing readable FASTA and measurement file or skip the analysis. The optional verifier also requires a JAR, Java, NumPy and the exact public controls. |
| **FAIL2** (exit 2) | Read the error, check headers, IDs, XML profile, residue and modification definitions, then use a fresh destination. A global configuration collision or invalid command can fail before a report is created. |
| **NO_RESULT** (exit 0) | No candidate was in the window. Check that masses are neutral Da, check the tolerance and examine the exclusions in `summary.tsv`. This does not demonstrate absence of a protein. |
| **WARNING** | Review `WARNINGS.md`, `analysis-status.json` and `matches.tsv`. Keep exact and isobaric assignments separate. Check the decoy and mass choices against the source run. |

The command uses Java 17 or later and has no external search runtime. Inputs are UTF-8. Gzipped files require the `.gz` suffix. Use separate output directories and keep them private if the inputs are restricted. The manifest records the command, settings and file checksums. Avoid reusing an output name with a pre-existing configuration file.

## Enumerate candidate peptides

Set `JAR` to the OmicsMatic executable. The following small synthetic example writes all matching candidates.

```sh
printf '>first\nAAAAAAK\n>rev_first\nKAAAAAA\n' > toy.fa
printf 'index\tspectrum\tcharge\tobserved_mass\n1\ttoy.1\t2\t572.328212\n' > toy.tsv
java -jar "$JAR" human-precursors --queries toy.tsv --fasta toy.fa \
  --ppm 10 --isotopes 0 --emit-candidates --out example
```

The expected target is `first` at positions 1–7 with mass 572.328212 Da. The reverse decoy `KAAAAAA` also qualifies at exactly that mass with one missed cleavage. The example returns both candidates. The query header has exactly four tab-separated fields. The positive integer index and spectrum label must each be unique. Charge is a positive integer. Provide **neutral monoisotopic mass**, already calibrated if appropriate, rather than mass-to-charge ratio. The calculation rounds observations to 10 decimal places using ties to even.

The first token of each FASTA header is the protein ID. IDs must be unique and sequences uppercase. A header starts with `>` in column one. Embedded `>` characters in descriptions do not create records. The search keeps all protein locations, including repeated occurrences within the same sequence.

| Setting | Behavior |
| --- | --- |
| Digest | Fully tryptic with 0–2 missed cleavages and 7–50 residues. Default cleavage follows every K or R, including before P. Pass `--block-proline true` to suppress cleavage before P. |
| N terminus | Keep the intact protein start. Also allow clipping of initial M and acetylation at either eligible start. Disable these independently with `--clip-m false` and `--acetyl false`. |
| Mass model | [Monoisotopic residue masses](https://www.matrixscience.com/help/aa_help.html) including U. Skip occurrences containing X, B or Z. Add water 18.010565 Da, fixed carbamidomethyl C +57.021460, variable oxidized M +15.994900 and protein N-terminal acetyl +42.010600. |
| Modifications | `--variable-limit 3` bounds the total oxidation count plus the acetyl flag. Choose 0–4. Equal-mass placements are grouped. The localization count is the number of ways to choose the oxidized M sites. It is not a probability. |
| Mass window | `--ppm 20` sets an inclusive symmetric tolerance (0.01–100, up to two decimal places). `--isotopes 0/1/2` checks three offsets. List distinct integers from −2 to 4 separated by slashes. |
| Classification | `--decoy-prefix rev_` marks decoys. The default uses every supplied sequence unchanged. No target-decoy competition or protein inference is performed. |

The final neutral mass always includes water and all modifications. Only the stage at which the **500–5,000 Da eligibility filter** applies varies. The default `--mass-basis final` tests that final neutral mass. The alternative `--mass-basis residues` tests the sum of the unmodified residues alone. Both modes then apply the same neutral mass comparison.

For candidate mass *m*, observed mass *s* and isotope offset *k*, the signed error is `1e6 × (s − m − k × 1.0033548378) / m`. The isotope increment follows the [calibration paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7426425/). The denominator is the theoretical neutral mass in this implementation. The engine's internal calibration and floating-point conventions are outside this calculation.

`matches.tsv` gives target and decoy counts in query order. Counts are by protein ID, position, modification composition and accepted isotope. Candidate generation uses all eligible database locations independently of any reported top hit. Add `--emit-candidates` to write `candidates.tsv` with one-based inclusive locations, composition, isotope, signed error, class and localization multiplicity. **Check disk space first.** Each full control produces over 100 million candidate rows. Without the flag the search maintains counts without saving individual candidates.

## Check a deposited MSFragger run

```sh
java -Xmx2g -jar "$JAR" human-precursors --pepxml C_1.pepXML.gz \
  --fasta reconstructed-target-decoy.fasta.gz --out archived
java -Xmx2g -jar "$JAR" human-precursors --pepxml C_1.pepXML.gz \
  --fasta reconstructed-target-decoy.fasta.gz --out comparison \
  --mass-basis residues --decoys philosopher-5.1.1
```

Supply the original single-run pepXML. A postprocessed PeptideProphet or Percolator file is incompatible. The parser checks the [search parameters](https://github.com/Nesvilab/MSFragger/wiki/Setting-the-Parameters), top-hit structure, one-based modification sites and absolute residue masses. Both files say `search_engine="X! Tandem"` and `search_engine_version="MSFragger-4.1"`. The manifest retains both. The [Philosopher reader](https://github.com/Nesvilab/philosopher/blob/v5.1.1/lib/id/pep.go#L207-L211) uses the version field to recognize MSFragger.

The XML profile requires the deposited settings, including ±20 ppm, isotope offsets 0/1/2, up to three variable modifications and the tryptic rules above. Do not override these with TSV options. The 5,000-combination setting in the file is checked for compatibility. The independent search groups equal masses and does not attempt to model internal engine pruning.

The mass window uses `precursor_neutral_mass`. The file's original uncalibrated mass, matched-ion count, hyperscore, nextscore and expectation are reported as supplied. The [pepXML field definitions](https://github.com/Nesvilab/MSFragger/wiki/Interpreting-MSFragger-Output) distinguish measured and theoretical neutral masses. The signed residual `massdiff_residual_da` is observed minus reported theoretical mass minus reported massdiff. A separate column compares the reported theoretical mass to the one computed here. The summary flags either absolute discrepancy above 0.001 Da.

Read the output as follows.

* `same_peptide` counts eligible positions with the exact reported sequence and the reported modification composition. `primary_protein` and `alternative_proteins` further restrict occurrences to the designated primary or alternate proteins.
* `alternative_ids` counts distinct alternate protein IDs with exact matches. `isobaric_alternative_ids` counts additional reported alternate IDs supported only when I and L are treated as interchangeable. The latter do not contribute to exact counts.
* `PRIMARY` means the reported primary hit was among the candidates. `OTHER_PROTEIN` means a different protein carries the peptide. `NO_PEPTIDE` means no candidate had the reported composition and sequence. `OUTSIDE_WINDOW` flags an excessive precursor error. These classifications do not select winners.

### Why test two decoy rules and two mass limits?

The [archived database](prophet-studies/REFERENCE-GCS.json) was reconstructed with Philosopher 4.2.2. Every decoy is a full reversal of its target. The [deposited workflow log](fragpipe/REPRINT-REFERENCES.json) identifies Philosopher 5.1.1. Its [published reversal loop](https://github.com/Nesvilab/philosopher/blob/v5.1.1/lib/dat/dat.go#L533-L546) keeps an initial M in place. For odd-length proteins starting with M, it also leaves the two central residues unswapped. Simply preserving the initial M still missed primary matches. Select `--decoys philosopher-5.1.1` to regenerate decoys in memory only after verifying every supplied full-reverse pair. Use the default `supplied` for databases already constructed as desired.

The 5,000 Da digest cutoff would remove 113 reported matches if applied to final masses. We tested a second hypothesis by applying the cutoff to the unmodified residue sum. This choice was informed by the observed data. It is an empirical reconstruction, and agreement does not establish the original implementation's internal order of operations.

| Decoy rule | Eligibility mass | Missing primary hits in C1 (59,645) | Missing primary hits in C2 (60,482) |
| --- | --- | ---: | ---: |
| Supplied | Final | 377 | 356 |
| Supplied | Residues | 324 | 299 |
| Philosopher 5.1.1 | Final | 54 | 59 |
| Philosopher 5.1.1 | Residues | 0 | 0 |

The last combination recovered all 120,127 primary assignments. Of 12,249 reported alternate IDs across these matches, 11,590 matched exactly. The other 659 were eligible only with I/L equivalence. In 657 of those cases the assigned protein lacked the exact sequence. In two cases an exact copy did not meet the cleavage rules. The control contained 20,979 target and 20,979 decoy records. The search skipped 492 ambiguous peptide occurrences. All reconstructed hit masses were within 0.001 Da of the printed theoretical mass.

### Independent verification

Use Python 3.11 or later with NumPy. Restore the exact compressed `C_1.pepXML.gz`, `C_2.pepXML.gz` and `reconstructed-target-decoy.fasta.gz` from the [reference manifest](prophet-studies/REFERENCE-GCS.json). Run only the copy portion of those restore commands, retaining the compressed files in `inputs`. Access to the recorded generations is required for this byte-exact check. If unavailable, skip verification. The public [original ZIP](https://www.ebi.ac.uk/pride/archive/projects/PXD083610) supplies the pepXML members. A separately assembled database or a recompressed file may have a different digest. The Java command itself accepts local user inputs.

```sh
python docs/literature/human-precursors/verify.py --inputs inputs \
  --jar "$JAR" --out precursor-comparison.json
```

The verifier checks the compressed and expanded hashes, reads the original records independently, and calculates candidate counts using sorted theoretical masses and NumPy range searches. Java instead indexes the observed masses and streams the digest. Across four combinations, the verifier checks 3,363,556 integer counts as well as masses, charges, isotope offsets, scores, assignments and output hashes. The controls test compatibility with assigned hits. Fragment scoring requires the underlying spectra and an independent scoring comparison.
