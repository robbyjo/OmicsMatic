# Score protein groups from peptide error probabilities

To check retained peptide and spectrum-match error estimates, see [peptide-fdr](peptide-fdr.md).

Use `protein-groups score` with the matching MaxQuant group and peptide exports from a single search. The Java command computes an independent multPEP score and writes a table ready for [target-decoy filtering](protein-group-fdr.md).

**Keep the original scores and Q-values.** This operation uses exported posterior error probabilities (PEPs) and assignments. It cannot recover rejected candidates, perform the licensed search, or establish its original false discovery rate (FDR). When the exports are missing, skip scoring and restore the pair from the same analysis.

## Run the calculation

```sh
java -jar omicsmatic.jar protein-groups score --input proteinGroups.txt --peptides peptides.txt --out scored
java -jar omicsmatic.jar protein-groups fdr --input scored/rescored.tsv --signed-scores yes --fdr 0.01 --out filtered
```

Read `scores.tsv` first. It contains one row per original group. `delta` is the calculated score minus the reported score. The `SITE_ONLY` and `NO_PEPTIDES` rows have zero contributing peptides and unavailable calculated scores. The second file, `rescored.tsv`, retains every column of scored rows, including decoys and contaminants. It renames `Score` and optional `Q-value` to `Original Score` and `Original Q-value` and appends a fresh `Score`. The downstream FDR command estimates new q-values. It requires comparable scores, larger values indicating stronger evidence, and equal-sized target and decoy search spaces.

### Inputs

Provide UTF-8 tables with literal tabs, optionally gzipped. Supply every listed column, unique nonnegative integer IDs without leading zeros, and complete, reciprocal links. For each peptide exactly one listed group must have its razor flag set to `True`. Keep the original site-only groups in the input to preserve those links.

| Table | Required columns |
| --- | --- |
| proteinGroups.txt | `id`, `Peptide IDs`, `Peptide is razor`, `Reverse`, `Potential contaminant`, `Only identified by site`, `Score` |
| peptides.txt | `id`, `Sequence`, `PEP`, `Protein group IDs`, `Unique (Groups)` |

Use semicolon-separated memberships and positional `True` or `False` razor flags. Group exclusion flags use a plus or an empty field. Each unmodified uppercase sequence occurs once. PEP and optional Q-value must be finite and in [0,1]. A flag of `yes` in `Unique (Groups)` requires one group. A `no` can occur with only one listed group after filtering.

### Scoring choices

| Option | Meaning |
| --- | --- |
| `--assignment razor` | Default. Count each peptide in its exported owner only. |
| `--assignment unique` | Use only peptides explicitly marked unique to one group. |
| `--assignment all` | Include each membership, including evidence shared across groups. |
| `--divisor d` | Choose 0 < d ≤ 1, default 1. Each included peptide contributes an additional log₁₀(d). |
| `--cap double` | Limit the final score to −log₁₀(2⁻¹⁰⁷⁴) ≈ 323.3062. The default `none` preserves the uncapped score. |

For n selected peptides, the raw score is the sum of −log₁₀(PEP + 2⁻¹⁰⁷⁴) plus n log₁₀(d). This follows the [Picked Group FDR 0.10.1 scoring class](https://github.com/kusterlab/picked_group_fdr/blob/7fbb770df6d2c73bb469608799b97d797dbdb9b7/picked_group_fdr/scoring.py#L122-L193) at a supplied divisor. Adding the smallest positive double keeps the calculation finite for exported zeros. Inspect `zero_peps` before interpreting extreme scores. Capping can create ties. The score is a ranking statistic, with no direct probability interpretation.

For example, two peptides with PEPs 0.001 and 0.1 score 4 at d = 1 and approximately 3.39794 at d = 0.5. A single peptide with PEP 0.8 scores about −0.20412 at d = 0.5. Use `--signed-scores yes` in the FDR step to preserve negative ranks. The default input checks still reject negative scores on scored groups.

**SKIP3** means restore the missing prerequisite or skip this operation. **FAIL2** means correct the reported input, duplicate, inconsistent membership, invalid flag, probability or option and retry with a new output directory. For **NO_RESULT**, inspect the site flags and assignment rule. Do not interpret excluded groups as absent proteins. Review `WARNINGS.md` and `analysis-status.json` before using either table.

## P144 results

[The study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) reports MaxQuant 1.6.14.0, Andromeda, a 1% protein FDR and a minimum peptide length of six. Both settings files in [PXD057390](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) specify seven. The comparison uses the supplied assignments without changing the length filter.

The tables contain 99,225 distinct peptides with 109,028 links to 9,280 groups. Of these groups, 213 were site-only. Razor and all-membership scoring each retained 9,067 groups. The unique rule left 54 additional groups without eligible evidence. The 777 peptides marked non-unique with only one exported membership retained that flag. There were 21 zero PEPs.

**The fitted divisor is a diagnostic specific to this export.** For 4,287 scored even-numbered group IDs with a reported score below 300, we took the median of (reported score − raw razor score at d = 1) / n. Raising ten to that median gave d ≈ 0.0554921175. With this divisor and the double ceiling, 4,536 of the 4,539 scored odd IDs were within 0.01 of the reported scores. These are held-out groups from one dataset. The split cannot establish the historical algorithm or performance on other studies.

| Held-out group ID | Reported | Calculated | Difference |
| --- | ---: | ---: | ---: |
| 3333 | 2.5266 | 2.93262 | +0.40602 |
| 2481 | 1.7022 | 1.85639 | +0.15419 |
| 8661 | 1.0717 | 0.97501 | −0.09669 |

The fitted calculation selected 8,867 forward non-contaminant groups at 1% and yielded the same nine-channel [TMT matrix](protein-groups.md) with 8,558 rows as the original export. At **0.5%**, a separate sensitivity check gave these results. The assignment rule changes the score inputs only. The last column counts groups after the downstream unique-peptide and complete-triplicate checks.

| Score source | Selected | Added vs original | Lost vs original | TMT rows |
| --- | ---: | ---: | ---: | ---: |
| Published | 8,671 | 0 | 0 | 8,417 |
| Razor, d = 1 | 8,700 | 71 | 42 | 8,453 |
| Unique, d = 1 | 8,626 | 67 | 112 | 8,432 |
| All, d = 1 | 8,760 | 115 | 26 | 8,489 |
| Fitted razor with ceiling | 8,671 | 0 | 0 | 8,417 |

## Reproduce the checks

Extract `proteinGroups.txt` and `peptides.txt` from the [public ZIP](https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/MQ_txt.zip) into `refs`. From the project root with Python 3.12 or later, run the independent [score and FDR comparison](../../tools/literature/protein-fdr/check_scores.py). It checks both [pinned hashes](maxquant-tmt/sources.json), original cells, assignments, numerical scores, ties, q-values and selected IDs.

```sh
python -B tools/literature/protein-fdr/check_scores.py --refs refs --jar omicsmatic.jar --out checks
```

To check the raw calculations against the [original open-source package](https://pypi.org/project/picked-group-fdr/0.10.1/), use NumPy and the pinned wheel in a private directory. Skip this optional check if downloads or installs are unavailable. The [comparison](../../tools/literature/protein-fdr/check_multpep.py) verifies the wheel before importing its scoring class.

```sh
python -m pip download --no-deps --only-binary=:all: picked-group-fdr==0.10.1
python -B tools/literature/protein-fdr/check_multpep.py --refs refs --wheel picked_group_fdr-0.10.1-py3-none-any.whl --checks checks --out upstream.json
```

To repeat the sensitivity analysis, run `protein-groups fdr --fdr 0.005` on the original export and each `rescored.tsv` in `checks/{razor,unique,all,calibrated}`, using separate output directories. Feed the resulting `selected.tsv` files to the [P144 reporter design](protein-group-fdr.md#p144-results-and-tmt-handoff). The [validation record](protein-peptide-score/VALIDATION.json) includes the source versions, comparison tolerances, differences and downstream hashes.
