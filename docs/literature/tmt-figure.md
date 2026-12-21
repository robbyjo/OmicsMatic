# Compare published TMT protein groups with Figure 3r

**Skip the licensed search.** This Java command starts from exported MaxQuant protein groups. It does not run MaxQuant, assign peptides or estimate a permutation false discovery rate. Keep the original search pending. Read `WARNINGS.md` even when the command succeeds.

For [P144](https://doi.org/10.1038/s41588-025-02374-0), use the unchanged `proteinGroups.txt` from `MQ_txt.zip` in [PXD057390](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) and save the [source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx) as `P144.xlsx`. Use Java 17 or newer and a new output directory for each run.

```sh
java -jar omicsmatic.jar maxquant-tmt figure --groups proteinGroups.txt --figure P144.xlsx --out paper
```

The workbook reader expects the original `Figure 3r proteomics volc` sheet. For other tables use UTF-8 TSV with the same three columns. Keep the original labels, including empty names. Use finite numbers for log2 effects and nonnegative −log10(P) values. Preserve row order to keep the output row numbers aligned with the input.

## What the numbers mean

The article identifies MaxQuant 1.6.14.0 and Perseus 1.6.15.0. Its methods allow completeness within at least one group. This sensitivity analysis uses a stricter panel, as in the [earlier comparison](tmt-effects.md). Check the channel layout before interpreting another export.

1. Exclude reverse hits, potential contaminants, site-only entries and rows without a unique peptide. Of 9,280 groups, 8,815 remain. Require positive corrected intensities in all ten channels, including the pool. That leaves 8,558 groups.
2. Take log2 values and subtract each channel's median over that panel. Subtract the mean of channels 2, 4, 6 from the mean of 3, 5, 7. Compute an unadjusted two-sided pooled t test with four degrees of freedom. Zero standard error or probability underflow gives `NA` for the log P comparison.
3. Reserve nonempty names that appear once on each side, even if the effect check fails. For the remaining rows require both label compatibility and an effect difference within `--effect-tolerance` (default 0.0000024). Accept a pair only when each side has exactly one candidate. A point with multiple candidates or competition for its sole candidate is `AMBIGUOUS`. A point with none is `UNMATCHED`.
4. Compare the withheld −log10(P) values with `--logp-tolerance` (default 0.005, half a unit at two decimal places). Both tolerances are absolute and inclusive. The reported P values play no role in choosing candidates. They derive from the same measurements as the effects.

| Match | Points | Interpretation |
| --- | ---: | --- |
| UNIQUE_NAME | 8,223 | One literal name on each side. Both values can be checked without an effect screen. |
| REPEATED_NAME | 319 | Literal name and effect agree. Verify duplicate identities before use. |
| FIRST_GN | 15 | The first FASTA header supplies a single matching GN token. Its sp or tr accession must equal the first protein ID. Check the original identifiers. |
| NUMERIC_ONLY | 1 | Row 6,768 and group 4,758 (Q6ZSR9) lack usable names. The effect agrees. Identity remains unknown. |

The last three categories cover the 335 rows omitted from the earlier name-only check. All 335 agree within the log P tolerance. The effect filter makes agreement on those effects a condition of matching. Among the 15 header matches, 13 have blank exported gene names. Inspect the other two changes, SMCR7L to MIEF1 and LINC00493 to SMIM26. No general alias lookup is performed.

**Review BCAT2.** All 8,558 effect differences are below 0.0000024. Only row 6,294 (group 488) exceeds the log P tolerance. The published value is 0.82 and the recalculation gives 0.82501742. Preserve the difference. [The precision check](tmt-effects.md#one-figure-value-lies-just-beyond-rounding-precision) describes one possible explanation.

At an effect tolerance of 0.000001, 42 points lose their candidate and 1,733 reserved pairs fail the effect check. Widening the default to 0.00001 leaves the assignments unchanged. Reversing the points and setting every published log P to zero also preserves the assignments after reversing the output order.

## Try a tied example

Save this table as `groups.tsv`. The ten channels are artificial and the common median is 16 before taking logs.

```tsv
id	Protein IDs	Gene names	Fasta headers	Reverse	Potential contaminant	Only identified by site	Unique peptides	Razor + unique peptides	Reporter intensity corrected 1	Reporter intensity corrected 2	Reporter intensity corrected 3	Reporter intensity corrected 4	Reporter intensity corrected 5	Reporter intensity corrected 6	Reporter intensity corrected 7	Reporter intensity corrected 8	Reporter intensity corrected 9	Reporter intensity corrected 10
4	P4	D					1	1	16	16	32	16	64	16	128	16	16	16
6	P6	D					1	1	16	16	8	16	4	16	2	16	16	16
8	P8	MID					1	1	16	16	16	16	16	16	16	16	16	16
```

Save these points as `points.tsv`.

```tsv
Name	logp1	logFC1
D	1.59	-2
MID	0	0
D	1.59	2
```

```sh
java -jar omicsmatic.jar maxquant-tmt figure --groups groups.tsv --figure points.tsv --out separated
java -jar omicsmatic.jar maxquant-tmt figure --groups groups.tsv --figure points.tsv --effect-tolerance 4 --out tied
```

The first command links the D points to groups 6 and 4. The second admits both groups for both points and withholds their assignments. MID has zero standard error in both runs.

Read `figure.tsv` for candidates, absolute errors and individual decisions. Read `panel.tsv` for the reverse mapping and unpaired groups. Check `summary.tsv` for counts and `analysis-status.json` for the exit code. **SKIP3** means restore a missing input and rerun. **FAIL2** means correct the file or arguments and select a fresh destination. A completed comparison can contain failed checks.

## Reproduce the checks

Use Python 3.11 or later with its standard library from the repository root. Place the above inputs and the [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/PMC12597822.1.xml) named `P144.xml` under `refs`. The [study script](../../tools/literature/tmt_figure/study.py) pins the three files by size and SHA-256, calculates the closed-form t tail, enumerates every remaining pair and checks the Java assignments in both directions. The [synthetic check](../../tools/literature/tmt_figure/verify.py) requires no paper data.

```sh
python -B tools/literature/tmt_figure/verify.py --java /path/to/java --jar omicsmatic.jar --work controls
python -B tools/literature/tmt_figure/study.py --java /path/to/java --jar omicsmatic.jar --refs refs --work study
```

Retain `study.json`, `P144-comparison.tsv` and `P144-sensitivity-comparison.tsv` for review.
