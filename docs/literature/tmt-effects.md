# How peptide assignment changes TMT protein selections

For both t tests and ANOVA, [compare all balanced permutations with seeded shuffles](perseus/balanced.md) using `--permutations all`. Review the seed rules before running.

`maxquant-tmt effects` compares corrected reporter measurements from MaxQuant's protein table with one or more [reconstructions](maxquant-tmt.md). It separates a change in which proteins can be tested from a change in the test decision for a protein that appears in both analyses. The command runs in Java.

**Licensed identification is skipped.** Supply the exported tables and assignments. Raw searches, peptide identification, protein inference and execution of the licensed MaxQuant software remain outside this comparison. Read `WARNINGS.md` and `analysis-status.json` before interpreting any tables.

## Run the comparison

The [P144 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/#Sec30) used MaxQuant 1.6.14.0 with TMT10plex MS2 and Perseus 1.6.15.0. Use the [public PXD057390 files](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) and [their checksums](maxquant-tmt/sources.json). Set `JAR` to the path to the executable JAR. Choose new output directories.

```sh
python -I -B docs/literature/maxquant-tmt/prepare.py --out inputs
for policy in unique razor
do
  java -Xmx2g -jar "$JAR" maxquant-tmt aggregate \
    --peptides inputs/peptides.txt --groups inputs/proteinGroups.txt \
    --peptides-used "$policy" --out "$policy" || exit $?
done
```

Save the following as tab-separated `profiles.tsv`. The file paths are relative to that sheet or absolute. The baseline name `published` is reserved for the table supplied via `--groups`. Include all groups, even those that will fail filtering. A row must agree with the baseline on numeric ID, protein IDs, the three exclusion flags and both peptide counts. The selected count must follow its stated policy. The program cannot infer assignment history from the counts alone. Retain the aggregation manifests.

```tsv
profile	policy	file
peptides	unique	unique/protein-groups.tsv
razor	razor	razor/protein-groups.tsv
```

Save the [P144 channel assignments](https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/TMT-composition.rtf) as tab-separated `design.tsv`. The contrast is the first group to appear minus the second. One-way ANOVA uses all three. Supply three distinct channels per group and omit the pool from the design.

```tsv
channel	group
3	group33
5	group33
7	group33
2	control
4	control
6	control
8	group10
9	group10
10	group10
```

```sh
java -Xmx2g -jar "$JAR" maxquant-tmt effects \
  --groups inputs/proteinGroups.txt --profiles profiles.tsv \
  --design design.tsv --out comparison
```

## Interpret the tables

1. Inspect `eligibility.tsv`. A group needs at least one unique peptide and empty Reverse, Potential contaminant and Only identified by site flags. The `complete_group` column also requires positive measurements in all replicates of at least one condition. The stricter `complete_panel` check uses all ten corrected channels, including the pool. This check uses the exact columns `Reporter intensity corrected 1` through `Reporter intensity corrected 10`. Other channels are ignored. Use only a matching ten-channel export.
2. Check `summary.tsv` for membership changes. The `own` analysis uses each profile's complete panel. The `common` analysis fits every profile again on the intersection of all complete panels. Changing the profiles supplied can change that intersection. No missing values are imputed.
3. Read the nine log2 channel medians from `medians.tsv`. Each is calculated and subtracted within its profile and panel. In `selections.tsv`, `difference` is the difference of centered log2 means. The two tests are a pooled two-sided t test and a one-way ANOVA. Both use [Perseus permutation statistics](perseus.md) with S0 set to zero. For each observed threshold, the q column gives the estimated false discovery rate at that threshold. The pass column uses the most permissive threshold meeting 5%. Read the pass column for the decision. Defaults are `--permutations 250 --t-seed 7 --anova-seed 0`. The completeness requirement, centering, S0 and seeds are explicit reconstruction choices.
4. Use `comparison.tsv` to see each reconstructed profile against the deposit. For paired groups, `difference_change` subtracts the published effect from the reconstructed effect. Added or removed groups have `NA` comparison fields. Gain and loss counts include only paired groups.

**SKIP3** means that a required file was unavailable. Supply readable exports and resolve paths relative to the profile sheet. **FAIL2** indicates a rejected run. Check the error for invalid channels, IDs, flags, policy counts, numerical values or output paths. Retry in a new directory. **NO_RESULT** means no profile contained a testable group. The command can also finish with an empty common panel. Check the eligibility table and warnings before drawing conclusions.

## P144 results

The [verifier](tmt-effects/verify.py) runs four aggregations. The two additional unique-peptide profiles start from evidence or from MS2 measurements with the deposited settings and evidence links. Each result is checked against the previously verified protein table digest. The same 8,815 of 9,280 groups passed the flag and peptide filters in all five tables. In this dataset, the one-condition and ten-channel completeness counts agreed within each profile.

| Quantification | Own panel | Own t passes | Own ANOVA passes | Common t passes | Common ANOVA passes |
|---|---:|---:|---:|---:|---:|
| Deposited protein groups | 8,558 | 55 | 120 | 55 | 120 |
| Unique peptides | 8,558 | 55 | 120 | 55 | 120 |
| Evidence, unique peptides | 8,558 | 55 | 120 | 55 | 120 |
| MS2 and evidence, unique peptides | 8,558 | 55 | 120 | 55 | 120 |
| Razor and unique peptides | 8,572 | 49 | 131 | 49 | 130 |

All three unique-peptide reconstructions preserved every test decision. Comparing the two peptide policies on the same exported peptide measurements, adding razor assignments changed corrected intensities for 1,208 groups and made 14 more groups complete. Among the 8,558 shared groups, the fixed-panel t test gained 5 and lost 11 selections. ANOVA gained 23 and lost 13. Allowing each profile its own panel increased the paired ANOVA gains to 24. This illustrates why membership changes and paired decisions are reported separately.

### One figure value lies just beyond rounding precision

The [full figure comparison](tmt-figure.md) checks the additional 335 points separately. The original name-only comparison follows.

In the [Figure 3r workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx), 8,223 gene names matched uniquely on both sides. The comparison omits 335 ambiguous or unmatched rows. All matched effects differed by less than 0.0000024. BCAT2 (group 488) was the sole absolute difference in −log10(P) above 0.005. The deposited measurements give 0.82501742 and the figure lists 0.82.

A sensitivity check on a copy changes the channel 5 value from 58,256 to 58,255.90693. The candidate is chosen to match the plotted effect of 0.077931086 and is within half a unit of the export. It leaves all medians unchanged and yields −log10(P) of 0.82499707, which rounds to 0.82. Hidden precision is one possible explanation. The original unrounded values remain unknown. All reported decisions use the unchanged inputs.

## Repeat the independent check

Use Python 3.14 with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and openpyxl 3.1.5, plus Java 21 and PowerShell 7. Save the linked workbook as `Figure3r.xlsx`. Run the command below with the prepared inputs and a new receipt path. The verifier checks all eight input files and the workbook before and after analysis. It uses the existing [independent .NET draws](perseus/draws.ps1) and [SciPy calculations](perseus/verify.py) for every distinct matrix. Numeric tolerances are absolute at 1e-7. IDs, membership, flags and decisions must agree exactly.

```sh
python -I -B docs/literature/tmt-effects/verify.py \
  --java /path/to/java --jar "$JAR" --inputs inputs \
  --figure Figure3r.xlsx --out comparison.json
```
