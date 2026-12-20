# Andromeda scores and P144 spectrum checks

**Licensed spectrum search remains skipped.** These commands require no MaxQuant installation. The first computes the calibrated 2011 score from candidate counts that you provide. The second checks published assignments and scores. Neither recreates the P014 or P144 database search. Do not infer a discovery rate, a new peptide identification or biological significance from either command.

## Calculate a score from rank counts

The [Andromeda paper](https://doi.org/10.1021/pr101065j) models chance fragment matches using a binomial upper tail. The Java command implements the probability mode and calibration in the authors’ [2011 supplement](https://doi.org/10.1021/pr101065j.s002). The current MaxQuant application is a separate distribution. This calculation has no spectrum reader, peak filtering, sequence database or decoy search.

```sh
java -jar "$JAR" maxquant-tmt score --ranks candidates.tsv --out scores --no-log --no-config
```

Use one tab-separated row per candidate. Use a distinct identifier for each loss model or other candidate variant. See [example inputs](maxquant-tmt/score-cases.tsv).

```tsv
case_id	n	k	neutral_mass	nonlabel_modifications	missed_cleavages	consecutive
pair	2,2	1,1	800	0	0	false
```

* At each rank threshold q, supply the number of theoretical trials n and the observed matches k, with 0 ≤ k ≤ n. Both vectors start at q = 1 and have equal lengths. Separate integers with commas. Repeat a constant n for each q.
* Supply the neutral precursor mass in Da, excluding charge carriers. For the original positive-ion convention, subtract 1.0072764666 from precursor m/z and multiply by charge. Use the appropriate corrected precursor before conversion.
* Count non-label modifications including terminal ones. Supply the missed cleavage count and a literal `true` or `false` for consecutive cleavage. The latter affects the single missed cleavage correction. Derive these inputs using the applicable digest settings. A rank table cannot be recovered from the P144 reported fragment matches alone.

For each q the chance probability is min(q / 100, 0.5). The raw score is −10 log₁₀ Pr(X ≥ k) with X binomial on n trials. The Java implementation evaluates the log survival function directly. The mass adjustment is 0.024 × (neutral mass − 600). Add the two terms below and subtract 100.

| Count | Non-label modification term | Missed cleavage term |
| --- | --- | --- |
| 0 | 42 | 53.2 |
| 1 | 28 | 42.1 if consecutive, otherwise 31.1 |
| 2 | 22 | 17 |
| 3, 4, 5, 6 | 16, 9, 5, 2 respectively | 0 |
| 7 or more | 0 | 0 |

`ranks.tsv` includes every q, the raw and adjusted scores, eligibility and the final maximum. The original default considers q ≥ 2 unless only one q is supplied. The best score is floored at zero. `best.tsv` identifies the largest q attaining a positive maximum and leaves q blank when none does. In the example, q = 1 yields 17.011469 but is ineligible. The selected score for q = 2 is 14.023048. Mass adjustment can produce a positive score even with zero matches. Review the counts before interpreting a score.

### Compare with the authors’ scoring implementation

The [offline verifier](maxquant-tmt/verify_scores.py) uses integer binomial sums and decimal logarithms for the 32 synthetic cases. Use Python 3.11 or later.

```sh
python3 -B verify_scores.py --jar "$JAR" --java "$JAVA" --out scores.json
```

For a second comparator, obtain [Cox et al., supplementary code](https://api.figshare.com/v2/articles/2015379) under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) only if permitted. Use [file 3586404](https://ndownloader.figshare.com/files/3586404) with SHA-256 `d3e6491ab9053a92fb5d43064d43e554d530e5935f5806f52cf4fc964c108768`. Keep that distribution and library private. The repository supplies an [independent test driver](maxquant-tmt/ScoreReference.cs). From a new private directory containing the unpacked `code_andromeda` folder, the driver and the example TSV, run these PowerShell 7 commands with the .NET Framework compiler.

```powershell
$compiler = 'C:\Windows\Microsoft.NET\Framework64\v4.0.30319\csc.exe'
$sources = Get-ChildItem -LiteralPath 'code_andromeda\Ms','code_andromeda\Utils' -Filter '*.cs' -File -Recurse |
    Where-Object Name -NotIn 'Copy of ProteinSet.cs','SortedDictionaryTies.cs' |
    Sort-Object FullName | ForEach-Object { [IO.Path]::GetRelativePath($PWD.Path, $_.FullName) }
& $compiler /nologo /target:library /out:Andromeda2011.dll /r:System.Web.Services.dll /r:System.Workflow.ComponentModel.dll /r:System.Drawing.dll /r:System.Windows.Forms.dll @sources
if ($LASTEXITCODE) { throw 'Reference library compilation failed' }
& $compiler /nologo /target:exe /out:Compare.exe /r:Andromeda2011.dll ScoreReference.cs
if ($LASTEXITCODE) { throw 'Driver compilation failed' }
.\Compare.exe score-cases.tsv expected.tsv
```

The source list omits a duplicate type and an incomplete utility. The 108 compiled files are unchanged. The driver calls the original scoring functions without running a search. Add `--reference PATH_TO_EXPECTED_TSV` to the verifier command with a fresh output path. If you cannot run the reference, skip that comparison and retain the independent arithmetic check.

**Numerical differences matter for extreme tails.** The 2011 code reached infinity at five of 127 rank thresholds, affecting two of 32 selected scores. Java returns finite scores for those cases. For the remaining 122 thresholds the maximum absolute difference in raw and corrected scores was below 4.2 × 10⁻¹⁰. Verify rank eligibility and inspect the warning for extreme tails.

## Check the P144 export

The [Nature Genetics paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) analyzed human spectra with MaxQuant 1.6.14.0 and Andromeda. Its methods specify trypsin and a minimum length of six. The deposited [PXD057390](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) settings record Trypsin/P and seven. The Java check applies no digestion or selection filters. It retains reverse hits. Use the original `mqpar.xml` from `MQ_txt.zip`, pinned by [SHA-256](maxquant-tmt/sources.json), and matching MS/MS assignments. See [input preparation](maxquant-tmt.md).

```sh
java -Xmx2g -jar "$JAR" maxquant-tmt fragments --msms msms.txt --mqpar mqpar.xml --out check --no-log --no-config
python3 -B verify_fragments.py --java "$JAVA" --jar "$JAR" --msms msms.txt --mqpar mqpar.xml --out comparison.json
```

* `psm.tsv` retains one row per peptide-spectrum match and the source ID. Join on `id` to inspect sample, scan and reverse-hit flags. The first score is compared with the printed score. The [MS/MS table definition](https://cox-labs.github.io/coxdocs/output_tables.html) distinguishes a competing amino acid sequence from another placement of a modification. `calculated_delta` uses the highest score among listed different sequences. `positional_delta` uses the first listed different sequence. Each comparison allows an absolute difference of 0.005 for printed precision. Calculated values stay blank for a missing distinct candidate or a different leading sequence.
* `exceptions.tsv` retains fragment discrepancies, ambiguous assignments and inconsistent signed ppm errors. `--all-ions true` also writes a much larger `ions.tsv`. Ordinals start at one. Repeated ion names remain separate. An exported theoretical m/z is reconstructed as Masses plus Mass deviations [Da]. The ppm check uses 10⁶ times that deviation divided by Masses. Absolute tolerances are 0.0001 m/z and 10⁻⁷ ppm. All comparisons use Java double arithmetic.
* The independent [ion calculation](../../src/main/java/org/jlinalg/cli/MaxQuantFragments.java) uses [fragment series](https://www.matrixscience.com/help/fragmentation_help.html), fixed carbamidomethyl C, reported oxidation of M, N-terminal acetylation and [TMT10plex](https://www.unimod.org/modifications_view.php?editid1=737) on lysine and eligible N termini. Some terminal labels and modification loss combinations cannot be uniquely resolved. Alternative masses describe possible export conventions. No assignment is chosen by proximity to the observed peak.

### Results for the published assignments

The P144 check covered 335,307 peptide-spectrum matches and 7,771,705 ion annotations. All 7,664,162 uniquely interpreted fragments agreed within 0.0001 m/z. **107,543 annotations remained ambiguous.** No ppm inconsistencies were detected. The independent verifier also checked 182,073 terminal lysine and 151,139 terminal arginine y1 ions.

Among 334,805 matches with a distinct competitor, 3,645 printed Delta scores differed from the calculation using the highest scoring distinct candidate by more than 0.005. **All 334,805 agreed using the first distinct sequence in the exported order.** Preserve that order. This finding concerns this file and does not establish the search engine’s internal ranking rule. In 502 rows without a distinct competitor, the reported Delta equaled the printed leading score. The recalculated value stays blank.

## Handle warnings before using results

Read stderr, `analysis-status.json`, `summary.tsv` and `WARNINGS.md`. **SKIP3** means supply missing readable inputs or skip this analysis. **FAIL2** means check file structure, version, IDs, rank counts and aligned arrays. Correct the cause and retry in a fresh directory. **NO_RESULT** means no comparisons or candidates were available. A completed check can report genuine discrepancies. Preserve those rows and the original values.
