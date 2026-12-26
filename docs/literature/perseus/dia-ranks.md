# Ranking protein groups after DIA imputation

[P020](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/#Sec17) describes a signed
proteomic ranking for WebGestalt. The reported formula multiplies the log2 fold
change by a P value. It gives less weight to a small P at the same fold change.
The paper does not identify which P column was used. Keep that choice explicit.

**Run 33 is absent from the proteome matrix.** The [PXD049477 file list](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/)
includes a phosphoproteomics file numbered 33. Do not substitute it for the missing
proteome measurement. The comparison below uses only the 11 available columns.
The full historical analysis, ID mapping and WebGestalt results remain unverified.

For the next step, [check ranked enrichment in Java and WebGestaltR](webgestalt.md)
with explicit choices for gene mapping and the Hallmark release.

## Rank your measurements

Use [the DIA matrix and sample design](../perseus.md#inputs-and-commands). Supply
unlogged intensities. Confirm that zeros and blanks indicate missing measurements.
Keep the same protein group identifier for all results, including semicolon-separated
accessions. Each command requires a fresh output directory.

```sh
java -jar omicsmatic.jar perseus dia --input intensities.tsv --design groups.tsv --first TMX --second CTR --seed 7 --permutations all --rank-by p --out ordinary --no-config --no-log
java -jar omicsmatic.jar perseus dia --input intensities.tsv --design groups.tsv --first TMX --second CTR --seed 7 --permutations all --rank-by p-s0 --out modified --no-config --no-log
java -jar omicsmatic.jar perseus dia --input intensities.tsv --design groups.tsv --first TMX --second CTR --seed 7 --permutations all --imputation-seeds 1,13,42,101,2026,-73,301 --out repeated --no-config --no-log
```

- `--rank-by p` uses the ordinary two-sided Student P. `--rank-by p-s0`
  uses the modified P computed with S0 = 0.1. Both multiply by the mean log2
  difference, first group minus second. Neither uses the FDR estimate.
- `ranked.tsv` contains **every retained group**, sorted by decreasing score.
  Equal scores share their first rank in source order. For example, two groups
  at rank 1 are followed by rank 3. Keep the full ranking separate from the
  decision in `pass`. Check the target identifier type and resolve ambiguous
  protein-to-gene mappings before any enrichment analysis.
- `--imputation-seeds` adds distinct signed 32-bit seeds to the primary `--seed`
  and defaults to ordinary P ranking. The primary runs first, even if listed once
  in the additional seeds. Opposite signs produce the same random stream.
  The most negative integer shares a stream with the maximum signed integer.
  Avoid using duplicate streams or picking a seed from its results.
- Seed comparisons require [exhaustive balanced permutations](balanced.md).
  Imputation starts from the original retained log intensities for every seed.
  Missing values in other design groups also consume draws. Keep sample and row
  order fixed when comparing runs. The ordinary output files always describe
  the primary seed, including when the grid is supplied.

## Read the comparisons

`seed-tests.tsv` gives each effect, standard error, degrees of freedom, ordinary
and modified statistics, estimated FDR, selection, score and rank. The FDR
threshold estimates can be nonmonotone. Use the reported selection flag.

`seed-summary.tsv` counts changes relative to the primary seed. A row is
affected if either tested arm has an imputation. A sign change requires a
positive and a negative effect. A change to or from zero alone does not count.

`seed-stability.tsv` contains ranges across seeds, the mean effect and its
sample SD across imputations. The SD measures sensitivity to draws. The
individual fit standard errors and their range have a separate meaning.
`min_p` and `max_p` always refer to ordinary P. The statuses `ALWAYS`,
`NEVER` and `CHANGES` refer to selection over just the supplied seeds.

## Check on deposited measurements

The [protein matrix](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/540_proteome_report_pg_matrix.tsv)
and [sample key](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/sample_info.gif)
give three CTR, three TMX, three STS and two STS_TMX columns. Filtering on the
full design retained 7,025 of 7,118 protein groups. Each fit replaced 978 cells,
including 541 in the tested arms. The example compares TMX with CTR and ranks
by ordinary P. Each of eight fits uses all 72 balanced shuffle paths.

| Measurements in TMX and CTR | Groups | Median rank span | Maximum span | Sign reversals | Crossed rank 100 |
| --- | ---: | ---: | ---: | ---: | ---: |
| At least one imputed | 314 | 204.5 | 6,950 | 69 | 81 |
| Fully observed | 6,711 | 14 | 17 | 0 | 2 |

Rank span is the highest numerical rank minus the lowest across the eight fits.
A complete row can move when other scores change. Rank 100 is a descriptive
boundary chosen for this check. None of the fits selected any groups at the 5%
FDR threshold. This outcome cannot rule out changes in protein abundance.

## Reproduce the checks

Use Python 3.14 with NumPy, SciPy and openpyxl, PowerShell 7 and Java 17 or later.
Store the two unmodified inputs as `refs/p020.tsv` and `refs/key.gif`. The
[offline verifier](verify_dia_ranks.py) checks their hashes, uses [.NET draws](imputation_draws.ps1)
and calls an independent [SciPy reference](verify_exhaustive.py). It verifies
all 56,200 rows across seeds and compares both ranking formulas at seed 7.
A generated control checks gains and losses independently of the study. The output includes private intermediate measurements, the reusable input
table and design, and an aggregate `summary.json`. See [recorded checks](dia-ranks.json).

```sh
python -B docs/literature/perseus/verify_dia_ranks.py --java java --jar omicsmatic.jar --source refs --out verify-dia
```

**Review WARNINGS.md before using a ranking.** For **SKIP3**, restore the
named input or missing verifier dependency. For **FAIL2**, check group order,
column names, variation in observed intensities, seed values and output location.
The exhaustive design permits at most 100,000 paths per fit. Across the seed list
there is a limit of 100 million permuted rows and 100 million input cells.
Reduce the seed list or use a smaller eligible design if necessary. A single
ranking without a seed list also supports numeric permutation counts.
