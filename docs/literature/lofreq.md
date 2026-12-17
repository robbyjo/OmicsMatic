# LoFreq2 probability and human blood panel statistics

[Baeten et al. (R019)](https://doi.org/10.1038/s41588-026-02752-2) used LoFreq2 2.1.5 in the ArCH 2.2.0 ensemble. These Java operations review anonymous numerical summaries from human blood studies. Use them separately for the probability calculation and the later control panel comparison. A caller error probability and a panel P value answer different questions. Keep them in separate columns.

**Review the status before using any numbers.** SKIP3 means a required file is missing. Supply a readable local summary. FAIL2 means an input or calculation failed. Read the terminal, `WARNINGS.md` and `analysis-status.json`, correct the identified problem and rerun into a new directory. Review warnings even on success. Special cases include early stops, rounded probabilities, zero depth and disagreement between independent count summaries.

```sh
java -jar omicsmatic.jar lofreq tail --input probabilities.tsv --out tail-review
java -jar omicsmatic.jar lofreq panel --input counts.tsv --out panel-review
```

Use the installed JAR filename. Supply UTF-8 tab-separated tables, optionally gzip compressed, with the exact named columns. Use opaque identifiers composed of letters, digits, dots, underscores and hyphens. Begin each with a letter, digit or underscore. The missing marker `NA` is reserved. Each run produces a summary and one detailed table.

## Tail probabilities

Supply one row per previously summarized statistical test.

| Column | Meaning |
| --- | --- |
| `evidence_id` | Unique anonymous identifier |
| `observed` | Nonnegative count for the inclusive upper tail, at most the total number of trials |
| `probabilities` | Comma-separated list of previously estimated trial probabilities from 0 through 1 |
| `multiplicities` | Positive integer repetitions in the same order, one per probability |
| `local_tests` | Multiplicity factor in force at the time of that test |
| `family_tests` | Total tests in the corresponding comparison family across partitions |

The total number of tests must be at least the local factor. Supply positive factors for every tested row. Keep the original ordering of groups. For example, probabilities `0.1,0.2,0.3` with multiplicities `1,1,1` and one observation give a completed probability of 0.496. With a local factor of one the early stop occurs after two trials and returns 0.28.

The [published probability model](https://doi.org/10.1093/nar/gks918) treats the observations as independent Bernoulli trials with unequal probabilities. The [2.1.5 recurrence](https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/snpcaller.c#L817-L958) accumulates point masses below the observed count and the inclusive tail at that count in natural log space. This operation covers a single upper-tail count per row, corresponding to the maximum-count calculation in the source. It presumes that trial probabilities are already available.

Review these columns in `tails.tsv`.

- `source_trials` and `source_p` preserve the upstream prefix calculation. The first stop check occurs after the observed count has been exceeded by the number of trials. If the partial probability times the local multiplicity is greater than 0.01, the prefix result is a lower bound. Java continues summation to provide `full_log_p` and `full_p` for review. For zero observations the original skips testing and the row has missing scores.
- `below_local` uses the [strict local comparison](https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/lofreq_call.c#L819-L834) against 0.01. `quality` truncates minus ten times the common logarithm of the completed probability. This diagnostic is also shown for early stops. Only a subset of scores would be emitted upstream.
- `parallel_minimum` uses the [parallel wrapper](https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/scripts/lofreq2_call_pparallel.py#L689-L700) with default significance 0.01 divided by the family test count. Its conversion rounds to the nearest integer. `meets_minimum` allows equality, as in the [integer comparison](https://github.com/CSB5/lofreq/blob/8fe42b04dcd9775fb618d8004649421c0632b35c/src/lofreq/lofreq_filter.c#L313-L334). This profile follows the parallel branch of the [public workflow](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/WDL/ArCH.wdl#L1566-L1575). Actual study factors and run settings were unavailable.
- `edge_trials` records source epsilon handling. Below binary64 epsilon, the success term uses epsilon. Within epsilon of one, the failure term adds epsilon. This alters exact endpoint probabilities. If a probability underflows binary64, read the natural log value. The quality calculation models the normal extended-precision floor at 2⁻¹⁶³⁸². C math libraries and Java can differ near integer boundaries. The recurrence takes time proportional to trials times the observed count and uses one row of point masses.

## Control comparison

Supply one row per unique pair of `sample_id` and `event_id` for a reporting caller. Include these fields.

| Columns | Meaning |
| --- | --- |
| `status`, `fraction` | Previously reported normalized status PASS or FILTERED and original fraction from 0 through 1 |
| `ref_fwd`, `ref_rev`, `alt_fwd`, `alt_rev` | Four nonnegative direction counts from the summary used by ArCH |
| `panel_ref`, `panel_alt` | Nonnegative totals for the control panel |
| `fp_fwd`, `fp_rev` | Separately supplied alternate direction counts used by the later ensemble review |

The [ArCH numerical rule](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/WDL/ArCH.wdl#L2304-L2320) sums the first two and last two counts independently. It assigns zero when either total depth is zero or control support is zero. These sentinel values require review. For a control fraction at least as large as the sample fraction it returns one. Remaining cases use the two-sided [R Fisher exact test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/fisher.test.html) probability ordering, with relative tie tolerance 10⁻⁷.

In `panel.tsv`, inspect `panel_rule` and `panel_p_double` first. `pon_pvalue_Lofreq` models the float annotation as a binary32 conversion. `within_panel_limit` checks that value against the default inclusive 2.114164905 × 10⁻⁶ cutoff. This is a numerical approximation to the intermediate float storage. Text serialization and study overrides can change a boundary decision. The later ensemble has additional filters.

The [annotation sums](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/R_Docker/annotate/ArCHAnnotationScript.R#L123-L128) retain the supplied fraction. The [ensemble](https://github.com/kbolton-lab/ArCH/blob/8578d6c0763022cc900ac7966e455b013d726e26/R_Docker/combine/ArCHCombine.R#L72-L97) also uses independent direction fields. Review discrepancies before joining the six matching LoFreq columns to [blood-ensemble](blood-ensemble.md) on sample and event. A status or panel comparison alone cannot establish a final ensemble decision.

## Validation and limits

[verify.py](lofreq/verify.py) checks source digests and runs the published C numerical recurrence, Python conversion function and ArCH R panel-test block on synthetic numerical tables. The verifier needs Python 3, GCC with extended precision and R. Pass `--cc` and `--rscript` where needed. Use a private permitted environment or skip these external comparisons when unavailable. Both Java operations run without these tools.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

The verifier obtains missing pinned code and two public summary headers in memory. The 169 numerical controls included 71 early stops. Independent 80-digit polynomial calculations covered 165 interior, representable cases. The 240 panel controls covered all five branches, with 211 two-sided tests checked against R and exact combinatorial weights.

The [published cohort summaries](https://github.com/kbolton-lab/PARPCarbo_CH/tree/a2023efc2d0cf73ba67271f7b58673febd577997/data) contain combined measurements. The two verified headers lack the required caller-specific probabilities and counts. Neither operation replays study samples or processes raw data. No clinical interpretation is supported.
