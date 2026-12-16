# R017 matched primary and metastatic SelectSim results

This analysis starts with the forty matched SelectSim outputs described in [the article's Methods](https://www.nature.com/articles/s41588-026-02661-4). Prepare ten primary runs and ten metastatic runs matched on tumor composition. For the null, use the corresponding twenty balanced admixtures split into two arms of ten. The comparison uses summary scores. Sample overlap, balance, tumor labels and matching must be verified upstream.

## Prepare one tab-separated file

Keep **all tested pairs**, including nonsignificant rows. Use one row per unordered pair, arm and run. Column names are case-sensitive.

| Field | Required value |
|---|---|
| `arm` | `P`, `M`, `null_P` or `null_M`. For the authors' combined null list use the first ten runs for `null_P` and the next ten for `null_M`. |
| `run` | Integer from 1 through 10 within each arm. Renumber null runs 11–20 as 1–10. Every arm must contain all ten run numbers. |
| `SFE_1`, `SFE_2` | Two distinct feature identifiers. Reversing them preserves the pair. A repeated pair within a run is an error. |
| `wES` | Signed weighted effect from that run. |
| `nFDR2` | Numeric adjusted significance from 0 to 1. Values at or below 0.25 count as hits. |

Use `NA` or `NaN` for missing scores or adjusted significance. Supply the full set of records even when a particular pair was untested in some runs. Leave untested pairs absent from those runs. Do not replace missing values with zero.

## Interpret the main result

Start with `pairs.tsv`. It includes the union of significant pairs in the observed arms. The `category` column applies the article's stricter rule. `P_n` and `M_n` count finite scores, while `P_tested` and `M_tested` count finite adjusted significance values. Hits are counted separately. A classification requires all ten scores and all ten adjusted significance values in each observed arm. If any are missing, check run coverage and resubmit corrected data.

1. Average signed wES within each observed arm over all ten runs. The signed `delta` is the metastatic mean minus the primary mean.
2. In `background.tsv`, `main_included` marks observed hits with ten finite null scores per arm. Compute the null difference of means without filtering on significance. A pair missing null scores cannot contribute to this pooled cutoff. Complete observed data remain eligible for comparison with the pooled cutoff.
3. Use the R type-7 99th percentile of the absolute null differences. Pairs at or below the cutoff are `selected`. Pairs strictly above it are `PM_enriched` unless they qualify for a specific arm.
4. `P_specific` or `M_specific` requires at least six significant runs in that arm and fewer than two in the other. The sign of the score difference does not by itself determine specificity.

## Read the notebook sensitivity separately

The [released enrichment notebook](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/analysis/primary_met/notebook/msk_p_m_enrichment.ipynb) uses a different background and count boundary. In `background.tsv`, `notebook_included` requires at least one significant run with finite wES in **each null arm**, even for pairs absent from the observed hits. Only these significant finite scores enter the null arm means. Signed `null_distance` is their difference multiplied by sin(π/4). The sensitivity takes the sorted absolute distance at one-based position round(0.99 × n), with ties rounded to the even integer.

The observed `distance` is `delta` divided by √2. Above the sensitivity cutoff, a specific arm allows two hits in the other arm. Two arms with at least six hits each and opposite mean signs give `PM_switch`. `two_hit_boundary` flags the six-versus-exactly-two cases independent of cutoff. `different` compares the resulting categories only when both are available. The sensitivity shares the article's observed hit universe and complete-run requirement. It isolates the alternative background, threshold and classification rules, omitting the notebook's earlier fold-change screening and partial-run averaging.

Check `thresholds.tsv` for both background sizes and cutoffs. They have different units. An empty background gives `NA` for its cutoff and classifications. Review `WARNINGS.md` and the counts in the manifest before interpreting any pair.
