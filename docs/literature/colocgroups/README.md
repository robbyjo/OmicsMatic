# Group colocalized credible sets across GTEx tissues

Use `coloc-signals groups` to analyze the pairwise results deposited for [P234, Focus on single-gene effects limits discovery and interpretation of complex-trait-associated variants](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087463/). Here pcQTL means a QTL for a principal component of gene expression. Each tissue has independent graphs. Direct GWAS hits are counted separately across tissues.

**Check the aggregation key and the original posterior probabilities.** Connected signals can be linked through intermediate nodes. They do not necessarily share a direct colocalization. The two cross-tissue keys below give different counts on the published data. The separate QTL-only grouping also differs from Figure 2D. Keep these distinctions when reporting results.

## Run the published study inputs

Download [the study archives](https://zenodo.org/records/18320563) into one directory and substitute the path of your JAR. The command streams the three input archives without unpacking them. The fourth file, `groups.tar.gz`, contains the authors’ joint groups and is reserved for verification. Java performs all grouping and hit calculations. Pairwise inference is available separately in [coloc-signals](../coloc-signals.md).

```sh
java -Xmx2g -jar omicsmatic.jar coloc-signals groups --gwas gwas_colocalizations.tar.gz --pairs pair_colocalizations.tar.gz --susie susie.tar.gz --out grouped
```

For one tissue, supply plain or gzip-compressed TSVs instead and specify its name. Omit `--susie` to skip the QTL-only table. The GWAS and pair tables are required, even when a table contains a header only.

```sh
java -jar omicsmatic.jar coloc-signals groups --tissue Whole_Blood --gwas gwas.tsv --pairs pairs.tsv --susie sets.tsv --out blood
```

| Input | Required columns, tab separated |
| --- | --- |
| GWAS and QTL | gwas_id, gwas_cs_idx, gwas_hit, phenotype_id, qtl_cs_idx, PP.H4 |
| QTL pairs | phenotype_1_id, cs_idx1, phenotype_2_id, cs_idx2, PP.H4 |
| SuSiE | cluster_id, qtl_type, phenotype_id, variant_id, cs_id, pip |

Use the deposited phenotype convention, such as `A_e_G` for gene G in cluster A or `A_pc1` for its first principal component. The allowed QTL types are `eqtl` and `pcqtl`. Use positive integral credible-set indices (1 and 1.0 denote the same index). Hyphens separate nodes in the signal ID. Use identical tissue sets in the archives. Each member must follow the deposited pattern, for example `pair_colocalizations/Whole_Blood.pair_colocalizations.txt`. Keep all credible sets when supplying SuSiE, including those below the colocalization threshold.

## Interpret the output

The [authors’ grouping code](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/scripts/group_signals.py) compares PP.H4 strictly above 0.75. The paper also writes ≥ 0.75. The default follows the code. Use `--inclusive true` to include equality or `--h4` to change the cutoff. No deposited pair had H4 exactly 0.75. The rule applies to both graphs and to direct hits.

- **groups.tsv** contains one row per connected component of accepted GWAS–QTL and QTL–QTL edges. GWAS credible sets are identified within a study and cluster. QTL-only components with edges remain. Repeated or reversed edges do not duplicate nodes. Members are sorted lexically within each signal ID.
- **qtl-groups.tsv** uses only QTL–QTL edges plus all supplied SuSiE sets, including singletons. It reports unique lead variants and all member variants in sorted, semicolon-delimited lists. A tie for maximum PIP takes the first input variant within the credible set. Input order matters for that tie.
- **direct.tsv** records maxima for eQTLs and pcQTLs for each key. An absent side shows NA and cannot pass a cutoff. A GWAS credible set can carry different lead variants in different comparisons. The tissue key therefore does not select a single lead variant.
- **summary.tsv** counts e-only, both, pc-only and neither for each key. It also counts missing comparisons on each side. Interpret pc-only as no observed eQTL comparison above the cutoff. Missing comparisons cannot establish absence of an effect.
- **audit.tsv** reports input and passing row counts, groups, SuSiE coverage and tied leads by tissue. Passing rows include duplicates. See `manifest.yaml` for input hashes, the rule, ties at the threshold and posterior warnings.

## Study comparisons and open differences

All five deposited fields for all **11,301 joint groups in 13 tissues** matched, including the full member strings and all three node counts. The 689,163 GWAS–QTL comparisons supplied 4,521 passing rows. The 84,756 QTL pairs supplied 22,402. These checks begin with deposited posterior summaries and cannot validate PLINK LD estimates, underlying SuSiE fits or the authors’ historical coloc runtime.

| Direct key | Total | e only | Both | pc only | Neither |
| --- | ---: | ---: | ---: | ---: | ---: |
| tissue_cluster_cs | 169,835 | 862 | 1,171 | 677 | 167,125 |
| variant | 17,229 | 233 | 559 | 176 | 16,261 |
| gwas_variant | 21,753 | 316 | 721 | 233 | 20,483 |

The [Figure 3 notebook](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/main_figures/figure_3.ipynb) groups direct comparisons by tissue, cluster, GWAS identifier and credible-set index, then separately by the lead variant alone. Those two analyses recover the reported 677 and 176 pc-only hits. The Methods describe variant–trait pairs. Retaining the deposited GWAS identifier with the variant gives 233 pc-only pairs. A GWAS identifier need not uniquely identify a harmonized trait. Keep this sensitivity analysis separate from the variant-only publication count.

**Figure 2D remains unresolved.** Independent traversal of all 37,315 credible sets from 899,228 SuSiE rows confirms 20,888 QTL groups, including 10,140 singletons. There are 5,509 e-only, 4,782 pc-only and 10,597 mixed groups. The [authors’ Figure 2D](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/main_figures/figures/figure_2_upset.pdf) shows 5,605, 4,859 and 10,597. The deposited joint groups provide no independent reference for the QTL-only singletons. Seek the exact intermediate QTL-only files used by the [Figure 2 notebook](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/main_figures/figure_2.ipynb) before attributing the discrepancy to a particular filter.

## Warnings and recovery

- **Posterior totals.** For 177,092 deposited GWAS rows the five posterior fields fail a sum-to-one check at absolute tolerance 10⁻⁶. The source grouping calculation uses PP.H4 alone. No posterior value is rescaled. Review the original fits before reusing these fields for probability calculations. Existing pairwise inference checks remain in force.
- **SKIP3** indicates a missing input. Restore the named file or skip the dependent analysis.
- **FAIL2** indicates an invalid table, mismatched tissue, malformed archive or inconsistent identifier. Read the console and `WARNINGS.md`, resolve the reported cause and retry in a new output directory. Neither failure path publishes partial analysis tables.

The [independent verifier](../../../tools/literature/colocgroups/check.py) uses Python 3.11 or later with the standard library. It checks the SHA-256 digest of every archive, all joint group rows, the QTL-only traversal, both variant lists and each direct comparison maximum. Its JSON report explicitly records the Figure 2D differences.

```sh
python -B tools/literature/colocgroups/check.py --jar omicsmatic.jar --data path/to/archives --report comparison.json
```
