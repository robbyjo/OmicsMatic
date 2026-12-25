# Credible-set annotations and QTL enrichment

Use `vep-tools qtl-enrichment` to audit the SuSiE credible sets and QTL pairs in [Lawrence et al., AJHG, P234](https://doi.org/10.1016/j.ajhg.2026.02.022). With a separate annotation panel it fits the eight enrichment models in the [Figure S12 notebook](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/supplemental_figures/figure_s12.ipynb). This native Java analysis works on existing results.

**Study fit pending.** The [public deposit](https://zenodo.org/records/18320563) provides sets and pair probabilities. We could not locate the matched VEP 114 consequences, TAD flags and signed allelic fold changes required to repeat the authors' enrichment estimates. The validation panel uses synthetic annotations on published variants. Do not interpret those estimates as study findings.

## Start with the two public archives

Download `susie.tar.gz` and `pair_colocalizations.tar.gz` from the deposit. Keep their original member names. Use a new output directory for each invocation.

```sh
java -Xmx3g -jar omicsmatic.jar vep-tools qtl-enrichment --mode audit --susie susie.tar.gz --pairs pair_colocalizations.tar.gz --out audit
java -Xmx3g -jar omicsmatic.jar vep-tools qtl-enrichment --mode fit --susie susie.tar.gz --pairs pair_colocalizations.tar.gz --tissue Whole_Blood --annotations panel.tsv.gz --out fit
```

Audit writes `credible-sets.tsv` with the signal membership, variant count and unscaled PIP sum for each tissue and set. Edges require **PP.H4 > 0.75**. All SuSiE sets enter the graph, including singletons. A link through a GWAS signal cannot join these components. See [colocalization groups](colocgroups/README.md) for the joint analysis.

With archives, omit `--tissue` to include every tissue. Selection limits the output and the required panel, while both full input archives undergo graph validation. A single tissue can also use two plain or gzipped TSVs with `--tissue NAME`. Match the exact names below. Include one header and tab-separated records.

| Input | Required columns |
|---|---|
| SuSiE | `cluster_id qtl_type phenotype_id variant_id cs_id pip` |
| QTL pairs | `phenotype_1_id cs_idx1 phenotype_2_id cs_idx2 PP.H4` |
| Fit panel | `tissue phenotype_id cs_id variant_id egene_id vep_info qtl_in_tad log2_aFC` |

A cluster contains at least two distinct versioned gene IDs joined by underscores. Append `_e_GENE` or `_pcINDEX` to form the phenotype ID and use `eqtl` or `pcqtl` as the type. Use positive integer set indices and finite probabilities from 0 through 1. Each set must have positive PIP mass. Supply **one row per variant and cluster gene** for every selected set. Preserve the original variant ID, allele orientation, tissue, gene version, reference build and effect sign. Use the same VEP string for a variant throughout, the same TAD flag for every gene of a set and variant, and one value per tissue, gene and variant for signed log2 aFC.

For example, the following two lines represent a single variant in a two-gene cluster. These are illustrative values.

```tsv
tissue	phenotype_id	cs_id	variant_id	egene_id	vep_info	qtl_in_tad	log2_aFC
Blood	ENSG1.1_ENSG2.1_pc1	1	v1	ENSG1.1	CSQ=A|splice_region_variant|ENSG1	1	0.3
Blood	ENSG1.1_ENSG2.1_pc1	1	v1	ENSG2.1	CSQ=A|splice_region_variant|ENSG1	1	-0.7
```

## Read a fit

1. Inspect `gene-effects.tsv`. Each probability is the PIP-weighted sum of indicators divided by the set's observed PIP mass, including when that mass exceeds one. The signed log2 aFC is weighted before taking its absolute value. Explicit `NA` effects contribute nothing to the numerator and retain their PIP in the denominator, as in the notebook. Check `missing_afc` before using these rows.
2. Inspect `observations.tsv`. As in the study, the versionless gene ID is searched literally anywhere in each comma-separated VEP record. This can match an ID prefix. Use pipe-separated fields with a nonempty consequence in field two. Any matched consequence counts, with separate flags for `splice` and `stop_gained` (the study's `nmd` proxy). Promoter, enhancer and CTCF flags use the case-sensitive substrings `promoter`, `enhancer` and `CTCF_binding_site` in the complete annotation. Supply TAD membership as 0 or 1. Single and multiple gene indicators count genes with positive matched probability. Other outcomes use the maximum probability across genes.
3. The set CV is 100 times the sample standard deviation divided by the mean of absolute gene effects. A zero mean leaves the CV undefined. Average finite CVs per tissue and signal, attach that average to each member set, then take the median across sets. The high group is strictly above this observed median. Undefined signals are omitted. Each set is a separate observation even within a shared signal.
4. Check every `reason` in `enrichment.tsv`. The [statistical helper](https://github.com/kal26/pcqtls/blob/60f0d295d11b58bdf4035b4bbf8493828d09dd7f/workflow/scripts/utils.py#L289-L431) requires 10 observations per group and minimum expected cell count 5. Only exact zeros and ones count as endpoints. Fractions still enter the group sizes and the unpenalized logistic fit. Empty endpoint cells block estimation. The high-group odds ratio adjusts for gene count. A constant positive gene count acts as the intercept. Intervals are model-based 95% Wald intervals and p-values are two-sided and unadjusted. This reproduces the study's specification, including its treatment of correlated rows and fractional responses.

**Warnings and actions.** Read stderr, `analysis-status.json`, `manifest.yaml` and `WARNINGS.md`. Exit 3 means a prerequisite was unavailable. Restore the named input or use audit alone. Exit 2 means the request or data failed validation. Correct the reported issue and retry in a fresh directory. Exit 0 can include skipped models. Use only rows marked `success`. Check group size, endpoint counts, confounding and convergence for other rows. Never fill missing VEP records with a benign annotation.

## Recheck the implementation

[Validation results](qtl-enrichment/RESULTS.json) record the source hashes, model comparisons and seven separate digitized figure targets. The graph check covers 899,228 set–variant memberships across 37,315 sets in 20,888 signals from 13 tissues. The fit control uses 209,911 synthetic rows on the published whole-blood membership. It compares all gene effects, set observations and eight regressions against an independent pandas calculation and the authors' statistical function. No participant records, sequencing, fine mapping, consequence prediction or original figure fit are part of this check.

Use Python 3.11 with NumPy 1.24.4, pandas 2.0.3, SciPy 1.10.1, statsmodels 0.14.1 and patsy 0.5.6 for this optional verifier. Place both Zenodo archives at the input root. From [the pinned repository](https://github.com/kal26/pcqtls/tree/60f0d295d11b58bdf4035b4bbf8493828d09dd7f) copy `workflow/scripts/utils.py`, `workflow/supplemental_figures/figure_s12.ipynb` and `workflow/supplemental_figures/figures/figure_s12.pdf` under that root, preserving relative paths. The verifier checks SHA-256 before evaluating the selected statistical function. It does not run the notebook.

```sh
python tools/literature/qtl_enrichment/verify.py --jar omicsmatic.jar --inputs inputs --out new-check
```
