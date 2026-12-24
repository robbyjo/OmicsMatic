# REMETA gene tests and SuSiE conditioning lists

For **single-variant scores and signed LD** use [remeta score](../remeta-score.md). It pools quantitative cohorts and computes burden, SKAT, SKAT-O, ACAT-V and three-family gene P values. Check the signed correlations and output warnings first.

[Paper P127](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/) combined mask results within each test and then combined test families for each gene. The Java commands below take computed summary statistics or fitted credible sets as input. They run without installing REMETA or R. Replace `omicsmatic.jar` with the path to the executable and choose a **new output directory** for each run.

**SKIP3 means the analysis did not run.** Restore the missing inputs and rerun. **FAIL2 means the input or run failed validation.** Read the diagnostic and correct the cause before retrying. Review `analysis-status.json` and `WARNINGS.md` where produced. Never interpret a skipped or failed run as a negative result.

## Combine existing HTP results

```sh
java -jar omicsmatic.jar remeta merge --htp burden.htp.gz skato.htp.gz acatv.htp.gz --genep-def groups.txt --out gene-tests
```

Provide a headerless group file with one unique group per line. Separate group and masks with whitespace. List exact mask names separated by commas, with no spaces or periods in a mask. Example `groups.txt` follows.

```text
NonSyn LoF,Missense
Strict LoF
```

Each input must be a tab-separated HTPv4 table sorted by chromosome and position, optionally gzipped. Use consistent chromosome labels (1–22, X, Y, MT) and positive positions. Use the following header with literal tabs.

```text
Name	Chr	Pos	Ref	Alt	Trait	Cohort	Model	Effect	LCI_Effect	UCI_Effect	Pval	AAF	Num_Cases	Cases_Ref	Cases_Het	Cases_Alt	Num_Controls	Controls_Ref	Controls_Het	Controls_Alt	Info
```

For mask rows, use `Ref=ref` and a name such as `GENE1.LoF.0.01` with `Alt=LoF.0.01`. The first part of the alternate label selects the mask. Keep gene position, trait and cohort consistent across the families to combine. Supply each test once. Repeated inputs can change its weight.

| Test | Default Model | Override |
| --- | --- | --- |
| Burden | `REMETA-BURDEN-META` | `--burden-model` |
| SKAT-O | `REMETA-SKATO-ACAT-META` | `--skato-model` |
| ACAT-V | `REMETA-ACATV-META` | `--acatv-model` |

To include supplied SBAT results, use `--include-sbat true`, `Alt=set` and models such as `ADD-WGR-BURDEN-SBAT_POS_NonSyn` or `ADD-WGR-BURDEN-SBAT_NEG_NonSyn-META`.

1. Combine matching mask probabilities by equal-weight ACAT within each family, gene, trait, cohort and group.
2. Combine available family results by equal-weight ACAT into `GENE_P`. A single input passes through. With multiple inputs, the calculation caps ordinary P values at 0.999 and uses the logarithmic tail branch at −log₁₀(P) ≥ 15.
3. Check the number of contributing tests in `results.tsv`. Inspect unmatched masks and absent families before interpreting the result. The `log10p` column stores **positive −log₁₀(P)**. If a P value rounded to zero, supply its original finite tail value as `LOG10P` in Info. Never invent a replacement.
4. The coordinate-ordered `merged.htp.tsv.gz` keeps other input rows, removes prior non-SBAT `.GENE` rows and emits new results. It uses ordinary gzip. Create a separate BGZF copy and index if a downstream application requires indexed data.

This command does not estimate LD, compute the original burden or kernel tests, fit a conditional model or implement all REMETA options.

## Check the paper’s printed values

Download [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695653.1/41588_2025_2390_MOESM3_ESM.csv) without spreadsheet conversion. The CSV SHA-256 is `671ce3888cf4d620c53918b6cb23be51c0cf508cac5e8725b302bc34f7b41376`.

```sh
java -jar omicsmatic.jar remeta merge --p127 41588_2025_2390_MOESM3_ESM.csv --out paper-check
```

The five columns are `Name,Trait,Model,Pval.remeta,Pval.standard`. For each of 147 gene–trait pairs, the command combines ACATV-ACAT, BURDEN-ACAT and SKATO-ACAT separately in each column. It retains the published GENE_P as `reported_p`. The signed `delta_log10p` is the calculated value minus the published value on the −log₁₀(P) scale.

**Six differences exceed 0.0001 on that scale.** Retain both values. Resolving their cause requires the original full-precision inputs and analysis settings. No significance call changed at P < 2.5 × 10⁻⁶. Both calculations give 137 significant REMETA pairs and 116 standard pairs.

| Gene | Trait | Column | Signed difference |
| --- | --- | --- | ---: |
| PCSK9 | LDL | REMETA | −0.176091 |
| APOB | LDL | REMETA | −0.477121 |
| APOB | LDL | Standard | −0.999999 |
| LDLR | LDL | REMETA | −0.176091 |
| LDLR | LDL | Standard | −0.413004 |
| ATM | Breast cancer | Standard | +0.063703 |

## Select conditioning variants from credible sets

```sh
java -jar omicsmatic.jar susie-tools condition-list --format conditional --input sets.tsv --out conditioning
```

Use tab-separated columns `set_id`, `variant_id` and `conditional_pip`. Assign a distinct set ID across loci. Supply complete sets and within-effect posterior probabilities. A marginal PIP across effects cannot rank members for this operation. Alternatives are `--format worker` for a verified fit’s `worker/credible-sets.tsv` and `--format effects` for a native SuSiE effects TSV with credible-set membership.

Check the winning variant for each set in `leads.tsv` and the deduplicated IDs in `condition-list.txt`. Exact ties fail by default. Use `--ties first` only if selecting the first tied input member matches the analysis plan. Resolve whitespace in identifiers against the original variant map. Check convergence, membership, genome build, alleles and cohort-specific identifier matching before downstream use. See [REMETA conditioning inputs](https://rgcgithub.github.io/remeta/documentation/) for the conditioning list, per-cohort HTP results and LD requirements, or the separate [REGENIE options](https://rgcgithub.github.io/regenie/options/).

The check covers 41 original SuSiE captures. It excludes three nonconverged fits. The remaining 38 contain 57 sets and 399 members. Ten passed by default, 22 failed for identifiers containing whitespace, three had empty sets and three required explicit tie handling. These controls test selection behavior. Reproducing P127’s historical conditional analysis still requires its original fits and cohort inputs.

## Repeat the comparison

Use Python 3.11 or later from the repository root. For the first command, supply the Linux Ubuntu 22 x86-64 binary from [REMETA v0.9.0](https://github.com/rgcgithub/remeta/releases/tag/v0.9.0), SHA-256 `6cb2b0155fecee89a007890d66e3eb33e251b0600e879f961fc9cc97c24d88b7`. The paper’s code availability names 0.9.0. The [Zenodo record](https://zenodo.org/records/17136106) lists 0.9.1. The verifier pins 0.9.0.

```sh
python3 -B tools/literature/remeta/original.py --remeta /path/to/remeta --table 41588_2025_2390_MOESM3_ESM.csv --report original.json
python3 -B tools/literature/remeta/check.py --java /path/to/java --jar omicsmatic.jar --table 41588_2025_2390_MOESM3_ESM.csv --original original.json --report comparison.json
python3 -B tools/literature/remeta/condition_checks.py --java /path/to/java --jar omicsmatic.jar --report condition.json
```

The original executable and Java agreed to within 5.1 × 10⁻⁷ on the −log₁₀(P) scale for 99 control results and all 294 combinations of printed study components. The paper check treats each already combined family as a single mask. It cannot verify the earlier mask tests from the printed table. The controls exercise both combination stages and check the 178 merged records.
