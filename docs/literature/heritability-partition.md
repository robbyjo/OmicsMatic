# R038 · Partition variants and summarize heritability

[Estimation and mapping of the missing heritability of human phenotypes](https://doi.org/10.1038/s41586-025-09720-6) used Nirvana 3.22.0 for functional annotation and jointly fitted 24 genomic relationship matrices (GRMs). This native Java command starts with **previously annotated human variants**. It assigns strata, or summarizes separately supplied variance components. It does not run Nirvana, predict consequences, calculate LD from genotypes or fit GRMs.

## Assign variants to 24 strata

Supply a tab-separated index of autosomal, previously quality-controlled variants. Use unique IDs, minor allele frequencies as fractions, and independently computed LD scores. This small example illustrates input syntax and will leave most strata empty.

```text
id	maf	ld_score	in_wes	consequence
v1	0.0002	3.5	1	synonymous_variant
v2	0.0003	6.8	1	intron_variant
v3	0.015	34	0	NA
v4	0.018	49	1	stop_gained
```

```sh
java -jar omicsmatic.jar heritability-partition classify --input variants.tsv --out strata
```

Two optional input replacements are supported, separately or together.

* **Nirvana JSON.** With `--nirvana annotations.json.gz`, index IDs must match `positions[].variants[].vid` exactly. The [documented JSON format](https://illumina.github.io/NirvanaDocumentation/file-formats/nirvana-json-file-format/) supplies transcript `consequence` arrays. The command reads one position at a time and joins all transcript consequences for selected inside-target IDs. It ignores allele strings, other annotation fields and off-target calls. It does not match by position alone. Without JSON, supply the equivalent terms in `consequence`, separated by commas.
* **Target intervals.** With `--targets panel.bed`, supply `chr` and one-based `position` in the index in place of `in_wes`. Use matching contig names and assembly in the zero-based half-open BED3 file. Every selected contig must have target entries. This checks the representative point even for multibase calls. If overlap depends on the full variant span, supply a precomputed `in_wes` indicator instead. The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851931/) identify UK Biobank Resource 3803, based on IDT xGen v1.0 capture targets with 100 bases of flanking sequence. Use `--flank 100` only on unexpanded intervals. The default is zero.

### Classification rules and assumptions

**Supplementary Table 2** gives the counts and strata. **Supplementary Table 9** defines the consequence categories. Both are in the [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM3_ESM.xlsx). The classifier removes a terminal `_variant` from each label and preserves case.

| Group | Evidence |
| --- | --- |
| Coding | Inside WES and missense, synonymous, splice_donor, frameshift, inframe_deletion, splice_acceptor, inframe_insertion, stop_gained, stop_retained, start_lost, stop_lost, start_retained, coding_sequence or incomplete_terminal_codon |
| NonCoding | Inside WES and intergenic, upstream_gene, intron, 5_prime_UTR, splice_region, 3_prime_UTR, downstream_gene, cryptic_splicing, non_coding_transcript_exon or non_coding_transcript |
| Outside | Outside WES regardless of consequence |

An unknown or missing inside-target term fails. A combination of coding and noncoding terms also fails by default. The article does not give a transcript precedence rule. Resolve conflicts upstream or choose `--mixed coding` or `--mixed noncoding` explicitly. The command reports how many mixed assignments it made.

The default follows the paper's strict MAF > 0.0001 wording. M1 covers (0.0001, 0.001), M2 [0.001, 0.01), M3 [0.01, 0.1), and M4 [0.1, 0.5]. Use `--minimum inclusive` to include 0.0001. Internal boundaries are assigned to the higher bin, including 0.01 as common. The table does not resolve all equality cases.

For each MAF bin separately, the command orders eligible variants by LD score before considering WES categories. The first half, rounded up, is Low. The remainder is High. This reproduces the marginal split sizes in ST2. Lexicographic ID resolves ties spanning the split with a warning. The script cannot recover the study's individual assignments from rounded LD ranges alone. To preserve cohort-wide bins on a subset, use `--ld supplied` with a column `ld_bin` equal to `Low` or `High` instead of `ld_score`. Median mode holds the selected rows in memory. Size the JVM heap for your dataset.

Outputs include `assignments.tsv`, `ld.tsv` and `counts.tsv`. Use component names such as `M1_Low_Coding` consistently when building and fitting GRMs. All 24 counts are written, including zeros.

## Summarize a fitted model

```sh
java -jar omicsmatic.jar heritability-partition enrich --counts strata/counts.tsv \
  --input fit/results.tsv --covariance fit/covariance.tsv --out enrichment
```

Use 24 **jointly estimated** components with columns `component` and `variance`, and positive counts for each. The native REML output names `err` and `total_genetic` are ignored in sums. Supply the optional full symmetric covariance matrix as long-form `component_1`, `component_2`, `covariance` rows, including both triangles. The error component is excluded from the genetic denominator. All values must come from the same model and scale. Individual component standard errors alone cannot recover the required cross-covariances.

For All, Rare (M1 and M2) and Common (M3 and M4), let A be the group's summed variance and T the sum for the scope. Let n and N be the respective variant counts. Equation 5 gives **share = A/T** and **enrichment = share × N/n**. The denominator includes variants outside WES. Delta-method standard errors use the full covariance and derivatives (group indicator − share)/T inside the scope, zero elsewhere. The two-sided normal test uses a null enrichment of one.

Two summary input modes use `trait`, `scope` and `group` with the exact names above. They also require `--counts` with all 24 `component` and `n` rows.

* `--mode shares` takes `share` and optional `se_share` as fractions.
* `--mode reported` takes `enrichment` and optional `se_enrichment`. It recovers the implied shares and checks the Wald calculation. Its input already supplies the effect estimate.

Read `enrichment.tsv` and any `WARNINGS.md`. Unconstrained shares outside [0,1] are retained. Missing or zero standard errors give NA tests. A zero tail can indicate numerical underflow. **SKIP3** requires a missing file, matched annotation or eligible variants to be supplied. **FAIL2** requires fixing ambiguous labels, invalid inputs or an incompatible model. Check stderr and `analysis-status.json`, then retry with a fresh output directory.

## Public and synthetic controls

The [verifier](heritability-partition/verify.py) reads two hash-pinned sources into memory. It requires Python 3.11+ and openpyxl.

```sh
python -I -B -X utf8 docs/literature/heritability-partition/verify.py \
  --source EXISTING_SCRATCH_DIRECTORY --java /path/to/java \
  --jar /path/to/omicsmatic.jar --out new-report.json
```

* ST2 has **40,575,204 variants**. Its 24 cells reconcile to all eight MAF/LD totals. Of 408,096 inside WES, 289,532 were coding and 118,564 noncoding. A further 40,167,108 were outside. The article's text near equation 5 refers to approximately 0.71% of 408,096. The table gives **0.7136% of all WGS variants**, which reproduces the published enrichments. The distinction matters for the denominator.
* The [Figure 2 aggregate source archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM7_ESM.zip) provides measured shares for 34 phenotypes in panel a. Applying ST2 counts reproduces every genome-wide enrichment in ST10 within 0.0005. Panel b omits trait IDs. The verifier matches its four rounded common and rare estimate/SE values uniquely to ST10, checks phenotype class and recomputes 68 P values, including five printed zeros. The mean coding shares round to 17.5% overall, 16.9% common and 21.0% rare. The last two are derived from reported enrichments.
* Synthetic BED and compressed JSON exercise all 24 ST9 terms and all 24 strata. Independent central differences check nine delta-method standard errors on a simulated joint model. No individual UK Biobank data or original Nirvana execution is required.
