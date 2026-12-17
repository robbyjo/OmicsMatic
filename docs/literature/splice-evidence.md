# Reviewing supplied human splice annotations

`splice-evidence` reviews numerical annotations from the human cohorts in
[R042](https://doi.org/10.1038/s41586-026-10532-5) and
[R044](https://doi.org/10.1038/s41586-026-10667-5). It reports which
published evidence criteria a record meets and where annotations are
incomplete. It does not infer scores, generate variants, assign putative
effector genes, establish loss of function or make clinical classifications.

```sh
java -jar omicsmatic.jar splice-evidence rare --input leads.tsv.gz --out lead-review
java -jar omicsmatic.jar splice-evidence fine-map --input posterior.tsv --out posterior-review
java -jar omicsmatic.jar splice-evidence published --input labels.tsv --out label-review
java -jar omicsmatic.jar splice-evidence pangolin --input events.tsv --out event-review
```

Each input is a UTF-8 TSV with a header. Use opaque, consistent identifiers
for the same reported variant across all records. Use `NA` or `.` for
missing values. Flags accept `yes`, `no`, `true`, `false`, `1`, `0` and
missing values. Keep each analysis within one cohort and annotation edition.
The original SpliceAI annotation ledger reports observed scores by context.
Here the R042 review requires both tools' strand-specific numerical fields.
A single maximum or an AlphaGenome quantile is insufficient.

## R042 — European meta-analysis

For `rare`, provide the independent lead records, with columns
`variant_id`, `maf` (a fraction from 0 to 0.5), `is_snp`, `vep` and the eight
fields below. Supply SNP status explicitly or use `NA`. The paper's rare
lead rule requires MAF **<0.01** and an SNP with a missense, VEP splice
region or numerical splice hit. Lead independence must already be established.

For `fine-map`, use `variant_id`, `pip`, `vep` and the same eight score fields.
A variant qualifies if any supplied PIP is **>0.8**. The output distinguishes
missense from predicted splice evidence. A VEP region label alone does
not count as a numerical splice prediction. `selected` indicates the union
of missense and score hits among qualifying variants.

| Field in the authors' score export | Tool |
| --- | --- |
| `acceptor_score_plus`, `donor_score_plus` | SpliceAI |
| `acceptor_score_minus`, `donor_score_minus` | SpliceAI |
| `acceptor_score_alphagenome_plus`, `donor_score_alphagenome_plus` | AlphaGenome |
| `acceptor_score_alphagenome_minus`, `donor_score_alphagenome_minus` | AlphaGenome |

Use the reported signed differences or magnitudes in [−1, 1]. A score
hit requires an **absolute value >0.1** in any supplied donor or acceptor
channel on either strand. The article describes the threshold without
specifying signed storage. Magnitude preserves the loss direction in the
original score file and matches its published splice labels. The
`positive_only_hit` column audits the alternative comparison against +0.1.

Use exact VEP Sequence Ontology terms, separated by commas or `&`.
`missense_variant` and `splice_region_variant` are separate indicators.
Use `other` for a reviewed unrelated consequence and `NA` for missing
VEP data. Score and annotation hits accumulate across contexts sharing
a variant ID. MAF and SNP status must agree wherever supplied. A missing
channel cannot negate a hit, and the absence of an observed hit remains
unresolved if relevant evidence is missing.

For a separate audit of published labels, `published` takes
`variant_id`, `pip`, `is_missense` and `is_splice`. It applies the PIP threshold,
counts each distinct ID once and preserves missing labels. It never
recomputes scores from classification labels.

### Interpreting the counts

`evidence.tsv` has one row per variant. `summary.tsv` first reports the
input row and distinct variant denominators. The missense, splice, overlap
and `annotation_union` counts apply within the numeric MAF or PIP range,
**before the rare-lead SNP requirement**. `missense_or_splice` excludes
the VEP region-only addition. `qualifies` includes the SNP check on rare
leads. `selected` combines eligibility with the annotation union. Inspect
`qualification_unknown` and `unresolved` before interpreting a zero count.

## R044 — Pangolin splice-loss filters

Supply one row per distinct `variant_id`, `event_id` pair. The other required
columns are `loss_type` (`donor`, `acceptor` or `other`), `loss_score`,
`nearby_in_frame` and `gain_score`. Supply score **magnitudes in [0, 1]**.
The proximity, compensatory nature and frame of the alternative gain must
be adjudicated upstream. Use `yes` only for such a gain, `no` for confirmed
absence and `NA` for unknown. The paper gives no numerical proximity window.

- The low-score filter applies at loss score **<0.6**.
- Rescue applies when the qualifying gain has a loss–gain delta **<0.4**.
  R044 leaves the sign convention unspecified. The command reports both
  loss minus gain and its magnitude. If their classifications disagree, it
  returns `UNKNOWN` unless the source provides an explicit `rescue_delta`.
  That optional column must match one of the two calculations when both
  component scores are present.
- Either positive filter excludes the event from these two criteria.
  `other` is outside their scope. Counts use events except for the distinct
  variant count. An event passing these two checks may still fail other
  R044 filters. There is no whole-study pLoF adjudication here.

## Reproduction and limits

```sh
python -I -B -X utf8 docs/literature/splice-evidence/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out new.json
```

The verifier needs Python with openpyxl, network access to the public
sources and an existing writable scratch directory. It checks SHA-256
before reading each source. Raw documents stay in memory. Temporary
score tables use surrogate identifiers and are removed after the checks.
[The verifier](splice-evidence/verify.py) contains the exact URLs and hashes.

- [R042 public score and VEP files](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/tree/238fe6707894ed29215994c4413a0a67cc9cc64f/data/fine_mapping)
  contain 553 score rows for 480 leads. The exact VEP key join covers 474
  leads. Magnitude scoring matches all 33 published splice labels, with
  20 SpliceAI and 25 AlphaGenome hits, 12 shared. Positive-only scoring
  finds 30. Combining 66 missense labels with the 33 splice hits gives
  eight overlaps and exactly the 91 published IDs.
- **The literal VEP region rule adds one lead**, giving 92 annotation hits.
  The extra term occurs on a single transcript. The supplied score export
  lacks an explicit SNP field, so the audit leaves SNP eligibility unknown.
  Neither this discrepancy nor missing annotations are silently resolved.
- [Supplementary Tables 4 and 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM3_ESM.xlsx)
  corroborate the positive counts. Table 4 contains 33,085 rows and 3,000
  distinct variants, 271 missense, 172 splice and 28 shared. The 33,077
  distinct `cs_id` values differ from the article's 31,392 credible sets.
  The verifier checks labels only for Table 4. The numerical PIP/score
  branch has separate synthetic boundary tests.
- [R044 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13489957/) give
  the two thresholds. No public row-level rescue-score table was identified.
  The verifier checks the article text and seven synthetic event controls.
  It cannot confirm the original cohort's Pangolin exclusion counts.

**Check `analysis-status.json` and any `WARNINGS.md`.** Exit 0 can include
unresolved evidence. Restore missing annotations before interpreting negative
results. **SKIP3** means a required input is absent. Restore the file or
correct its path. **FAIL2** indicates invalid data or options. Check the
header, ID consistency, score ranges and delta convention, then retry in a
new directory. Failed or skipped transactions publish no result tables.
