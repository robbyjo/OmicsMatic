# Five-predictor missense masks for gene tests

Feed the verified output directory into [quantitative or binary burden tests](regenie-five.md) with `--five-votes` to keep the supplied AAF and singleton decisions.

**Check the profile, selected coding transcript and prediction rules before any test.** The two papers leave choices open. Each user supplies already classified calls or individual dbNSFP labels. The command builds seven overlapping sets of variants per gene and applies alternate allele frequency (AAF) and singleton criteria. It runs no predictors, association tests or clinical interpretation.

## Run on one cohort or stratum

```sh
java -jar omicsmatic.jar missense-votes five --input calls.tsv.gz --build GRCh38 --profile p152-methods --calls dbnsfp --polyphen d --order position --out masks
java -jar omicsmatic.jar missense-votes five --input binary.tsv --build GRCh38 --profile p127-meta --p127-all zero --calls binary --selected selection/selected.tsv --out meta
```

Use the path to your JAR and a new output directory for each run. The tab-separated example below works as `calls.tsv` in the first command after changing the input filename. The first example variant has four positive votes under `d` and five under `dp`. The second has four confirmed votes and one unknown. At AAF 0.005 both qualify for the inclusive 0.5% bin. Only the second is a singleton.

```tsv
genome_build	chrom	pos	ref	alt	gene	transcript	consequence	SIFT_pred	Polyphen2_HDIV_pred	Polyphen2_HVAR_pred	LRT_pred	MutationTaster_pred	aaf	alt_count
GRCh38	1	100	A	G	G1	T1	missense_variant	D	D	P	D	A	0.005	2
GRCh38	1	200	A	T	G1	T1	missense_variant	D	D	D	U	D	0.005	1
GRCh38	1	300	AC	A	G1	T1	frameshift_variant	.	.	.	.	.	0.001	2
```

- Use observed, normalized genomic alleles with uppercase ACGT bases and a positive one-based position on GRCh37 or GRCh38. Keep gene and transcript IDs including versions. Supply one row per distinct allele and gene. One allele may map to multiple genes with consistent AAF and count. Split multiallelic records and resolve transcript ties first. A gene on more than one chromosome requires review.
- Provide [VEP selection](vep-select.md) when possible. With `--selected`, each row must match one SELECTED row in order on the exact chromosome, position, REF, ALT, Gene, Feature and Consequence. This checks identity only. Verify the assembly, transcript source, policy and completeness independently. P127 uses canonical VEP annotations. P152 prioritizes MANE, with fallback transcripts that require release-specific review. Use the [GENCODE transcript map](vep-transcript-map.md) and `--select mapped` to compare explicit APPRIS and Ensembl fallback choices. Verify the selected IDs before supplying scores. Never pool multiple transcripts' votes.
- Use `--order position` on large cohorts. Keep each chromosome in one block, with nondecreasing positions. This bounds duplicate tracking to the current position. The default `any` keeps keys for the whole input. Both recognize a leading chr prefix when detecting duplicates. No left alignment or sequence changes are performed.
- Supply a positive AAF fraction up to 1 and a positive integer alternate allele count for this stratum. Supply a dot for missing data. Count 1 determines singletons independently of AAF. Frequency is never flipped to minor allele frequency. Validate ploidy, denominators and sample filters upstream.

## Choose a profile explicitly

Every profile adds a separate singleton bin. All frequency comparisons use exact decimal fractions.

Profile | AAF criteria as fractions | Interpretation
---|---|---
`p127-regenie` | <0.01, <0.001, <0.00001 | REGENIE versus REMETA
`p127-meta` | <0.01, <0.005, <0.001, <0.00001 | Standard meta-analysis versus REMETA
`p152-methods` | ≤0.01, ≤0.005, ≤0.001, ≤0.0001 | Methods
`p152-results` | <0.01, <0.001, <0.0001, <0.00001 | Sensitivity analysis using the Results cutoffs

**P127 requires `--p127-all zero` or `--p127-all inclusive`.** The former implements the literal zero-positive wording for the all-missense group. The latter includes all missense alleles. Use the 1% bin alone for SKATO-ACAT and ACATV-ACAT. BURDEN-ACAT uses all bins. See [P127 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/).

**P152 has conflicting specifications.** Both profiles use the six Methods loss terms and inclusive all-missense membership. Supplementary Table 6 omits start and stop loss from its pLoF-only group, assigns them to other groups and includes additional UTR splice annotations in two combined masks. The published scripts take external mask files. Resolve those differences before claiming study-level agreement. See [P152](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/) and the [authors' analysis scripts](https://zenodo.org/records/13357248).

## Calls, sets and bounds

With `--calls binary`, use 1 for positive and 0 for negative. With `--calls dbnsfp`, select `--polyphen d` for D alone or `--polyphen dp` for D and P. Both HDIV and HVAR count separately. No numeric threshold is inferred. These are explicit operational choices for precomputed predictions. See the [independent dbNSFP example pipeline](https://github.com/DrGBL/WES.WGS/blob/8577addcb4771cf9829f64e03658c9f9c37c7b7b/09.variantPrep.sh#L79-L94) for one use of D alone.

Predictor | Positive | Negative | Unresolved
---|---|---|---
SIFT | D | T | Missing
PolyPhen-2 HDIV and HVAR | D, also P under `dp` | B, also P under `d` | Missing
LRT | D | N | U or missing
MutationTaster | A or D | N or P | Missing

Missing predictions, AAF and counts accept a dot, dash, NA or empty field. Use a single call per column. Semicolon-delimited transcript vectors and unknown labels fail validation.

Use Ensembl 105 consequence terms joined by `&`. The pLoF set comprises stop_gained, start_lost, stop_lost, frameshift_variant, splice_donor_variant and splice_acceptor_variant. These take precedence over missense_variant on the same annotation and trigger a warning if both occur. Other consequences outside those seven contribute to no set.

**Read WARNINGS.md and analysis-status.json first.** Exit 3 skips unavailable files or header-only input. Restore prerequisites. Exit 2 means invalid data or arguments. Resolve the reported issue and retry in a new directory. Neither failure publishes mask tables.

- `rows.tsv` preserves input identity and line. Review positive vote bounds, classification and independent zero, five, any and all indicators before applying frequencies. SOME means every possible completion has one to four votes. UNRESOLVED spans classes. Missing calls can still leave a particular set certain.
- `memberships.tsv` has one row per input per bin. The seven overlapping columns are pLoF, five positive calls, at least one positive call, the chosen all-missense definition, and the union of pLoF with each missense set. Only 1 confirms membership. A failed frequency criterion or an inapplicable consequence gives 0. NA indicates that available evidence cannot decide. Resolve it before testing. Do not add overlapping groups together.
- `counts.tsv` reports definite and maximum possible numbers of distinct alleles per gene, bin and set, plus the unresolved count. These are variant counts. Carrier counts, genotype collapsing, weights, association statistics and trait-specific models are outside this step.

## Reproduce the checks

The [audit and comparison results](missense-five/RESULTS.json) provide source URLs, byte sizes and SHA-256 hashes. Save the four article and supplement files using the keys under `paper.sources`. Keep the original filename for the [SnpSift dbNSFP 2.4 example](https://raw.githubusercontent.com/pcingola/SnpSift/a9122d0283cad1475ec475b1623f87bbd8fbfec5/test/dbNSFP2.4.chr4_55946200_55946300.txt.gz). Run offline with Python 3.10 or later.

```sh
python tools/literature/missense_five/sources.py --source references --out paper.json
python tools/literature/missense_five/verify.py --source references --jar omicsmatic.jar --out verification
```

The comparator enumerates all 243 complete and incomplete binary patterns, checks exact decimal boundaries and all 960 categorical patterns per PolyPhen policy, and exercises canonical VEP selection. Among 217 KDR missense annotations after excluding 15 stop gains, 212 have at least one positive vote. Unanimity changes from 25 to 32 when P is counted. These database substitutions have no cohort frequency evidence in this check.

The source audit checks 588 aggregate P127 rows across 147 gene–trait pairs. At the Results threshold, 20 REMETA-only pairs divide into 13, 6 and 1 by best component. The reported split of 13, 8 and 1 matches the broader table threshold. P152 Supplementary Table 7 supports 528 shared gene–trait signals among 556 unique pairs. These aggregate checks do not recover individual UK Biobank annotations, unseen inputs or association results.
