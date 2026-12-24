# Build human rare-variant masks from supplied annotations

Use [missense-votes five](missense-five.md) for P127 and P152. Supply five predictions per selected coding transcript and choose an explicit frequency profile.

Use `missense-votes coast` for agreement across two categorical calls and a high-confidence truncation rule. Use `missense-votes tally` when two scores and a supplied AlphaMissense class are available. The commands read precomputed annotations. They do not run any predictor or estimate clinical risk.

**Review WARNINGS.md and analysis-status.json before testing.** Exit 3 skips absent files and header-only tables. Restore the input first. Exit 2 means the options or data need correction. Use a new output directory on each attempt. Failed analyses discard staged tables. On success check the assembly and input hash in manifest.yaml and use source_line to return to the original tab-separated row.

## Across transcripts

The [P204 methods](https://doi.org/10.1016/j.ajhg.2025.09.012) combine SIFT and PolyPhen calls and retain the most severe category per allele and gene. This implementation follows the [project’s study comparison](../../tools/literature/allelicseries/study_annotations.py) for the precise consequence terms. Supply one transcript record per row.

```sh
java -jar omicsmatic.jar missense-votes coast --input refs/P204.tsv --build GRCh38 --out lipid-masks
```

Required columns are `chrom pos genomic_ref genomic_alt gene transcript consequence SIFT PolyPhen LoF`. Use VEP terms joined by `&`. Optional parenthesized scores must lie in [0,1]. The categorical call controls the decision even when a printed score is rounded. An existing anno column is ignored.

| anno | Rule |
| --- | --- |
| 3 | A splice acceptor, splice donor, stop gain or frameshift with LoF equal to HC. |
| 2 | An eligible protein-altering consequence with deleterious SIFT and probably or possibly damaging PolyPhen. |
| 1 | An eligible protein-altering consequence with tolerated SIFT and benign PolyPhen. |
| 0 | No qualifying call. Check the reason before excluding this row. |

HC truncations take priority. The eligible terms for 1 and 2 are `missense_variant`, `inframe_deletion`, `inframe_insertion`, `stop_lost`, `start_lost` and `protein_altering_variant`. SIFT accepts `deleterious` and `tolerated` including both `_low_confidence` forms. PolyPhen accepts `benign`, `possibly_damaging` and `probably_damaging`. LoF accepts HC, LC or missing. Spelling and case matter.

Read `rows.tsv` for the reason and `masks.tsv` for the maximum per chromosome, position, reference allele, alternate allele and gene. The transcripts column counts input records including repeats. The top_ties column counts records at the maximum, including ties at zero. Repeated rows cannot raise the maximum. Filter anno 0 out before an association test. Check allele frequency, count, gene eligibility and LD separately. See [the COAST-SS analysis](allelicseries/PAPERS.md).

## Across predictors

[P222 Figure 1B](https://doi.org/10.1016/j.ajhg.2025.08.008) counts deleterious predictions from three sources. The examples are sensitivity checks. Confirm your own thresholds before interpretation. Neither setting is an asserted reconstruction of the authors’ exact cutoffs.

```sh
java -jar omicsmatic.jar missense-votes tally --input refs/P222.tsv --build GRCh38 --sift-max 0.05 --polyphen-min 0.85 --out votes
java -jar omicsmatic.jar missense-votes tally --input refs/P222.tsv --build GRCh38 --sift-max 0.049 --polyphen-min 0.95 --out sensitivity
```

Required columns are `genome_build chrom pos ref alt transcript sift polyphen alphamissense_class`. Every row must match the declared build. SIFT ≤ the chosen maximum and PolyPhen ≥ the chosen minimum count as positive. The class `likely_pathogenic` contributes one, `likely_benign` contributes zero and `ambiguous` is unknown. An optional numeric AlphaMissense score never overrides a supplied class. A missing class stays unknown.

In `rows.tsv` each predictor has a vote of 1, 0 or −1 for positive, negative or unknown. Use positive and max_positive as lower and upper counts. The difference equals unknown. For example, one positive with two unknowns supports a count between one and three. Keep repeated rows distinct until you have identified the intended unit of analysis.

For both commands use plain or gzipped literal TSV with a unique header and exact field names. Acceptable missing calls are blank, `-`, `.`, `NA` and `unknown`. Supply 1-based coordinates on GRCh37 or GRCh38, chromosomes 1–22, X, Y or MT, and uppercase alleles. Use consistent chr prefixes and normalized alleles. No liftover or transcript remapping is performed. The mask calculation keeps one record per distinct allele and gene in memory.

## Check the public controls

Use Java 17+ and Python 3.11+. Obtain the three files named in [references.json](../../tools/literature/missense_votes/references.json). Check their exact hashes. The two derived tables use the existing [64-gene annotation extraction](../../tools/literature/allelicseries/study_annotations.py) and [Table S3 extraction](../../tools/literature/missense_predictors_lookup.py). For the archived GRCh37 VEP response see [the LDLR reference record](allelicseries/ADAPTER-REFERENCES.json). Live annotation releases may differ.

```sh
python tools/literature/missense_votes/verify.py --jar omicsmatic.jar --refs refs --out comparison.json
```

The [independent verifier](../../tools/literature/missense_votes/verify.py) checks row identity, individual votes, count bounds, all gene masks and ties. The following controls test different aspects of the commands.

* The 21,183 GRCh38 gnomAD 3.1.2 rows were preselected for a qualifying category. All published project reference labels agreed, including 9,786 category 1, 9,320 category 2 and 2,077 category 3. This selected table cannot test rejection.
* The separate GRCh37 VEP response has 4,195 transcript records and lacks LOFTEE. Of 506 allele–gene pairs, 496 remained unclassified, four were category 1 and six were category 2. Ten pairs had differing transcript categories.
* The 49 distinct P222 alleles come from 73 table rows. Eight alleles had at least one unknown vote. Changing both cutoffs changed five counts. Three fell from three positives to two and two fell from one positive to zero. The remaining 44 were unchanged.

These checks establish processing of the supplied annotations. The original participant data, predictor internals, downstream phenotypes and the full association analyses are outside their scope.
