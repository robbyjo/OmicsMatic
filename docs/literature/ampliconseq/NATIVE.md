# Native CRUK-CI ampliconseq variant-table operations

These commands implement three table transformations in CRUK Cambridge Institute's ampliconseq 1.0 workflow. They accept the original tab-separated column names, including spaces. A `.gz` suffix selects gzip input. Each command takes a fresh output directory. VarDict or another upstream caller supplies the original calls. [Pinned release](https://github.com/crukci-bioinformatics/ampliconseq/tree/48e81e68c12eac2e161b5fda80a6fbfed77eb709)

### Match pileup evidence to each called allele

```sh
java -jar omicsmatic.jar ampliconseq pileup-fractions \
  --variants calls.tsv --pileup-counts pileup-counts.tsv.gz --out fractions
```

`variants.tsv` retains the original calls and adds `Depth (pileup)`, `Alt depth (pileup)` and `Allele fraction (pileup)`. The join uses `ID` (library), `Amplicon`, `Chromosome`, `Position`, `Ref` and `Alt`. The pileup must supply the first four keys, `Reference base`, `A count`, `C count`, `G count`, `T count` and `Depth`. Keep the four base counts adjacent in their original order. The source divides the alternate-base count by the supplied depth. An unmatched indel, reference mismatch or position spelling such as `01` versus `1` produces missing fields. Repeated matching pileups produce repeated output rows. [Original pileup annotation](https://github.com/crukci-bioinformatics/ampliconseq/blob/48e81e68c12eac2e161b5fda80a6fbfed77eb709/bin/add_pileup_allele_fractions.R)

### Apply fitted noise thresholds

```sh
java -jar omicsmatic.jar ampliconseq apply-noise --variants fractions/variants.tsv \
  --position-thresholds position_thresholds.tsv --library-thresholds library_thresholds.tsv \
  --out filtered
```

Both threshold tables supply `Allele fraction threshold`. The first joins by `Amplicon, Chromosome, Position, Ref, Alt`. The second joins by `ID, Ref, Alt`. The output `variants.tsv` records the thresholds as `Position noise threshold` and `Library noise threshold`. A pileup fraction strictly below the corresponding threshold appends `position_noise` or `library_noise` to `Filters`. Equality passes that comparison. A missing fraction or threshold skips the corresponding test. Earlier filter names remain in order and an initial `PASS,` prefix is removed. The output retains each matching threshold row, including duplicates. The original estimator fits beta distributions to qualifying pileup observations and takes a high quantile. Use the original fitting command in the workflow guide to obtain those tables. [Original filter](https://github.com/crukci-bioinformatics/ampliconseq/blob/48e81e68c12eac2e161b5fda80a6fbfed77eb709/bin/apply_background_noise_filters.R) · [Original estimator](https://github.com/crukci-bioinformatics/ampliconseq/blob/48e81e68c12eac2e161b5fda80a6fbfed77eb709/bin/compute_background_noise_thresholds.R)

### Assign replicate confidence

```sh
java -jar omicsmatic.jar ampliconseq replicate-confidence --variants filtered/variants.tsv \
  --minimum-depth 100 --minimum-alt-depth 5 --out replicate-confidence
```

`confidence.tsv` groups the observed input rows by `Sample, Amplicon, Chromosome, Position, Ref, Alt`. `ConfidentCount` counts passing observations and `ReplicateCount` counts all supplied rows in the group. `Confidence` is high if every row passes, medium if some pass, and low if none pass. If a row’s passing status remains missing, the source’s `sum(Confident)` returns a missing count and confidence label for the group. A replicate absent from the input adds no observation, so one passing available row can produce high confidence. The output lists the grouping keys in ascending text order and places missing keys last. [Original confidence calculation](https://github.com/crukci-bioinformatics/ampliconseq/blob/48e81e68c12eac2e161b5fda80a6fbfed77eb709/bin/summarize_variants.R#L78-L97)

**Release 1.0 compares the two caller depth fields as text.** Its reader declares `Depth` and `Alt depth` as character columns. R coerces the numeric settings to strings when evaluating the comparisons. At the defaults, depth `9` passes the `100` comparison and alternate depth `10` fails the `5` comparison. A passing row also requires the exact filter string `PASS`. This native calculation reproduces those decisions and includes a warning in the result directory. The confidence projection exposes the group decision before the original summary's wide pivot, blacklist, VEP and primer-offset annotation joins.

The original reader trims surrounding whitespace in quoted and unquoted fields. For an annotation containing a literal tab, the native writer quotes the field so a TSV reader recovers its full text. Release 1.0 writes that tab unquoted, which gives the output record an extra field. The qualification tests this formatting difference separately from the complete source-table comparisons.

## Validation on observed human cell-line reads

The independent comparison used four NG-TAS libraries, each capped at 50,000 complete read pairs, and a 377-amplicon GRCh37 panel. The genuine original workflow produced 115,452 pileup rows across 14 chromosomes and 6,596 candidate records. The packaged pileup calculation matched 6,392 of those records to base observations. Every reported pileup field agreed with the original R calculation. The original estimator produced eight library thresholds and a header-only position table on this capped cohort. Applying those tables flagged 2,284 rows for library noise. All 3,298 replicate-confidence labels matched the original wide summary, including nine high, 493 medium and 2,796 low. The largest numerical difference across all three tables was 1.11 × 10⁻¹⁶. A separate controlled input produced six position-noise flags and tested threshold equality, duplicate keys and undefined confidence. [Aggregate comparison](NATIVE-COMPARISON.json) · [Public NG-TAS study](https://doi.org/10.1186/s13073-018-0611-9)

On all 12 complete 10-ng libraries, the original run supplied 346,356 pileup rows across 377 amplicons and 10,881 candidate rows across 367 amplicons. Of these candidates, 10,260 matched base observations. The original fit yielded 635 position thresholds and 115 library thresholds. The native filter reproduced all 1,520 position-noise flags and 5,858 library-noise flags. Every original confidence label agreed: 14 high, 847 medium and 2,766 low. The complete native comparisons covered 446,121 fields. Their maximum absolute numerical difference was 1.11 × 10⁻¹⁶. [Original and native table results](NATIVE-COMPARISON.json)

To repeat the comparison, point the verifier at the task work directory from one completed original Nextflow run. It reads the actual arguments recorded for the three R programs and checks their source digests. The output receipt contains aggregate counts and errors. The comparator also accepts a manifest of four explicit source tables when Nextflow intermediates are unavailable.

```sh
python3 tools/literature/ampliconseq/native_compare.py \
  --source /software/ampliconseq-1.0/bin --rscript /software/ampliconseq-1.0/bin/Rscript \
  --jar omicsmatic.jar --real-work /analysis/capped/tasks --whole-work /analysis/full/tasks --work new-comparison \
  --receipt native-comparison.json
```
