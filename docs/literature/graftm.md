# GraftM placement assignments and P054 marker abundances

[Microflora Danica](https://doi.org/10.1038/s41586-025-09794-2) used GraftM 0.14 in its gene-centric study of Danish environmental samples. OmicsMatic implements two operations on prepared inputs in Java. They can be used independently. See the [aggregate checks and input hashes](graftm/RESULTS.json).

**Scope.** The authors released count tables and taxonomy labels. Their original placement probabilities are absent from the [study archive](https://zenodo.org/records/17162544). The assignment comparisons use artificial probabilities. The abundance comparison uses the four published count tables. The implementation does not perform raw read processing, alignment, search, paired-read reconciliation, tree inference or the study's later manual clade aggregation.

## Assign classified placements

Use a new directory for each run. The Java commands require only the packaged JAR and prepared data.

```sh
java -jar omicsmatic-0.4.1.jar graftm classify --taxonomy taxonomy.csv --placements classified.json --out calls
```

* Start the taxonomy CSV with `tax_id,parent_id,rank,tax_name,root` followed by rank columns. Populate all five initial fields for compatibility with the original CSV reader. Use unique string IDs and the literal root value `Root`. Empty lower ranks are omitted. Do not include commas or semicolons within rank names.
* Provide JSON with `fields` and `placements`. The first field must be `classification`. Include `like_weight_ratio` exactly once. Raw edge numbers are unsupported. Each `p` row follows the field order and uses a string ID or null and a finite nonnegative weight. Each `nm` entry contains a name ending in `_INDEX` and a positive multiplicity.
* By default the final suffix supplies the sample label. To control sample names and column order, supply `--samples map.tsv` with tab-separated columns `index` and `sample`. Each must be unique. List every observed index. An unused mapped sample gets a zero column. Each read name must be unique within its sample. Use exact, unpadded names without quotes or control characters.

For example, use this CSV and JSON to check the strict threshold at 0.75.

```csv
tax_id,parent_id,rank,tax_name,root,group,label
a,1,species,X,Root,Group,X
b,1,species,Y,Root,Group,Y
```

```json
{"fields":["classification","like_weight_ratio"],"placements":[{"p":[["a",0.75],["b",0.25]],"nm":[["example_0",1]]}]}
```

The default call is `Root; Group`. With `--mode resolve`, the call is `Root; Group; X`. Both modes sum weights for repeated IDs. With just one known ID the raw sum must be at least 0.75, including in resolve mode. With multiple IDs the algorithm normalizes the known weights and accumulates confidence at each rank. The default `--mode cutoff` keeps a rank only when its best confidence exceeds `--cutoff` (default 0.75, range 0 to 1). Ties favor the lexicographically larger label. Resolve mode instead uses descending confidence and requires a non-root candidate's first recorded parent to have been selected.

Read `assignments.tsv` for the sample, read, lineage and confidence at each reported rank. The GraftM-style `combined_count_table.txt` has a numeric `#ID`, one column per sample and `ConsensusLineage` last. Each name contributes one count regardless of multiplicity. Inspect warnings for ignored unknown IDs and non-unit multiplicities. A group with no known ID or insufficient confidence fails the run.

## Calculate abundance from prepared counts

```sh
java -jar omicsmatic-0.4.1.jar graftm abundance --counts counts.tsv --marker bac_amoA --depth depth.tsv --pairs pairs.tsv --out abundance
```

Accepts the preceding GraftM table or the study layout with `ConsensusLineage` first, then sample columns. Supply nonnegative integer counts, distinct rooted lineages and a depth TSV headed `sample` and `after_total_reads`. The optional bacterial library map has `first`, `second`, `sample` columns. It adds two distinct library columns under one new name before the join. Each library may occur only once. Omit this option for precombined data and other markers.

The [authors' normalization script, lines 17–251](https://github.com/KalinkaKnudsen/mfd_nitrifiers/blob/441af48a0dc34ae00b35ef1324f5b96ebad42e18/R_scripts/01_normalising_and_aggregating_nitrifier_genes.R#L17-L251) uses half the total depth for the forward direction. For depths of at least 500,000, divide the count by the product of forward depth in millions and marker length in kilobases.

| Marker | Length (nt) | Root-only label | Lineages | Selected | Eligible samples without counts |
| --- | ---: | --- | ---: | ---: | ---: |
| bac_amoA | 744 | Root_bac | 33 | 8 | 0 |
| arch_amoA | 648 | Root_arc | 30 | 30 | 1,348 |
| pNXR | 3,411 | Root_pNXR | 27 | 20 | 0 |
| cNXR | 4,092 | Root_cNXR | 39 | 16 | 38 |

**Missing counts require a decision.** By default, an eligible sample without a count column fails the analysis. Check identifiers, depth roster and library pairs first. Use `--absent zero` only to deliberately apply the study's zero fill. The resulting zeros reflect missing observations. Review `samples.tsv` for every depth, match and retention flag, and `unmatched.tsv` for omissions on each side of the join. A completely unmatched roster fails even with zero fill. Only retained rows appear in `rpkm.tsv` and `selected.tsv`. The latter keeps lineages matching the authors' eleven case-insensitive prefixes, in input order.

## Reproduce the checks

Use [GraftM v0.14.0](https://github.com/geronimp/graftM/tree/b33a9c42878ae0d5ae50abf522548aa6a6ac2155) as `graftm-src` and [Nitrifiers.tar.gz](https://zenodo.org/records/17162544/files/Nitrifiers.tar.gz) from the public deposit. The scripts use Python's standard library and base R. The shell loop assumes the JAR is in the current directory.

```sh
python3 tools/literature/graftm/danica.py Nitrifiers.tar.gz inputs
python3 tools/literature/graftm/verify.py --java java --jar omicsmatic-0.4.1.jar --source graftm-src --inputs inputs --out comparison
mkdir results
for marker in bac_amoA arch_amoA pNXR cNXR
do
  set --
  if [ "$marker" = bac_amoA ]; then set -- --pairs inputs/pairs.tsv; fi
  java -Xmx2g -jar omicsmatic-0.4.1.jar graftm abundance --counts "inputs/${marker}_combined_count_table_e10.txt" --marker "$marker" --depth inputs/depth.tsv --absent zero "$@" --out "results/$marker" || exit $?
done
Rscript --vanilla tools/literature/graftm/abundance.R inputs results summary.tsv
```

The extractor verifies the archive hash and prepares only the required tables. It joins 10,683 samples and maps 1,214 pairs of bacterial libraries. The depth filter removes 330 samples, including five with zero depth. The independent R calculation checked 1,335,537 values across 10,353 retained samples and 129 lineages, including the 766,122 values in the selected subset. Maximum absolute error was below 3.6 × 10⁻¹⁵.

The placement verifier checks source hashes and invokes the upstream `Classify.assignPlacement` method. It loads the unchanged `Stats_And_Summary` class from the parsed source for the tabular writer, avoiding unrelated plotting and BIOM dependencies. Across all 140 taxonomy IDs and both modes, 17,790 assignments and 57,006 confidence values agreed exactly. All eight tabular outputs matched byte for byte. This verifies the prepared-input operations only.

**If a run fails or is skipped**, inspect standard error, `WARNINGS.md` and `analysis-status.json` where available. Exit 3 means a required file is unavailable. Restore it or leave that analysis skipped. Exit 2 means correct the indicated input, IDs or options before retrying in a fresh directory. A successful run can still have omissions. Review all warnings before interpretation. If an independent validation prerequisite cannot be installed, skip that comparison and leave it unverified.
