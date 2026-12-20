# Infer protein groups from observed peptide mappings

**Licensed MaxQuant execution remains pending.** This native Java calculation starts with identified peptides. It cannot recover missing protein mappings, estimate protein FDR, filter site-only groups or identify spectra. Keep the original reverse, contaminant and site flags alongside the results. For the published P144 reporter totals use [aggregate with the original group IDs and unique flags](maxquant-tmt.md). **Inferring uniqueness changes 212 of 9,109 matched group totals.**

## Run the calculation

```sh
java -Xmx2g -jar "$JAR" maxquant-tmt infer --peptides peptides.txt --out inferred
java -Xmx2g -jar "$JAR" maxquant-tmt infer --peptides mappings.tsv.gz --reporters none --out groups-only
```

Use a new output directory each time. The tab-separated input needs one row per distinct unmodified sequence. Supply a nonnegative integer `id`, uppercase `Sequence`, semicolon-separated distinct accessions in `Proteins`, and a nonnegative decimal `Score` or literal `NaN`. An empty protein list leaves that peptide unmapped. IDs and sequences must each be unique. The default `--reporters tmt10` also needs all 10 numbered columns in each of the `Reporter intensity`, `Reporter intensity corrected` and `Reporter intensity count` families. Select `none` to omit measurements. Published membership, leading accession, uniqueness and razor annotations are ignored.

| Outcome | Action |
| --- | --- |
| **SKIP3** | Restore the missing readable input. Skip the run if access is unavailable. |
| **FAIL2** | Check headers, duplicate sequences and accessions, numeric fields, channel completeness and output location. Retry in a fresh directory. |
| **NO_RESULT** | No mapped peptides. Inspect blank protein lists before using any output. |
| **WARNING** | Read `WARNINGS.md` and `analysis-status.json`. Check possible memberships, omitted signals and unresolved ties before downstream comparisons. |

## Read the outputs

1. Group accessions with identical sets of observed peptides. Keep every maximal set, meaning one that is not a strict subset of another. The alphabetically first co-leader labels the group. Review all leaders in `groups.tsv`. The label does not resolve which protein was present.
2. For each protein, `proteins.tsv` lists every maximal group containing all its peptides. A single compatible group gives certain membership under this model. Multiple compatible groups give possible memberships. Majority status requires at least half the group's observed peptides. Both certain and possible majority memberships are reported for each group.
3. In `assignments.tsv`, a peptide belonging to one maximal group is `UNIQUE`. For shared peptides the group with the most distinct sequences wins (`COUNT`). Among tied leaders the largest sum of peptide scores wins (`SCORE`). A missing score in any tied top group (`MISSING_SCORE`) or equal best sums (`TIE`) leaves the owner blank. Missing scores remain visible as `NA` group sums. Unmapped peptides have no owner.
4. The `unique.tsv` table sums signals for inferred unique peptides. The `razor.tsv` table adds resolved shared peptides, each once at its owner. Both use the supplied unnormalized channels. `selected` includes selected peptides with zero signal. The `summary.tsv` table counts all decisions including unresolved and unmapped rows.

The [MaxQuant protocol, Box 1](https://macromolecule-child.rockefeller.edu/scientific/MaxQuant/Nature%20protocols%202016%20Tyanova.pdf#page=3) describes subset grouping and the count and score priority. The [output definitions](https://cox-labs.github.io/coxdocs/output_tables.html) describe unmodified sequences and majority IDs. Summing the supplied scores is a reconstruction informed by [later public code](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/MqUtil/Ms/Data/TmpProteinGroup.cs#L62-L68). The exact 1.6.14.0 scoring and final tie rules are unverified.

## Evidence and limits for P144

The [Nature Genetics methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) report MaxQuant 1.6.14.0 and TMT10. The [PXD057390](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) settings specify unique peptides for quantification and enable razor protein FDR. Razor sums here are an alternative calculation. The published abundance comparison uses the unique selection.

The comparison uses 99,225 peptide rows. A second run removes all unneeded columns, reverses accession lists and shuffles rows. The six output tables match byte for byte. The [independent calculation](maxquant-tmt/inference_reference.py) checks each Java grouping and decision before comparing to the released annotations.

| Check | Result |
| --- | --- |
| Group support | 21,870 observed proteins give 15,308 distinct support sets and 9,111 maximal groups. 2,858 groups have multiple co-leaders. |
| Exact peptide sets | 9,109 inferred groups match a released group among 9,280. The unmatched released groups include 169 reverse groups and groups 9153 and 9201. Two inferred groups have no exact match. |
| Protein membership | Among the 9,109 pairs, 8,809 certain member sets match exactly and 9,042 are compatible when possible members are allowed. All 703 ambiguous proteins include the published choice among their alternatives. For 245 the published choice has fewer peptides than another option. |
| Majority | 9,032 exact sets and 9,107 compatible sets. Review groups 5569 and 5940. The released group table contains 583 proteins absent from the observed mappings. |
| Shared among inferred groups | 6,211 owners by count and 1,868 by score. All 8,079 resolved owners match the publication. IDs 88254 and 88255 lack complete scores for the tie. |
| Unmapped | 223 empty protein lists, including 221 flagged reverse. Inspect IDs 60263 and 76137 separately. Six mapped peptides have a different set of links to published groups. |
| Quantification | Independent sums match all 273,330 cells for each selection. With the released unique flags, all 9,280 published groups agree within printed precision. Inferring uniqueness changes selection for 776 peptides across 293 paired groups. Of these peptides, 591 carry signal. The 212 affected totals differ in 4,240 intensity and 2,120 count cells. |

For the published comparison, counts must match exactly. The absolute intensity tolerance adds half a unit in the fifth significant digit for each nonzero selected measurement and printed total, plus a numerical margin of `1e-10 × max(1, total)`. Java sums of the same input measurements must independently agree to relative tolerance `2e-12`.

## Repeat the public comparison

Use Python 3.11 or later and a packaged OmicsMatic JAR. The first command downloads four [pinned study files](maxquant-tmt/sources.json) using HTTP ranges. Skip it if those exact files are already available. Use an empty destination path for the download and a new report filename.

```sh
python -B docs/literature/maxquant-tmt/verify_inference.py --fetch p144-inputs
python -B docs/literature/maxquant-tmt/verify_inference.py --jar "$JAR" --inputs p144-inputs --out comparison.json
```

A passing comparison includes the documented differences. Inspect `reference.publication` and `signals` in the JSON before using the results. The verifier also checks missing and duplicate inputs and rejects partial output.
