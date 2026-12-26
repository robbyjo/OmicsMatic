# Find a method within a paper's software workflow

The bundled `20261226-r2`, `20261226` and `20261225-r16` catalogs share a partial, reviewed method index. It links 60 records from 41 papers to 44 existing observations of clusterProfiler, coloc, IntOGen and iq. Each record has a role, a link to the primary article, a command or skip instruction, and limits on what can be reproduced.

**Read `WARNINGS.md` and `skipped.tsv` first.** A matching command can require additional files or an original runtime. Check `limits` in `methods.tsv` before using the command prefix. An unresolved function is marked `SKIP`. If the package is unavailable or installation is prohibited, skip the affected analysis. Searches never launch an analysis or installation.

## Find analyses

Run from a directory with the executable JAR. Use a new output directory for each search.

```sh
java -jar omicsmatic-0.4.1.jar omics-catalog search --paper P042 --method OncodriveFML --out component
java -jar omicsmatic-0.4.1.jar omics-catalog search --method GSEA --id clusterprofiler --out enrichment
java -jar omicsmatic-0.4.1.jar omics-catalog search --paper R053 --method susie --out multiple
java -jar omicsmatic-0.4.1.jar omics-catalog search --paper R053 --method abf --out single
java -jar omicsmatic-0.4.1.jar omics-catalog search --search oncodrive --out both
```

* `--method` matches a complete name or listed alias, ignoring case. It narrows both the observations and their exported method rows. The aliases are separated by vertical bars. For example, `susie` includes studies that describe a SuSiE and coloc combination without identifying an exact function.
* `--search` also checks partial names and aliases. It returns all reviewed methods on a matching observation unless `--method` restricts them. Searching P032 for GSEA also finds the gene-set provider and a plotting record that names gseaplot. Filter by the parent tool ID when needed.
* `--tool`, `--id`, `--family`, `--status`, `--edition` and `--release` describe the parent catalog entry. A component does not inherit a release number from its parent. Read `reported_version` for any more specific context. An empty field means the separate release was not established here.
* Without filters, `methods.tsv` lists all reviewed records. Use `observation_row` to join it to `observations.tsv`. This is the one-based row in the full observation table, excluding its header. Count each parent once. The original summary measures, independent software labels and family assignments stay unchanged.
* Earlier snapshots and user-supplied catalogs retain their original search behavior. They have no matching method review. Selecting `--method` with either is an input error. No results for a method means no matching reviewed records in that filter. Other studies can still use the method.

## Read the evidence

| Study | Interpretation and next step |
|---|---|
| [P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) | Seven component names lead to the same IntOGen observation. [Test three-dimensional mutation clustering with HotMAPS](intogen/HOTMAPS.md) using the original scripts with Java input and correction checks. [Prepare MutPanning input and filter gene results](intogen/MUTPANNING.md) using native Java and completed alignment evidence. [Run CBaSE](intogen/CBASE.md) using Java input preparation and the pinned IntOGen v2023 selection script. [Test coding mutation clusters with OncodriveCLUSTL](intogen/ONCODRIVECLUSTL.md) using the region-restricted triplet profile. [Test functional impact with OncodriveFML](intogen/ONCODRIVEFML.md) using the cohort signature and substitution scores. [Calculate SMRegions domain enrichment](intogen/SMREGIONS.md) from supplied mutations, intervals and reference sequence. [Fit weights](intogen/FIT.md) with their supplied output tables. Schulze and weighted Stouffer are separate combination steps. The original seven callers were not independently replayed. P169 only queried the driver database. |
| [P018](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823447/) | The article names clusterProfiler 4.10.0 for GSEA and overrepresentation, and 4.12.6 for a separate enrichGO use. The original observation retains 4.10.0. Use the paragraph-specific evidence before selecting a runtime. |
| [P032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) | The study names clusterProfiler 4.10.1 and msigdbr 7.5.1. Use the [archived GSEA profile](clusterprofiler410.md) for these defaults. The [general enrichment engine](omics-2023-2026/ENRICHMENT_WORKFLOWS.md) uses a different release. Obtain complete rankings and the matching memberships before historical comparisons. |
| [R053](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) | Single-instrument and multiple-instrument associations use different methods in the same paragraph. Check [ABF](coloc-signals.md) and [SuSiE](coloc-susie.md) separately. The shared prior stated for the single-instrument approach cannot fix a missing prior for the other approach. |
| P182 | The authors write `enrichr`. Confirm the function and package with the authors before execution. The index preserves this spelling and does not map it to `enricher`. |

The [reviewed table](../../src/main/resources/org/jlinalg/catalog-20261225-r16/methods.tsv) distinguishes components, functions, methods, modules, algorithms and unresolved names. [Source fingerprints](catalog-methods.json) identify the XML editions checked. The paragraph index is zero-based within the XML body's descendant `p` elements, including captions. The SHA-256 digest covers all descendant text joined in order with whitespace normalized to single spaces, encoded as UTF-8. A paragraph locates the method. Some details about scope, inputs and execution come from the linked observation and project guide.

## Recheck the packaged index

Run the [verifier](../../tools/literature/check_catalog_methods.py) from the project root using Python 3.11 or later. Use fresh paths. Add `--verify-articles` to fetch public article XML into memory and check the recorded paragraph fingerprints. The default test is offline.

```sh
python -B tools/literature/check_catalog_methods.py --jar build/cli/omicsmatic-0.4.1.jar --work method-check --out checked.json
```
