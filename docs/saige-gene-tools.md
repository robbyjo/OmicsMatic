# SAIGE gene burden and SKAT-O workflows

`saige-gene-tools` runs the original SAIGE 1.5.2 gene tests with native Java checks of complete group membership, filtering, counts and result coverage. It reuses a completed typed `saige-tools` null-model bundle. Build the current source; this command is not a published release.

## Warnings and required actions

**Read `WARNINGS.md` before using results.** Missing, forbidden or changed runtime dependencies produce **SKIP3 / exit 3** and skip the dependent analysis. Prepare a permitted runtime separately, then rerun to a new directory. The analysis command never installs dependencies.

**Invalid input, upstream process failure, integrity mismatch or capacity failure produces FAIL2 / exit 2.** No completed result is admitted. Original inputs and failed partial outputs are retained; inspect `session.json`, the original logs and `partial/`, correct the named cause and use a new output directory.

**Unreportable statistics are withheld, not changed to zero.** Explicit `non_estimable: retain-with-ledger` preserves original source rows and leaves canonical P/effect/SE fields empty. It can produce a completed audit with **no reportable associations**. `non_estimable: error` fails instead. Neither omitted masks nor empty statistical fields establish a negative association.

**Original sparse storage and numerical limitations remain visible.** SAIGE 1.5.2 Step2 uses supplied stored MatrixMarket coordinates without reflecting a symmetric triangle. Earlier controlled source evidence retained 5,122 entries instead of 9,244 reflected entries and showed asymmetric conditioning covariance. Matching the source does not certify valid covariance or calibrated P values. Assess the original sparse model and diagnostics with a qualified analyst. The adapter does not repair the matrix; a separately declared full-GRM model is a different analysis.

The controlled quantitative sparse gene profile reported **77 PCG nonconvergence messages despite exit 0**. All 100 potentially affected rows were withheld. Two other profiles each returned one mask with `SE_Burden=Inf`; those masks and their dependent Cauchy summaries were withheld. The original rows, infinite values, failures and logs remain unchanged.

## Commands

Run original gene tests on Ubuntu 24.04 Linux x86-64, including Linux Java inside WSL:

```text
java -jar omicsmatic-0.4.1.jar saige-gene-tools   --recipe /analysis/gene.json   --home /opt/your-admitted-private-saige-home   --out /analysis/NEW-gene-results --timeout 3600
```

Verify a complete saved bundle on Windows or Linux without running R:

```text
java -jar EXACT-ORIGINAL-PRODUCING.jar saige-gene-tools   --verify /analysis/saved-gene-results --scratch /analysis/NEW-native-check
```

Repeat the original analysis with unchanged scientific settings and complete input bytes:

```text
java -jar EXACT-ORIGINAL-PRODUCING.jar saige-gene-tools   --replay /analysis/saved-gene-results --recipe /analysis/same-scientific-recipe.json   --home /opt/your-admitted-private-saige-home   --out /analysis/NEW-replay --scratch /analysis/NEW-parent-native-check
```

Replay permits relocation of input paths but requires every original BED/BIM/FAM, group-file and typed null-model member byte to match. It also requires every original scientific and capacity setting. It compares every original gene-table, marker-list, auxiliary single-variant diagnostic and completion-index byte. A mismatch retains the new failed attempt and admits no completed replay.

Keep the **exact producing JAR**, complete original fit bundle, input files, parent/replay bundles and diagnostics. Native verification needs the captured bundle and its exact JAR; it does not need the original host or live R. Fresh replay needs the complete original typed fit and inputs plus a healthy compatible runtime. Hashes establish consistency, not authenticity.

An ASCII-named UTF8 JSON `--options-file` can provide string-valued CLI options for Unicode paths; direct flags override them. Existing output and scratch directories are preserved.

## Explicit input recipe

The assembly declaration must match the completed typed null fit. This is a format example; replace paths and scientific choices with those appropriate to the study.

```json
{
  "version": 1,
  "operation": "gene",
  "model_bundle": "/analysis/completed-typed-null-fit",
  "genotypes": "/analysis/whole-genotypes",
  "genotype_coding": "diploid-autosomal-plink-bed",
  "assembly": "YOUR_EXPLICIT_ASSEMBLY_DECLARATION",
  "chromosome": "1",
  "allele_order": "alt-first",
  "cohort": {"extra_genotyped_samples": "allow-with-ledger"},
  "qc": {
    "min_maf": 0, "min_mac": 0.5, "max_missing": 0.15,
    "imputation": "best_guess", "invalid_marker_policy": "error",
    "dosage_zero_cutoff": 0, "dosage_zero_max_mac": 10
  },
  "method": {
    "test": "skato", "spa_cutoff": 2, "resampling_max_mac": 4,
    "non_estimable": "retain-with-ledger"
  },
  "groups": {
    "file": "/analysis/original.groups",
    "annotation_masks": ["A;B", "A", "B"],
    "max_mafs": [0.001, 0.01, 0.5],
    "collapse_max_mac": 10, "weights": "beta-1-25",
    "min_burden_mac": 5, "unmatched_members": "error"
  },
  "resources": {
    "threads": 1, "variants_per_chunk": 10000,
    "groups_per_chunk": 200, "covariance_markers_per_chunk": 100,
    "max_samples": 10000, "max_variants": 10000,
    "max_input_bytes": 1000000000, "max_genotype_cells": 100000000,
    "max_model_cells": 10000000, "max_result_bytes": 10000000,
    "max_groups": 100, "max_variant_occurrences": 10000,
    "max_group_genotype_cells": 1000000, "max_audit_genotype_cells": 100000000
  }
}
```

Every model IID must be present. Extra genotype participants require the declared policy and remain outside the model. IID matching, original identifiers and original allele order are preserved; biological REF/ALT, strand, ploidy, annotation validity and genome build are not inferred. Whole physical genotype/model/group files are captured. Declared limits fail the complete analysis rather than dropping a prefix, mask or participant subset. Closed evidence is limited to 4,096 file/directory members.

`test` is `skato` or `burden`. The bounded profile uses original covariate projection with fast testing and Firth effects disabled. Imputation is `best_guess`, `mean` or `major-homozygote` (original `minor`). Gene QC uses **post-imputation** MAF/MAC, distinct from the existing single-variant workflow's two QC stages.

Weights are `beta-1-25`, `equal` or `custom-nonnegative`. Equal weighting explicitly overrides supplied weight tokens. Custom weights require a uniform three-line group-file layout; beta weighting uses two lines. Signed weights are outside the qualified numerical profile: the retained genuine signed-weight run failed inside original R with “non-conformable arrays.” Other weight/parameter combinations require separate qualification.

## Literal group membership

Two-line format, with original BIM IDs:

```text
GENE0001 var rs001 rs002
GENE0001 anno A B
```

For custom weights, append a corresponding `GENE0001 weight 1 0.5` line for every group. Names, leading zeroes, annotations, weight tokens and order are preserved during format inspection. Analysis refuses duplicate gene/member IDs and tied genomic positions in this bounded profile; it does not rename or deduplicate them. A supplied coordinate-like label does not establish a BIM-ID match. Explicit `unmatched_members: allow-with-ledger` retains a ledger of absent original IDs; it does not invent coordinates or alleles.

Annotation masks are literal semicolon unions. MAF limits must be strictly increasing. Ultra-rare variants collapse using the original **maximum minor dosage per participant**, retaining dosage two. Custom weights affect the ultra-rare maximum; rare-variant MAC counts retain the source's distinct unweighted meaning. Native checks preserve the original cleanup/count operation order rather than replacing it with carrier counts or sums of duplicate carriers.

## Outputs and verification scope

- `gene-associations.tsv`: canonical original rows with admission status/reason; unreportable P/effect/SE fields are empty.
- `original-gene-results.tsv`: untouched original results, including `NA`, `Inf` or other source values.
- `gene-result-audit.tsv`: each returned row's reportability and reason.
- `gene-mask-ledger.tsv`: every declared mask and its expected result or omission, rare/ultra-rare membership and counts.
- `gene-member-ledger.tsv`, `gene-variant-ledger.tsv`, `genotype-sample-ledger.tsv`: complete input decisions.
- `original-group-format.json`, `native-audit.json`, `session.json`, `manifest.yaml`, `producer.json`, `capture-files.json`: source, model, process, count, complete capture and exact-JAR evidence.
- `WARNINGS.md`, `analysis-status.json`, `results.json`: warnings, execution status and scientific outcome. A failed/skipped attempt has no top-level completed results.

The original `.singleAssoc.txt` file is an **unadmitted diagnostic**, not a separately validated single-variant analysis. Use `saige-tools` operation `single` for that purpose.

Native validation covers complete membership, the expected row population, source marker order, gene QC, collapse and printed counts. Positive decimal P fields are checked without converting values below Java double range to zero. **SKAT/SKAT-O, Cauchy combination, SPA, PCG, mixed-model fitting and effect/SE estimation remain upstream.** These checks are not an independent estimator fit or calibration certificate.

## Retained validation and paper roles

The five whole-workflow profiles use the original complete 10,000-participant/100-marker example genotype, whole original typed 1,000-participant models and predeclared synthetic annotation masks. Extra genotype samples are explicitly ledgered; the physical genotype files were not reduced. These are controlled software fixtures, not author biological data.

| Original profile | Source rows | Withheld rows |
| --- | ---: | ---: |
| Binary full-GRM / 22-LOCO / SKAT-O / beta | 100 | 2 |
| Binary full-GRM / 22-LOCO / burden / equal | 74 | 0 |
| Quantitative IRNT / sparse / SKAT-O / beta | 100 | 100 |
| Binary sparse / categorical ratios / SKAT-O / custom positive | 100 | 2 |
| Quantitative IRNT / full-GRM / SKAT-O / beta | 100 | 0 |

All five source profiles and five strict whole-input replays passed native verification on Windows and Linux. Eighteen genuine original R format cases, including compressed files and literal Unicode whitespace, were compared on both hosts; the whole-workflow profiles use plaintext group files. Native grammar classes are byte-identical to that original format-validation producer. There are 28 gene tests within 118 passing SAIGE tests, ten public refusal controls, and six direct native semantic controls per host. Final global-command qualification adds three source/native profiles while every other packaged class remains unchanged, plus wrong-producing-JAR and Windows-source refusal controls.

The initial private validation driver incorrectly assumed that nonsparse profiles had zero unreportable rows. Original `SE_Burden=Inf` and the original R formula disproved that assumption. Its failed attempt remains retained; a separate Decimal/source-log oracle verifies every canonical withholding decision. No original source, model, input or expected source output was changed.

P106 ([DOI](https://doi.org/10.1038/s41588-025-02403-y), PMC12695641) uses SAIGE-GENE+ as a comparator to Meta-SAIGE across binary and continuous traits. P141 ([DOI](https://doi.org/10.1038/s41588-026-02705-9), PMC13553284) uses burden/SKAT-O gene selection for rare-variant PRS. Neither established its exact SAIGE-GENE+ version. The selected 1.5.2 runtime does not establish historical equivalence. Meta-SAIGE, PRS training, author input/annotation/model choices, conditional/dosage/nonautosomal/signed-weight cases, unqualified combinations and whole papers remain open.

This is **one scoped upstream family**, with zero extra native-family or paper-review credit. See [qualification](literature/saige-gene-workflow-validation/QUALIFICATION.json) and [source-role coverage](literature/omics-2023-2026/saige-gene-workflow-coverage.json). The full 250-paper objective remains active; unfinished literature pages remain excluded from website publication.
