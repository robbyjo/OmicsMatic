# Qualified original GLIMPSE workflows

[Run 46550393786](https://github.com/robbyjo/OmicsMatic/actions/runs/46550393786)
completed successfully at source snapshot ba8c337e3e5ed01be87d47da86f6f0f8d565fde6.
The [qualification](QUALIFICATION.json) binds the actual producing JAR, 49
scientific/build source files, all 250 frozen primary XMLs, complete artifact
manifests and original-process cleanup records.

| Original edition | Complete final records | Original chunks / commands | Verified archived native files | Fresh-original comparisons |
| --- | ---: | ---: | ---: | --- |
| 1.1.1 | 929,834 | 28 / 31 | 227 | Ligated, solved and phased GT with original GP |
| 2.0.1 | 928,514 | 16 / 34 | 213 | Ligated and final |

Every ordered marker and INFO/FORMAT payload bit matched. Both editions passed
all four complete-input refusal cases: missing runtime, record capacity, a
corrupt index in a later task, and owned-process wall expiry. Refused cohorts
admitted no completed prefix, and no owned processes survived cleanup. All 106
focused Java tests passed on Windows and Linux. Eight additional metadata tests
check preservation; those synthetic tests alone grant no runtime credit.

The controls use all 3,199 prepared reference samples and 929,834 source reference
variants, complete original NA12878 likelihoods or its entire 1x BAM, and every
original chunk. No extra genomic, read or sample subset was taken. GLIMPSE2's
1,320 monomorphic-site exclusions follow its original default. The source
likelihood fields and upstream output bytes remain unchanged. At shared
coordinates, output admission verifies exact allele multiplicities while
preserving the original synchronized reader's ordering.

The catalog adds one scoped upstream family and three source-reviewed uses.
All 2,073 preceding reviews, unrelated paper observations, provider definitions
and raw author-version extractions remain exact. It now contains 202 scoped
families (37 native, 165 upstream), 2,076 reviewed uses and 668 pending uses;
230 labels remain missing. Native integrity helpers add no extra family credit.

The complete current catalog and archived predecessor can be checked with:

```text
python -B tools/literature/glimpse_workflow_catalog.py
python -B -m unittest discover -s tools/literature -p test_glimpse_workflow_catalog.py -v
```

The assembler created the qualification only after the actual run and all three
jobs completed successfully. It independently checked both complete context
archives, all 440 archived native members, actual Linux test XMLs, the matching
Windows test record and the full primary-source replay. The exact 201-family
metadata predecessor is retained in the admission archive.

Earlier single-context records remain unchanged historical snapshots.
[Run 46542287984](https://github.com/robbyjo/OmicsMatic/actions/runs/46542287984)
remains failed, including its GLIMPSE1 refusal at row 4,290. The
[marker-order investigation](MARKER-ORDER-20261201.json) preserves the available
witness and its limits. The [superseded-copy cleanup](CLEANUP-20261201-SUPERSEDED-GLIMPSE2.json)
records retirement of the older GLIMPSE2 copy and build after complete final
record/marker/FORMAT witnesses matched the new verified result.

**Warnings and required actions:** use the [guide](../../glimpse-development.md).
Missing, forbidden or unsupported prerequisites are SKIP3/exit3: skip dependent
analysis and supply the exact permitted runtime or pinned offline files using
separate setup. Keep local WSL disabled. Invalid data, integrity, capacity,
numerical or process failures are FAIL2/exit2: no completed cohort prefix;
preserve inputs and partial outputs, inspect every original log and diagnose
before retrying in a new directory. Never repair IDs/alleles/counts, normalize
probabilities, drop inputs, substitute editions or refresh saved identities.

This qualifies the declared software configurations. Historical author recipes,
whole-paper reproduction, biological accuracy, authenticated execution history
and reproducible source-to-binary builds remain unproven. Source-only literature
pages remain excluded from deployment. The full 250-paper implementation goal
remains active.
