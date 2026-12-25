# PRS-CS synthetic command examples

Run a current [native Java workflow](../../docs/literature/prs-cs-native.md) from the project root.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar prs-cs-tools --engine native --options-file examples/prs-cs-tools/current-beta-se-auto-both.json --out demo-prs-cs
```

Keep the original Python engine as the default for existing recipes. The [historical workflow guide](../../docs/literature/omics-2023-2026/PRSCS_WORKFLOWS.md) records the original development qualification.

These examples contain synthetic data. Twenty variants enter the model from
25 target rows and 26 summary rows. The supplied two-chromosome LD matrices are
synthetic correlations. Sampling settings 40 iterations, 20 burn-in and thinning 5
exercise the software; scientific work needs its own justified schedule and
assessment of chain stability and predictive performance.

For the original engine, install a permitted private runtime, set
`JLINALG_PRSCS_HOME` and run the recipe from the repository root.

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar prs-cs-tools --engine original `
  --options-file examples/prs-cs-tools/current-beta-se-auto-both.json `
  --out build/prscs-example-new-attempt
```

Read `WARNINGS.md`, `analysis-status.json`, `session.yaml` and the variant/input
ledgers before using any output. Missing, changed or forbidden dependencies skip
with exit 3 and explain setup recovery. Input, process and numerical validation
failures return exit 2. Analysis never installs software or downloads a panel.

| Recipe | Operation |
|---|---|
| `current-beta-se-auto-both.json` | Current source; auto shrinkage, standardized-genotype means and draws, psi, explicit per-allele mean-weight export. |
| `current-or-se-fixed-mean.json` | Current source; OR/SE(logOR), fixed phi, per-allele means and psi. |
| `current-beta-p-fixed-draws.json` | Current source; fixed phi, standardized retained draws, explicit original P floor, no psi. |
| `legacy110-or-p-auto-mean.json` | Explicit historical 1.1.0 reproduction; auto shrinkage, per-allele means and psi. |
| `legacy100-beta-p-auto-mean.json` | Explicit historical 1.0.0 reproduction; auto shrinkage, standardized means and explicit per-allele export. |
| `legacy100-or-p-fixed-mean.json` | Explicit historical 1.0.0 reproduction; fixed phi and per-allele means. |

**Historical recipes explicitly opt into offline reproduction with Python 3.10.11,
which is out of support.** Use a compatible separately pinned current-source
environment for new analyses. Preserve sealed environments and use a new home
when selecting additional profiles or repairing a changed installation.

The P-format fixtures intentionally include zero/extreme P values. Their recipes
explicitly permit the upstream1e-323 floor; raw input tokens remain retained.
BETA/SE or OR/SE with a compatible profile avoids reconstructing effect magnitude
from a floored P value. Effect frequencies in exports come from the supplied
synthetic LD panel and are not target-cohort estimates.

`provenance.json` records input and recipe hashes. The independently frozen
original results are in `src/test/resources/org/jlinalg/genetics/prscs-reference`.
