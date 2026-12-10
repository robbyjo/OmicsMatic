# Preparing spectral counts and selecting interactions

The SAINTexpress spectral-count engine uses one file for observations, one for preys and one for the purification design. OmicsMatic can prepare all three from a count matrix, then apply a study-defined threshold to the reported result table. The P032 study used BFDR ≤ 0.05. [Study source and comparisons](PAPERS.md) · [SAINTexpress portal and input documentation](https://www.saintexpress.org/)

```sh
java -jar omicsmatic.jar saintexpress prepare --counts counts.tsv --design design.tsv \
  --preys preys.tsv --zeros keep --out inputs
java -jar omicsmatic.jar saintexpress score-original --interactions inputs/interactions.txt \
  --prey inputs/prey.txt --bait inputs/bait.txt --binary /path/to/SAINTexpress-spc --out fit
java -jar omicsmatic.jar saintexpress select --list fit/list.txt --max-bfdr 0.05 --out calls
```

Use a new directory for each output. The tab-separated inputs have these layouts.

| Input | Required columns | Interpretation |
| --- | --- | --- |
| `counts.tsv` | `prey`, then run IDs | Each cell contains a count from 0 to 65,535 or a dot. The converter checks the original engine’s per-prey 16-bit sums. Column IDs connect observations to the run design even if their order differs. |
| `design.tsv` | `run`, `bait`, `role` | Give each purification a unique run ID. Replicates can share a bait. Use `T` for test runs and `C` for negative controls. |
| `preys.tsv` | `prey`, `length`, `gene` | A two-column table with either `length` or `gene` is also accepted. Include every quantified prey, including those observed only in controls. The complete annotation list is retained. |

**An explicit zero can create a tested bait–prey pair.** A dot leaves that run–prey observation out of the interaction file. By default, `0` writes an explicit zero, which can put the pair in the original engine’s output. Use `--zeros omit` when the matrix uses zero to encode absence. For a gene-only annotation the converter writes the original default length of zero alongside the supplied gene name, preserving numeric gene identifiers. The original engine uses gene aliases when it handles a bait’s self-observation.

**Selection uses the precision in the supplied table.** An original BFDR printed as `0.05` passes at 0.05. `selected.tsv` preserves every field and the original row order. `summary.tsv` gives the number tested, selected and exactly at threshold for each bait. This command also accepts header-only tables. A well-formed table can produce zero selections.

The release example contains 44 runs, 1,207 preys and 7,855 observed counts. Reordering the matrix columns and joining by run ID preserved every observation. The original engine returned the same 17 fields for all 5,521 bait–prey pairs after conversion. At BFDR ≤ 0.05 the selector kept 1,666 rows, including 49 exactly at the cutoff. [Executable comparison](TABLE-QUALIFICATION.json)

**SKIP3** identifies a missing input or runtime. Restore the indicated file or configure the original executable. **FAIL2** identifies malformed input or a failed analysis. Read the run’s `WARNINGS.md`, correct the reported field and retry in a new directory. [Original installation and diagnostic guide](ORIGINAL.md)
