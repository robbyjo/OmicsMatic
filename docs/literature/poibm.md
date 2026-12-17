# POIBM count adjustment for R006

The [R006 human AML study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/)
describes batch adjustment in [Supplementary Methods, PDF page 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=8).
The native Java command fits the full-overlap [POIBM model](https://pmc.ncbi.nlm.nih.gov/articles/PMC9048693/)
and maps the CD source counts into the A target space. This step is separate
from the paper's ComBat correction of log2 CPM for clustering.

```sh
java -jar omicsmatic.jar poibm adjust --counts counts.tsv --batches samples.tsv --out adjusted-run
```

## Prepare raw count tables

Use tab-separated files with headers. Supply one unique `gene` per row and
a `protein_coding` annotation of 1 or 0 for every gene. All other columns
are sample counts. The command requires finite nonnegative integers up to
2,147,483,647 per cell. Use the complete library for the default filters.
The small synthetic example below illustrates the format.

```tsv
gene	protein_coding	A1	CD1	A2	CD2
G1	1	6600000	7500000	7000000	7600000
G2	1	2400000	2900000	3400000	2600000
G3	0	1500000	900000	1200000	1300000
```

Assign exactly one batch to each sample by name. The labels determine
the direction of the correction. Table order does not determine membership.

```tsv
sample	batch
A1	target
A2	target
CD1	source
CD2	source
```

The default `--filter r006` retains samples with at least 10 million total
counts and at least 60% of counts from protein-coding genes. It then keeps a
gene if its mean CPM is at least 0.5 in **either** retained batch. CPM uses
each retained sample's total before gene filtering. Noncoding genes still
participate in the model when they pass the CPM criterion. Use
`--filter none` for an already filtered table. The annotation column is still
required for that mode.

## Interpret outputs

- `samples.tsv` lists input samples, direction, library and coding totals
  and retention. `excluded.tsv` identifies genes below the CPM threshold.
- `factors.tsv` lists the canonical gene multipliers with mean one.
  `adjusted.tsv` contains each retained source count multiplied by its
  gene factor. `rounded.tsv` applies nearest-integer rounding with ties to
  even, following R. Both matrices preserve input gene and source-column
  order. To combine batches, select matching retained genes and target
  samples from your original table. Do not multiply the target counts.
- `manifest.yaml` records input hashes, QC mode, model settings, iterations
  and the final negative log likelihood. Review `analysis-status.json` and
  any `WARNINGS.md` before further use. A zero factor zeros all source
  counts for that gene. Check the target coverage and retained libraries.

**SKIP3** indicates a missing file. Restore it and use a new output directory.
**FAIL2** can indicate an invalid count, incomplete sample map, an empty
batch after filtering, an empty retained library or a nonfinite fit. Check
the input, group assignment and coverage before retrying. Neither condition
publishes partial correction tables.

## Model scope and comparison

The [upstream R wrapper](https://bitbucket.org/anthakki/poibm/src/6e187db289c13a2864ffcc9b473b1c856194a819/r/poibm/R/poibm.R)
and [C backend](https://bitbucket.org/anthakki/poibm/src/6e187db289c13a2864ffcc9b473b1c856194a819/r/poibm/src/poibm.c)
are pinned to POIBM 0.9.0, commit `6e187db289c13a2864ffcc9b473b1c856194a819`,
which predates the study's reported source download. The study does not
provide a commit hash. The command implements the study's full shared
phenotype setting, rho = 1, with 100 EM iterations at most. At full overlap,
the R wrapper caps the requested 20 restarts at one and includes every
sample. Ten alternating log-scale weight normalizations occur per iteration.
The implementation retains the final update when the objective stops
improving. It does not implement partial overlap, optional reweighting or
latent profile export. The dense fit evaluates all target–source pairs for
each retained gene per iteration. Allow for this cost on large tables.

The [verifier](poibm/verify.py) compiles the pinned C file and runs
[the R comparison](poibm/reference.R) using the upstream fit and apply
functions. Copy the two linked files to a private directory as
`poibm.R` and `poibm.c` with original line endings. The verifier checks
both SHA-256 hashes. Use R with development headers. On Windows x64,
install `ziglang==0.13.0` with pip into the private directory's `tool`
subdirectory. A temporary header includes the Windows declaration of
`alloca`. On Unix the verifier uses `R CMD SHLIB`. The Java analysis itself
needs neither R nor a compiler.

```sh
python docs/literature/poibm/verify.py --java /path/to/java --jar omicsmatic.jar \
  --rscript /path/to/Rscript --source /private/poibm --work new-check --receipt new-receipt.json
```

Two synthetic human count fixtures cover interleaved source and target
columns, a reversed mapping table, zero entries, both library filters
and a gene retained by one batch alone. The comparison checks 11 factors
and 22 adjusted counts with relative tolerance 1e-8 and absolute tolerance
1e-10, plus exact sample decisions, excluded genes and all 22 rounded
counts. Missing mapping and invalid filter cases must withhold all tables.
These tests do not reproduce the study cohort or establish a clinical result.
