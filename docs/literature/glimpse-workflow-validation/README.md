# GLIMPSE workflow qualification

Qualification remains pending for [run 46550393786](https://github.com/robbyjo/OmicsMatic/actions/runs/46550393786). [Run 46542287984](https://github.com/robbyjo/OmicsMatic/actions/runs/46542287984)
completed with a GLIMPSE1 marker-admission failure at row 4,290; its GLIMPSE2
context passed the complete public workflow, fresh original comparisons and
all four refusal controls. The overall failed run cannot qualify the family.
The catalog remains at 201 scoped families. `CATALOG-TESTS.json` records eight
synthetic metadata-preservation tests; those tests provide no runtime credit.

The [current GLIMPSE2 context](GLIMPSE2-CONTEXT-46550393786.json) has passed both
whole-output comparisons across all 928,514 records and every ordered INFO/FORMAT
payload bit, together with all four complete-input refusal controls. Its native
artifact members have been checked against the completed manifest. GLIMPSE1
remains active; this single-context result grants no family or review credit.

HTSlib's synchronized reader can rank different alleles at the same position
differently from their reference-file order. Output admission now checks the
complete exact REF/ALT occurrence multiset at each coordinate, retains strict
coordinate order and preserves the original BCF bytes. Duplicate multiplicity,
missing alleles and unexpected alleles still fail. Final fresh-original
comparisons continue to require every ordered typed payload bit to match.
The correction and three additional regression tests require a new complete
run; earlier results and identities are not rewritten. Temporary control
artifacts now include phase BCFs and marker ledgers for direct diagnosis.

Both explicit original editions must complete the public CLI workflow against
fresh original stages on the whole chromosome 22 tutorial inputs. Every ordered
record and INFO/FORMAT payload bit must match. Missing-runtime, record-capacity,
late-task-index and owned-process-time refusals must leave no completed prefix.
The producing JAR, complete scientific source population, input populations and
all 250 frozen primary XML roles must agree with their recorded identities.

The current 201-family preservation check remains:

```text
python -B tools/literature/glimpse_dispatch_checkpoint.py
```

After the actual run and all three jobs finish successfully, capture its API
run/job metadata, complete context artifacts and Linux test artifact. The
assembler independently checks their populations, native manifest members,
process cleanup, source commit and full primary-source replay before creating a
new `QUALIFICATION.json`:

```text
python -B tools/literature/glimpse_workflow_qualification.py --private build/tool-audit-949 --run 46550393786 --xml-cache D:/projects/JLinAlg/build/literature-review/xml
```

Only then may `glimpse_workflow_catalog.py --apply` archive the exact predecessor
and add one scoped upstream family and three role reviews. Every earlier review,
unrelated paper observation, provider and raw author-version extraction must
remain exact. Source-only literature pages stay excluded from deployment. No
author-data reproduction, biological accuracy, execution-history authentication
or whole-goal completion follows from this software qualification.
