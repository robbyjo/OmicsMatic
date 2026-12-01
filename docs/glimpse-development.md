# GLIMPSE imputation and phasing (development)

**Scoped workflow qualification passed for original 1.1.1 and 2.0.1.**
[Run 46550393786](https://github.com/robbyjo/OmicsMatic/actions/runs/46550393786)
completed successfully, including the actual public JAR workflows, fresh original
stages and complete-input refusal controls. All 106 focused regression tests pass
on Windows and Linux. Catalog admission adds one upstream family and three paper
reviews, bringing the catalog to 202 scoped families: 37 native and 165 upstream.
The commands below refer to the executable JAR built from this source checkout.

The [qualification](literature/glimpse-workflow-validation/QUALIFICATION.json)
records complete comparisons over 929,834 GLIMPSE1 and 928,514 GLIMPSE2 records,
including every ordered INFO/FORMAT payload bit. Each edition passed all four
complete-input refusal controls. This validates the declared whole-source chr22
tutorial configurations; historical author recipes, other configurations and
biological accuracy remain separate.

**Warnings and required actions**

| Outcome | Meaning | Required action |
| --- | --- | --- |
| SKIP3 / exit3 | A prerequisite is missing, forbidden or unsupported. | Skip the dependent analysis. Supply the exact permitted Linux x86_64 AVX2 runtime or pinned offline files through separate setup. Keep local WSL disabled. |
| FAIL2 / exit2 | Invalid input, integrity, capacity, numerical or original-process failure. | Inspect WARNINGS.md, FAILURE.json and every original process log. Preserve original inputs and partial outputs, diagnose the cause, then retry in a new output directory. No completed cohort prefix is admitted. |
| Completed cohort | Every declared task and its required original outputs passed the workflow checks. | Read WARNINGS.md before interpreting results. Completion does not establish biological accuracy, an author recipe or a reproduced paper. |

Do not refresh saved identities, patch original executables, rename biological
identifiers, repair alleles/counts, normalize probabilities, drop input records
or automatically substitute editions to make a run pass. Missing likelihoods,
reference-only calls and no-read outcomes do not establish biological absence.

## Export setup and run a complete request

~~~text
java -jar omicsmatic-0.4.1.jar glimpse-tools --help
java -jar omicsmatic-0.4.1.jar glimpse-tools --export-setup /private/NEW_SETUP
~~~

Export creates setup assets and editable request examples; it installs nothing
and performs no analysis. On a permitted Linux x86_64 AVX2 host, prepare the
chosen unmodified original runtime separately:

~~~text
python3 -B /private/NEW_SETUP/prepare_runtime.py --edition 1.1.1 \
  --out /private/NEW_GLIMPSE1_RUNTIME --allow-download
~~~

Choose 2.0.1 explicitly for that edition and use a different new runtime path.
For offline setup, replace --allow-download with
--offline-files /exact/original/files. Supply every selected original filename
and complete SHA256 from PROFILES.json. Setup creates a private directory,
checks full original binary identities and ELF structure, and runs no executable.
It downloads no reference panel, genome, genetic map or user study input.
If installation/download is forbidden or unavailable, skip dependent analysis
and obtain the exact permitted prerequisites from the environment administrator.

Edit the exported request for the entire intended task cohort, then run:

~~~text
java -Xmx3g -jar omicsmatic-0.4.1.jar glimpse-tools \
  --request /private/complete-request.json --out /private/NEW_RESULTS
~~~

Use absolute normalized paths for every input and binding. The output must be
new and have an existing canonical parent. Declare the edition, genome build,
contig, complete sample identities/ploidies, reference, map/reference policy,
scientific settings and all resource bounds explicitly. Limits must accommodate
the complete cohort; an exceeded limit fails the workflow without a completed
prefix. Analysis never downloads or installs a package, reference or runtime.
The standalone org.jlinalg.cli.GlimpseToolsCli entry point accepts the same options.

| Edition | Target input and original stages | Final fields |
| --- | --- | --- |
| 1.1.1 | Prepared original PL/GL likelihoods; chunk, phase, ligate and sample --solve. Likelihood calling is a separate workflow. | The original solve output has phased GT alone. Native association preserves that GT and copies the unchanged GP payload from the original ligated output. |
| 2.0.1 | Complete BAM/CRAM targets, or explicit PL/GL input. Binary-reference execution uses split_reference before phase; direct-reference likelihood execution follows the original option-dependent path. | Original phased GT and GP are retained. Source-directed monomorphic exclusions remain explicit. |

BAM/CRAM target IDs and ploidies are supplied explicitly. CRAM requires a local
FASTA/FAI; the workflow does not fetch references. Multi-alignment lists retain
original file-to-sample mappings. Reported RG/SM disagreements remain warnings,
not evidence that donor identity has been independently established.

## Whole-cohort admission and outputs

The workflow captures all inputs and preflights every declared task before the
first original analysis command. Checks cover BGZF VCF with TBI/CSI, BCF with
CSI, BAM/CRAM and their indexes, whole local FASTA/FAI/GZI, maps, sample order,
ploidy and likelihood dimensions. Input indexes are checked without regeneration.
A new output BCF may receive a native CSI when its original producer supplied
none; an existing original CSI is preserved and independently checked.

Every expected source-eligible allele occurrence is reconciled with the output.
Coordinate order remains strict. At a shared coordinate, exact REF/ALT
multiplicities are checked without changing the original output order: HTSlib's
synchronized reader can rank these alleles differently from the reference file.
Missing, extra or changed alleles still fail. The complete marker-ledger suffix,
index coverage and physical EOF must be consumed. Missing GT, nonfinite critical
output or invalid GP dimensions/domains fail without normalization.

The results directory retains the request, WARNINGS.md, INPUTS.json,
RESULTS.json, original process records and task workspaces. Root COMPLETED.json
is written last, after all declared tasks pass and their identities remain
unchanged. Inspect FAILURE.json and the original process stdout/stderr on a
refusal. A zero process exit alone is insufficient: original argument parsers
can return zero after reporting an error.

Absent original PL/GL fields remain absent. The original readers retain their
initialized likelihood buffer for unavailable fields, and the workflow warns
about those cells without inserting vectors or inventing GT. GLIMPSE2 direct
likelihood execution reads non-SNP likelihoods even when use-gl-indels is false;
that original 2.0.1 behavior is retained and warned. Its binary-reference path
honors the indel switch and retains the binary reference's site population.

## Current qualification and source scope

The [qualification record](literature/glimpse-workflow-validation/README.md)
tracks the completed actual run. The action's qualify mode runs four refusal cases
on the complete tutorial inputs, then the public JAR workflow and fresh unchanged
original stages on the same host. Refusals cover missing runtime, whole-record
capacity, a corrupt index in a later task, and owned-process wall expiry. They
must leave no completed prefix or surviving owned processes.

The comparison uses all 3,199 prepared reference samples and 929,834 source
reference variants, complete original NA12878 likelihoods or its entire 1x BAM,
and every original chunk. It takes no additional genomic, read or sample subset.
Expected original output populations are 929,834 records for GLIMPSE1 and 928,514
for GLIMPSE2 after its 1,320 default monomorphic-site exclusions. The independent
comparison requires every ordered marker and every INFO/FORMAT payload bit to
match. GLIMPSE1 GT/GP association is also compared with original bcftools annotate.
The producing JAR, source snapshot, original inputs and full primary-source
census all passed their admission checks. The complete 201-family predecessor
and all 2,073 earlier reviews remain preserved.

[Run 46542287984](https://github.com/robbyjo/OmicsMatic/actions/runs/46542287984)
failed overall: its GLIMPSE2 context passed, while GLIMPSE1 output admission
stopped at row 4,290. The [marker-order investigation](literature/glimpse-workflow-validation/MARKER-ORDER-20261201.json)
records the available original witness, the unavailable failed phase BCF and
why a fresh complete run was required. The correction preserves upstream order
and checks exact allele multiplicities; the subsequent complete run passed both
editions. Earlier results and hashes remain separate historical records.

The [source audit](literature/glimpse-source-audit/SOURCE-REVIEW.json) checks
all 250 frozen primary XMLs. Three paper-tool uses span nine named paragraphs
and two additional text contexts. P078's primary code availability names 1.1.1;
its selected near-name extraction remains null. P071/P092 name generation 2
without a patch release. Selecting runtime 2.0.1 does not fill those unknowns.
The ordinary English use in P094 is excluded. AncIBD, Eagle, upstream likelihood
calling, scikit-allel transport, author panels/cohorts and downstream biological
interpretation remain separate from GLIMPSE credit.

## Earlier component results and development controls

- [Original whole baseline](https://github.com/robbyjo/OmicsMatic/actions/runs/46496083105): both original editions completed, with 28 GLIMPSE1 and 16 GLIMPSE2 chunks. This baseline is distinct from the current native workflow.
- [Runtime component qualification](literature/glimpse-runtime-validation/QUALIFICATION.json): exact profiles identify all 12 official static executables independently of their source archives. Reproducible source-to-binary builds and execution-history authentication are not claimed.
- [Request/CSI component status](literature/glimpse-runtime-validation/REQUEST-CSI-COMPONENT-STATUS.json): the earlier snapshot with 43 Windows tests; later Windows/Linux controls with 55 tests include complete original BCF/CSI populations.
- [GT/GP association qualification](literature/glimpse-runtime-validation/POSTERIOR-COMPONENT-QUALIFICATION.json): all 929,834 GLIMPSE1 baseline records matched original bcftools annotate; independent HTSlib queries checked the native CSI, including long-span and empty-contig cases.
- [Versioned workflow attempts](literature/glimpse-runtime-validation/WORKFLOW-ATTEMPTS-20261201.json): earlier successes, absent-PL intake failures and controller corrections remain distinct historical records.
- [Public dispatch checkpoint](literature/glimpse-dispatch-validation/CHECKPOINT.json): the literal glimpse-tools command preserves the preceding public dispatcher and the entire catalog of 201 families. Public help/setup alone grants no imputation credit.
- [Current focused tests](literature/glimpse-dispatch-validation/FOCUSED-TESTS-20261201.json): 106 passing tests on both Windows and Linux, including same-coordinate multiplicities, missing/extra late records, mixed ploidy, quantized probabilities, nonfinite values and complete ledger suffixes.

For development controls, whole runs a fresh original comparison; negative-only
runs complete-input refusals; public-native compares complete public JAR output
with the separately pinned original baseline; qualify combines refusals and
fresh original comparisons. A partial success or an earlier original baseline
does not replace the complete current-source qualification. Source-only literature
pages remain excluded from deployment, and whole-paper/whole-goal completion
remains open.
