# MungeSumstats setup and required action

Execution requires a private Linux x86_64 R4.3.3 profile with unchanged
MungeSumstats1.10.1 and all exact packages in LOCK.json. Six complete original
genome/dbSNP144/155 archives supply GRCh37 and GRCh38 references. Source and
reference download/installation need about15.6GB of downloads and at least80GB
free for archives, installation and evidence. Analysis commands never install
software or download chain files.

Only install where permitted. With an existing permitted micromamba executable:

```text
python3 -B prepare_runtime.py --manager /absolute/micromamba --prefix /absolute/NEW_RUNTIME --build-root /absolute/NEW_BUILD --out /absolute/NEW_PLAN
python3 -B prepare_runtime.py --manager /absolute/micromamba --prefix /absolute/NEW_RUNTIME --build-root /absolute/NEW_BUILD --out /absolute/NEW_INSTALL --install
python3 -B bind_runtime.py LOCK.json 1.10.1 /absolute/NEW_RUNTIME /absolute/NEW_RUNTIME/bin/Rscript /absolute/NEW_BINDING
```

**Missing, forbidden or unqualified prerequisites: SKIP3/exit3; skip dependent
analysis.** Read PLAN.json, installation stderr and probe.stderr. Supply the
complete exact profile and permitted references, or ask the administrator to
prepare it. A package version label alone is insufficient. Preserve failed
setups and existing runtimes; never update old saved identities to obtain a pass.

The installer prepares reference import/cache health before first binding.
The binder compares the installed function syntax to the complete original
source and records every runtime file, directory and contained link, exact
package versions and loaded host libraries. Do not add packages or caches to
the bound runtime. Use a fresh profile/binding for a separately qualified change.

Use request-example.json with absolute Linux paths to the binding and complete
original summary-statistic file. Keep its original basename/extension. Select
GRCh37/GRCh38 and dbSNP144/155 explicitly. Empty format_arguments retains original
scientific defaults; supplied arguments pass unchanged to format_sumstats.
Controlled outputs/logging, one R data.table thread and the bundled Ensembl
chain cache are recorded in effective-arguments.json. Custom mappings, VCF
output/indexing, alternate network chains and other editions need qualification.

**Invalid data, capacity, nonfinite requested statistics or integrity/numerical
failure: FAIL2/exit2; no complete result.** Read WARNINGS.md, FAILURE.json,
bundle/SOURCE-FAILURE.json, original QC logs and process stderr. Retain all original
inputs, partial/raw outputs and actual producing JARs. Diagnose before NEW output;
no source patches, external row subsets, silent setting changes or wrapper repairs.

The original parser can warn that it stopped early yet return a finite table.
Such a partial read is FAIL2, even when the returned statistics are finite.
Read `source/PARSER-FAILURE.json` or `source/diagnostics.json`. Obtain the complete
valid original summary file; retain its unread rows and raw returned table.
Do not fill fields, discard the remainder or treat the parsed prefix as complete.

MungeSumstats itself can rename columns, infer IDs/alleles, transform/impute values
and filter records under the requested options. Inspect its imputation indicators,
exclusion logs and entire original input/output. The numerical companion does
not independently reproduce every QC/allele/reference decision or a whole paper.
Paper versions, references and exact commands remain unreported. Original bundled
Ensembl chains date2022-11-25; no current or author-specific chain is inferred.
