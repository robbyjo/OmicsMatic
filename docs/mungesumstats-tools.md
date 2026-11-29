# MungeSumstats GWAS summary-statistic workflows

`mungesumstats-tools` calls unchanged MungeSumstats1.10.1 with explicit GRCh37 or
GRCh38 and dbSNP144 or155 references. The complete supplied summary-statistic file
is captured before the original formatter runs. Original outputs, imputation
indicators and QC/exclusion logs are retained. Java supplies numerical checks.

```text
java -jar omicsmatic-0.4.1.jar mungesumstats-tools --export-setup NEW_SETUP
java -jar omicsmatic-0.4.1.jar mungesumstats-tools --request REQUEST.json --out NEW_ANALYSIS
java -jar omicsmatic-0.4.1.jar mungesumstats-tools --verify SAVED_BUNDLE --scratch NEW_VERIFICATION
```

**Missing, forbidden or unqualified prerequisites produce SKIP3/exit3 and skip
the dependent analysis.** Read exported SETUP.md. Prepare the complete private
Linux x86_64 R4.3.3 profile and six exact original reference packages only where
installation is permitted. Downloads total about15.6GB; setup requires at least
80GB free for source archives, installation and evidence. If installation is
forbidden, ask the administrator to supply the exact profile and skip analysis
meanwhile. Analysis commands never install packages or download chain files.

Bind a NEW complete runtime with the exported binder. It records the whole
payload, contained links, exact package versions and loaded host libraries and
compares all129 original MungeSumstats function definitions. Keep the bound
runtime unchanged. Version labels alone do not establish qualification.

The original reference-health queries reached about15GB of resident memory in
this profile. The example declares24GiB sampled RSS and32GiB address space; larger
inputs may need more. Use capacities permitted by the environment. A capacity
refusal retains evidence and does not automatically sample rows or increase limits.

Use request-example.json with absolute Linux paths, the original input basename
and extension, explicit reference build, target build or null, dbSNP release,
seed and complete-population resource capacities. Empty format_arguments retains
original scientific defaults. Supply individual options only when scientifically
justified; they pass unchanged to the original function. effective-arguments.json
distinguishes your settings, unchanged defaults and controlled output/logging
options. JSON arrays for compute_n, rmv_chr and analysis_trait become atomic R
vectors with the supplied order and values. Input-format interpretation and column mappings remain original package
operations. Custom mappings, alternate chains, VCF output/indexing and other
editions require separate qualification.

**Check allele meaning and original defaults before analysis.** The package's
convention is A1 reference/non-effect and A2 alternative/effect. Verify the
input definitions and resulting BETA/FRQ meanings against the source study;
numerical Z consistency does not establish biological effect orientation.
Original defaults also remove X/Y/MT, apply INFO filtering at0.9 when present,
and enable duplicate/reference checks. Inspect effective-arguments.json and
the original exclusion logs when deciding which settings your analysis requires.

The profile sets one data.table thread, retains original TSV.gz and RDS outputs,
enables original imputation indicators and preserves original per-filter logs.
It does not select input rows before calling the formatter. The original package
can rename columns, infer or update SNP identifiers, flip alleles/effects, impute
values and filter rows under its requested settings. Inspect those original
changes and exclusions against the captured input; a completed formatter is
not evidence that all downstream association assumptions hold.

In the retained default GRCh37/dbSNP155 control, all93 original packaged example
rows enter the formatter. Original bi-allelic QC excludes48 and returns45.
Its logs also disclose reference-based effect-direction inference for ambiguous
allele-column names. Inspect these assumptions and exclusions for your own input.

Build conversion uses the two complete original package-bundled Ensembl chains,
dated2022-11-25, through the original existing-cache branch. Their compressed and
uncompressed identities are recorded. No namespace/downloader is patched and no
current or author-specific chain release is inferred. The original rtracklayer
mapping can drop unmapped intervals and expand multiple mappings. Retain the
complete raw input, chain and original result when assessing these changes.
Coordinate conversion does not establish target-reference allele concordance
or perform an independent target-reference QC rerun after the original call.

**Invalid data, capacity, numerical/integrity failure or nonfinite critical
output produces FAIL2/exit2; no complete requested result is admitted.** Read
WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json,
original QC logs and process stderr. Keep every original input, raw/partial or
failed result, private runtime and actual producing JAR at its producing path.
Diagnose before using a NEW output. Do not patch upstream, select external input
subsets, repair identifiers/nonfinite values, change settings silently or refresh
old saved identities to obtain a pass.

`source/native-output/NONFINITE-FAILURE.json` names an unavailable critical field,
counts its NA/NaN/infinite values and identifies a complete binary list of the
affected one-based output rows. The original returned RDS and TSV.gz retain the
actual values. Use those files to diagnose the source data and explicit request.

In particular, original P-derived Z scores use
`sign(BETA)*sqrt(qchisq(P,1,lower=FALSE))`. A zero P produces an infinite Z when
BETA is nonzero, and NaN when BETA is zero. No epsilon or finite tail cap is
substituted. Original raw output is retained and completion is withheld. The
original source warns that deriving Z from P can lose power. Choose the original
BETA/SE mode where appropriate; neither option establishes that the supplied
statistics describe the same association model. Existing Z is retained unless
you explicitly request replacement, following original behavior.

**A finite output table can still be incomplete.** The original bundled IEU
example has418 physical lines including its header, with inconsistent field
counts on lines408 and409. Original `fread` stops at line408 after reading406
data rows; subsequent original QC returns224 rows. The earlier finite capture
remains retained and is unreportable as a complete-input result. Current code
returns FAIL2 for the observed premature-parser warning and preserves the whole
input, raw returned RDS/TSV and `source/PARSER-FAILURE.json`. Obtain the complete
valid original summary file and diagnose its formatting. Do not discard the
unread remainder, fill fields, patch the parser or accept the parsed prefix as
complete. See the [finding](literature/mungesumstats-workflow-validation/PARSER-FAILURE-FINDING.json).

Java checks every exported critical numeric value for finiteness. When the
request explicitly forces recomputation from P or BETA/SE and Z flipping stays
enabled, it independently checks that relationship on every final output row.
Otherwise it does not infer how an existing Z was calculated. It does not
independently reproduce all QC/reference-allele decisions, decode the raw RDS or
authenticate execution history. Saved native verification checks the complete
captured bytes and arithmetic on Windows/Linux with the identical producing JAR,
without rerunning R.

The public Java `org.jlinalg.genetics.MungeSumstatsMath` API also implements the
original SUM/GIANT/METAL/LDSC sample-size expressions, including integer truncation,
and explicit allele-swap arithmetic. GIANT and METAL differ by a factor of two.
LDSC uses the mean case proportion among all rows tied for largest total N.
The qualified R4.3.3 mean retains a64-bit significand in its intermediate
accumulator and correction pass before conversion to binary64. Java emulates
those operations; prematurely rounding a mean can change integer sample sizes.
The original80 mismatches in3159 additional tied-row comparisons remain retained
with their development producer in the [finding](literature/mungesumstats-workflow-validation/R-MEAN-FINDING.json).
Nonfinite results and original R integer overflow are refused. Allele-swap
arithmetic negates signed effects, reciprocates OR and computes `1-FRQ`; it
does not infer reference alleles, strands, biallelic status or frequency meaning.
These numerical components receive no separate catalog family credit.

The tested original default path also refuses an input without a signed
statistic column: Z, OR, BETA, LOG_ODDS or SIGNED_SUMSTAT. The original source
reports the missing column in SOURCE-FAILURE.json. Supply a valid original
statistic or separately qualify a different formatting mode; do not invent
effect direction from a P-value alone.

Source roles remain distinct. P019 used formatting/SNP-identifier updates and
then conversion to GRCh37 before FUMA/MAGMA. P120 used between-build harmonization
before/within its GWAS meta-analysis workflow. P189 processed proteomic genetic
associations using GRCh37 coordinates before instrument selection. All three
package editions, reference releases and complete commands are unreported.
Downstream TWAS/FUMA, METAL/LDSC, clumping/instrument selection and MR are separate
operations. No whole paper is reproduced by this integration. See the primary
[source-role audit](literature/mungesumstats-source-audit/SOURCE-REVIEW.json).
