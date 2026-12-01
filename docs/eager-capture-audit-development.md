# Native EAGER capture data audit

This component checks every row of the declared cohort against an uncompressed
FASTA and the original bcftools summary. Its selected profile is the literal
GATK `3.8-1-0-gf15c1c3ef` UnifiedGenotyper diploid SNP `EMIT_ALL_SITES`
output. Every reference position must occur once per sample in reference order.
It also checks sample identities, REF bases, allele indices, AD/PL cardinality,
numeric domains and all nine original bcftools SN counts. It streams plain or
gzip VCFs; it never rewrites the inputs or creates a FASTA index on disk.

**Warnings and required actions:** missing inputs or unsupported profiles produce
`SKIP3`/exit 3: skip dependent assessment and supply the exact permitted inputs.
Invalid data, integrity failures, exceeded capacities and interruptions produce
`FAIL2`/exit 2: diagnose the failure before using a new output directory.
Read stderr, `WARNINGS.md` and `FAILURE.json`. A successful audit writes
`COMPONENT_COMPLETED.json`; it does not admit a complete EAGER workflow.
Original no-calls remain missing. AD=0 with positive DP is retained literally.

Run the packaged standalone entry point:

```text
java -cp omicsmatic.jar org.jlinalg.cli.NfcoreEagerCaptureAuditCli --request request.json --out NEW_DIRECTORY
```

The request uses explicit normalized absolute paths. Repeat the sample object
for every declared sample; all numeric capacities must cover the complete input.

```json
{
  "schema_version": 1,
  "reference": "/absolute/reference.fasta",
  "samples": [{
    "id": "JK2782",
    "vcf": "/absolute/JK2782.unifiedgenotyper.vcf.gz",
    "original_bcftools_stats": "/absolute/JK2782.vcf.stats"
  }],
  "maximum_file_bytes": 100000000,
  "limits": {
    "maximum_reference_bases": 1000000,
    "maximum_rows_per_sample": 1000000,
    "maximum_stats_lines": 1000000,
    "maximum_samples": 100,
    "maximum_line_characters": 1000000,
    "maximum_header_lines": 10000
  }
}
```

The component requires no GATK, Nextflow or container runtime and performs no
installation. Keep licensed programs and private engine object trees private.
It does not authenticate an upstream execution, reproduce the UG likelihood
model, validate every INFO annotation, or establish author settings or biological
accuracy. No additional catalog family is credited. The complete typed EAGER
workflow and broader nf-core admission remain unfinished.

The retained fixture contains all 50,310 original selected output rows, the
complete 16,770-base reference, all three bcftools tables and a complete
16,696-read synthetic control. `SOURCE.json` pins the original data bytes.
`EXPECTED.json` records independent complete-population counts and ordered-row
digests. Recheck these without running or installing GATK:

```text
python -X utf8 -B tools/literature/eager_capture_reference.py
```

The original selected source control executed 53 tasks before this component
was developed. This publication reuses its data; it does not repeat that runtime
execution. The synthetic control is computational test data. This component's
publication validation is recorded under
`docs/literature/eager-capture-validation/`.
