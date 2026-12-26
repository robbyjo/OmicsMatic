# Import Sanger sample QC reports

**Use this mode only for the Sanger main phase.** Check the sequencing center and sample assignment first. The [deCODE branch](../cohort-qc.md) uses a different rule and reports double error separately. A successful import can include failed or unresolved samples. Keep the manifest, reports and output directory private.

The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) describes the main-phase check in [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx). This command imports existing measurements locally. No platform connection, Python installation, original sequencing files or billed job is required. The original Seven Bridges execution remains unverified.

## Run the importer

Use Java 17 or later. Create a tab-separated manifest with this header. Each path is resolved relative to the manifest. Use one unique sample ID per row and separate files for each sample.

```tsv
sample	selfsm	read_haps	coverage_15x	proper_pairs	min_length	nrd
A	A.selfSM	A.haps	0.95	0.96	101	-
B	B.selfSM	B.haps	0.95	0.96	101	-
C	C.selfSM	-	0.95	0.96	101	-
```

```sh
java -jar "$JAR" seven-bridges-qc sanger --reports samples.tsv --out review --no-log --no-config
```

* **selfsm** points to an existing tab-separated VerifyBamID summary with one data row. Its `#SEQ_ID` must match the sample and `RG` must be `ALL`. Use a FREEMIX fraction from 0 to 1. `UNKNOWN_SM` is accepted only for that literal ID and triggers an unbound sample warning.
* **read_haps** points to an existing whitespace-separated summary. Include `SNP_PAIRS`, `ERROR_PAIRS`, `DOUBLE_ERROR_PAIR_COUNT`, `DOUBLE_ERROR_FRACTION` and `PASS_FAIL`. Additional fields are allowed. Verify the assignment independently because these summaries have no sample ID. Supply a dash if no measurement exists. Naming a file that cannot be read skips the analysis.
* **coverage_15x**, **proper_pairs**, **min_length** and **nrd** retain the [main-phase measurement definitions](../cohort-qc.md). Use fractions or exact integer ratios for covered bases, properly paired pairs and non-reference discordance (NRD). Give minimum length in bases. Leave NRD as a dash before phase 3. Do not substitute deCODE's read-count denominator for the Sanger pair denominator.

## Read the results

1. Open `WARNINGS.md` and `analysis-status.json`. A successful import has status `completed-with-warnings`. **SKIP3** means restore the named input. **FAIL2** means correct the indicated row, header, units, sample binding or inconsistent counts. Retry in a new directory. Neither failure publishes partial tables.
2. Review `contamination.tsv`. The command keeps the software's PASS or FAIL flag separate. A row marked `ROUNDING` means the printed fraction and the integer counts disagree on the strict double-error comparison. `requires_haps` tells you whether that comparison affects the study contamination decision. Zero pairs mean no measurement. Use a NaN marker or dash for an undefined fraction.
3. Read `decisions.tsv` and `summary.tsv`. The overview includes exactly 1% FREEMIX in the range requiring double-error assessment. A later paragraph uses a strict lower bound. The command applies the overview and warns about the ambiguity. A missing required assessment leads to HOLD unless another check already fails. Review TOP_UP and FAIL rows separately. PROCEED still requires the phase 3 identity check.
4. Use `sources.tsv` to compare the SHA-256 for each report with its manifest line and role. `metrics.tsv` preserves the exact ratio and works with `seven-bridges-qc --input`. If every NRD field is a dash, reuse it with the [NRD report command](../sevenbridges-nrd.md) and provide identity reports for precisely the eligible samples.

## Worked example

For the three synthetic samples above, save the following VerifyBamID fields as `A.selfSM`. For `B.selfSM` change the sample ID to B. For `C.selfSM` use C and FREEMIX 0.01.

```tsv
#SEQ_ID	RG	FREEMIX
A	ALL	0.02
```

Save these synthetic counts as `A.haps`. For `B.haps` change only 500001 to 500000.

```text
SNP_PAIRS ERROR_PAIRS DOUBLE_ERROR_PAIR_COUNT DOUBLE_ERROR_FRACTION PASS_FAIL
500001 1001 1000 0.002 PASS
```

Both summaries display 0.002. The first ratio is slightly smaller than 1/500. The second equals 1/500. Sample A proceeds with identity unresolved, B fails and C is held. The command checks that counts are nonnegative signed 32-bit integers with double errors ≤ errors ≤ pairs. A nonempty summary must supply an exact fraction or the original six-significant-digit display. The strict decision uses the counts.

## Reproduce the verification

The [offline verifier](../../../tools/literature/cohort_qc/verify_sanger.py) uses the upstream v0.3 [selfSM example](https://raw.githubusercontent.com/DecodeGenetics/read_haps/v0.3/experiments/raw_100_verifyBamID.selfSM) and [read_haps summary](https://raw.githubusercontent.com/DecodeGenetics/read_haps/v0.3/experiments/raw_100_read_haps). Save these as `selfsm` and `haps` without changing their bytes. From the project root use Python 3.11 or later.

```sh
python -I -B tools/literature/cohort_qc/verify_sanger.py --java /path/to/java --jar "$JAR" --selfsm selfsm --haps haps --out new-checks.json
```

The [comparison record](SANGER.json) covers one public software example pair with additional synthetic measurements and 408 generated cases. It checks the source digests, exact decisions, warnings, and agreement with the direct metrics mode. These deliberately selected boundary cases cannot estimate how often rounding affected the published cohort.
