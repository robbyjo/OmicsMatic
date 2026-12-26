# Review a batch of Seven Bridges RHEO runs

**Hold results for any missing, failed, aborted or unfinished run.** A report can complete even if a remote run failed. Read `WARNINGS.md` and review each row of `run-report.tsv` before using any workflow output.

The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) used RHEO with the Seven Bridges Python client for main-phase automation ([Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx)). This Java command checks the accounting of saved run details. The authors' original deployment, settings and private run history were unavailable. Hosted execution remains pending.

## Run locally

Use Java 17 or later. No account, Python installation, network access or platform token is needed to check saved files. Store the files and reports privately. Do not include credentials. Omit all live, Python and permission options.

```sh
java -jar "$JAR" sb-task rheo-report --input expected.json --runs exported.json --out review --no-log --no-config
```

For one run, supply the same four fields as in a [rheo-status request](../sevenbridges-rheo.md#inspect-one-run). For a batch, list one such object per expected run in a JSON array. This example expects two runs.

```json
[
  {
    "automation": "00000001-0002-4003-8004-000000000005",
    "package": "00000011-0012-4013-8014-000000000015",
    "version": "0.0.1",
    "run": "00000021-0022-4023-8024-000000000025"
  },
  {
    "automation": "00000001-0002-4003-8004-000000000005",
    "package": "00000011-0012-4013-8014-000000000015",
    "version": "0.0.1",
    "run": "00000021-0022-4023-8024-000000000026"
  }
]
```

For `exported.json`, use a saved [detailed run response](https://docs.sevenbridges.com/docs/manage-automations-via-cli) or an array of such objects in any order. A list endpoint or a status table may omit necessary fields. For example, this synthetic export contains only the second run.

```json
[
  {
    "id": "00000021-0022-4023-8024-000000000026",
    "automation": {"id": "00000001-0002-4003-8004-000000000005"},
    "package": {
      "id": "00000011-0012-4013-8014-000000000015",
      "automation": "00000001-0002-4003-8004-000000000005",
      "version": "0.0.1",
      "schema": {"outputs": {"summary": {"type": "File"}, "count": {"type": "Int"}}}
    },
    "status": "FINISHED",
    "created_on": "2026-01-01T09:00:00Z",
    "start_time": "2026-01-01T09:00:10Z",
    "end_time": "2026-01-01T09:01:05Z",
    "outputs": {"summary": null, "count": 0}
  }
]
```

Row 1 is `MISSING`. Row 2 records 10,000 ms before starting and 55,000 ms of elapsed runtime. One declared output is present and one is null, so it receives `CHECK_OUTPUTS`. Zero, false, empty strings and empty lists count as present. Inspect their meaning separately.

## Interpret the report

The ordinal starts at one and follows the **expected** list. Run IDs are matched exactly. The command checks both automation links, package ID and exact version. It rejects duplicates in either file and any unrequested export. An empty export array explicitly records every expected run as missing. The manifest stores SHA-256 digests of both files. Names, IDs, settings and output values are omitted from the table.

| Review | What to do |
|---|---|
| MISSING | Restore the matching detail. Check the platform before considering another submission. |
| STOP | A run failed or was aborted. Review logs, incomplete files and charges. |
| WAIT | The run is in a transitional state. Refresh its details later. |
| CHECK_SCHEMA | The finished run lacks an output declaration map. Restore it or check results manually. |
| CHECK_OUTPUTS | Compare absent, null or unexpected output keys with the automation contract. Check whether omissions are intentional. |
| NO_OUTPUTS | No output ports were declared and no values returned. Locate any results written elsewhere. |
| VERIFY | Every declared key had a non-null value. Verify types, resources, sample identity, contents and integrity independently. |

Queue time measures creation to start and runtime measures start to end. These elapsed intervals use offset-aware timestamps and truncate to whole milliseconds. Missing endpoints produce `NA`. Durations do not measure billed compute time. The five output fields count declared keys, declared non-null keys, declared keys with explicit null values, missing keys and additional keys. Missing or null `outputs` means no returned keys. All five counts are `NA` when the declaration map is unknown. A nonterminal or failed run always takes precedence over these counts.

**SKIP3** means a file is unavailable. Restore it and retry in a new directory. **FAIL2** means the report failed. Check the command, run identities, supported statuses, time ordering and UTF-8 JSON. Use canonical lowercase UUIDs and unique JSON keys. Split large inputs into paired batches of at most 2 MiB for expectations and 32 MiB for exports. Keep the expected list with its report to interpret ordinals. Only use a report with exit 0 and a completed local status.

## Reproduce the comparisons

Save the [deployment tutorial](https://docs.sevenbridges.com/docs/deploy-and-run-automations-on-the-seven-bridges-platform) as `deployment.html`. From the source tree run the [offline verifier](../../../tools/literature/sevenbridges/verify_report.py) with Python 3.11 or later.

```sh
python -I -B tools/literature/sevenbridges/verify_report.py --java /path/to/java --jar "$JAR" --tutorial deployment.html --out new-checks.json
```

The verifier checks the embedded response fingerprint before substituting synthetic IDs. The documented run took 20,200 ms to start and ran for 213,002 ms with no declared outputs. Generated fixtures exercise all eight statuses and a reordered cohort of 2,048 expected runs. The [recorded results](REPORT.json) distinguish deliberate failures and skips from test failures. No study data or hosted jobs were used for these comparisons.
