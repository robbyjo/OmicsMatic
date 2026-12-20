# Seven Bridges RHEO automation through the original Python client

**Skip live use without a RHEO-enabled EU account, an approved deployment and permission to use the data and billing group.** A run can start work immediately and incur charges. There is no draft step for automation runs. Check the platform before retrying any uncertain submission.

The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) describes Seven Bridges and the Python client during Vanguard and adds RHEO automation in the main phase. [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) does not specify the installed client release, original automation code package, account settings or historical requests. The [local study QC](catalog-20261220/README.md#apply-the-r047-main-phase-sequencing-checks) uses existing measurements independently.

This integration uses the [automation API](https://docs.sevenbridges.com/docs/automation-glossary) for an existing deployment. The [original Python client](https://github.com/sbg/sevenbridges-python/blob/ed3de94bab744a33f614111c1845af68b5433c54/sevenbridges/models/automation.py) handles the requests. The [private development kit](https://docs.sevenbridges.com/docs/automation-installation-and-configuration) is required for developing RHEO workflows and has separate access terms. No development kit is installed or bundled here. The tests use an isolated HTTPS endpoint. Hosted execution, analysis results and billing remain unverified.

## Read the outcome first

| Signal | What to do |
| --- | --- |
| **SKIP3** | Supply a readable request, the permitted Python installation and private credentials. Skip the analysis if a prerequisite is unavailable. |
| **FAIL2** | Review the package, version, inputs, permissions, connection and platform history. An error after a submission can leave a remote run active. Never resubmit blindly. |
| **READY** | The package matched and was active. Verify permissions, input types, settings and cost separately. |
| **CREATED**, **RUNNING**, **SENT_TO_EXECUTION**, **QUEUED_FOR_EXECUTION**, **QUEUED_FOR_TERMINATION** | Use `rheo-status` later on the same run. Do not start it again. |
| **FAILED** or **ABORTED** | Inspect platform logs, costs and incomplete data. An API command can exit successfully while reporting a failed remote run. |
| **FINISHED** | Check the actual outputs, sample identities and workflow version independently. |

Read `WARNINGS.md`, `analysis-status.json` and the successful command's `automation.tsv`. The first two describe the local operation. The TSV gives the action, automation and package IDs, version, run ID, remote status and optional state fingerprint. Keep identifiers, requests and reports private. No logs or step data are copied to the report.

## Prepare a private request

Install [sevenbridges-python 2.11.2](https://pypi.org/project/sevenbridges-python/2.11.2/) in an isolated Python environment if allowed. This version was chosen for reproducibility. Set `PYTHON` to the absolute interpreter path and `JAR` to the executable JAR. Set `SB_AUTH_TOKEN` privately for the approved EU account. Keep secrets out of commands and files. The adapter uses the [EU API](https://docs.sevenbridges.com/reference/create-a-new-automation-run), disables redirects and retries, and does not upload code or local files.

The following `check.json` uses synthetic IDs and a placeholder port. Replace all values with the correct ones for your deployment. Use UTF-8 JSON up to 2 MiB. UUIDs must be lowercase and hyphenated. Version strings allow letters, digits, dot, underscore, plus and hyphen, start with a letter or digit and are limited to 128 characters.

```json
{
  "automation": "00000001-0002-4003-8004-000000000005",
  "package": "00000011-0012-4013-8014-000000000015",
  "version": "0.0.1",
  "inputs": {"project_name": "authorized-project"}
}
```

Run a read-only check first. Omitting `inputs` limits the check to package identity, version and archive status. With `inputs`, the command checks the deployed input names, required entries, default availability and declared String values. Check other types and permissions manually. File and Folder objects require platform IDs in their path fields.

```sh
java -jar "$JAR" sb-task rheo-check --input check.json --python "$PYTHON" --live eu --out package-review --no-log --no-config
```

## Start a single authorized run

**This command submits work.** Use a private copy of the checked JSON called `run.json`. Include `inputs` and add a nonempty `name`. Optionally include `memory_limit` as an integer from 1 through 4000 MB. Omit it to inherit platform settings. Do not supply settings overrides or secret fields. Review all inherited settings, resource usage and target projects before submitting.

```sh
java -jar "$JAR" sb-task rheo-run --input run.json --python "$PYTHON" --live eu --allow start-automation --out submitted --no-log --no-config
```

The driver checks the exact package before sending a single create request. If the server fails to return a verifiable ID, inspect the platform for a matching run. Missing local output does not prove the server rejected the request.

## Inspect one run

In `status.json`, supply only `automation`, `package`, `version` and `run`. Use the returned run UUID. These commands allow inspection of earlier runs with archived packages when the package is still readable. The package and run responses must identify the expected automation and package. Conflicting revisions stop the operation.

```sh
java -jar "$JAR" sb-task rheo-status --input status.json --python "$PYTHON" --live eu --out first-status --no-log --no-config
java -jar "$JAR" sb-task rheo-state --input status.json --python "$PYTHON" --live eu --out state-check --no-log --no-config
```

State is retrieved once after identity checks. Only its SHA-256 digest is recorded. The digest covers the decoded JSON object serialized with sorted keys, ASCII escaping and compact separators using Python's JSON encoder. The state can change while work is in progress.

## Reproduce local validation

Save the [vendor deployment tutorial](https://docs.sevenbridges.com/docs/deploy-and-run-automations-on-the-seven-bridges-platform) HTML as `deployment.html`. The [RHEO verifier](catalog-20261220/verify_sb_rheo.py) checks the embedded example by digest, replaces masked identifiers and the run ID, and replays the nested response through the original client. Separate synthetic cases check the scalar identifiers in [upstream test fixtures](https://github.com/sbg/sevenbridges-python/blob/ed3de94bab744a33f614111c1845af68b5433c54/tests/providers.py), request contents, all eight statuses, state encodings, per-action approval, incorrect identities, archive flags, invalid inputs, redirects, service errors and data redaction.

Use Python 3.11 or later, an isolated SDK interpreter with the official wheel, Java 17 or later and OpenSSL with a working configuration. If OpenSSL cannot find its configuration, set `OPENSSL_CONF` to the installation's `openssl.cnf` in the test process. The tests create short-lived certificates for the loopback address only. They do not use a platform account.

```sh
python -B docs/literature/catalog-20261220/verify_sb_rheo.py --jar "$JAR" --python "$PYTHON" --tutorial deployment.html --out rheo-checks.json
python -B docs/literature/catalog-20261220/verify_sb_task.py --jar "$JAR" --python "$PYTHON" --out task-checks.json
```
