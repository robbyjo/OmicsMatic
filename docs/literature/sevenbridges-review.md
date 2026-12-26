# Review inputs before a Seven Bridges launch

**Hosted execution remains pending.** A task start or RHEO run can incur charges and process sensitive data. Check the project, billing group, consent, workflow revision and data permissions first. If the approved interpreter, deployment or account is unavailable, skip live execution. Keep all requests, receipts and reports private.

This adapter adds two read-only operations for the [R047 study workflow](https://doi.org/10.1038/s41586-025-09272-9). [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) identifies the EU platform, Python client and RHEO. The study's exact deployments and historical client version are unknown. For local verification, see the [loopback results](sevenbridges-review.json).

## 1. Review without submitting

Use an absolute path to an interpreter with `sevenbridges-python==2.11.2` installed. Set `SB_AUTH_TOKEN` privately in the process environment for an authorized EU account. Keep credentials out of JSON, command arguments and logs. Use a fresh output directory for every invocation.

For one existing [draft task](https://docs.sevenbridges.com/reference/get-details-of-a-task), supply the project, app with numeric revision, task UUID, name and complete expected input map. Replace the synthetic values below. Check every file ID, nested value and array position.

```json
{
  "project": "owner/project",
  "app": "owner/project/workflow/17",
  "task": "00000021-0022-4023-8024-000000000025",
  "name": "example",
  "inputs": {"sample": {"class": "File", "path": "example-file"}, "threads": 2}
}
```

```sh
java -jar "$JAR" sb-task review --input draft.json --python "$PYTHON" --live eu --out checked-task --no-log --no-config
```

This requires DRAFT status, an explicit false batch flag, no reported validation errors and an exact name and input match. A numeric 1, a Boolean true and a string "1" differ. Missing, extra or reordered array entries stop the review. JSON object key order in a response is immaterial.

For [RHEO](sevenbridges-rheo.md), first validate the package export locally where available. Supply the **complete run request**, including the name and inputs. Use the automation and package UUIDs, exact version and optional integer memory limit from the approved deployment.

```json
{
  "automation": "00000001-0002-4003-8004-000000000005",
  "package": "00000011-0012-4013-8014-000000000015",
  "version": "0.0.1",
  "name": "example",
  "inputs": {"project_name": "example-project"},
  "memory_limit": 2000
}
```

```sh
java -jar "$JAR" sb-task rheo-review --input run.json --python "$PYTHON" --live eu --out checked-run --no-log --no-config
```

The adapter checks the active package and its supported input types, including effective defaults. A partial type check stops the reviewed path. Resolve unsupported types with the deployment owner. An ordinary `rheo-check` can display PARTIAL for manual investigation.

## 2. Inspect the receipt and deployment

A successful review issues one GET and writes `review.tsv`, `WARNINGS.md`, `analysis-status.json` and a manifest. It performs no submission. Check the actual platform settings and the unchanged private request. Keep the **review_sha256** field from that specific receipt. The adjacent request_sha256 covers only the request file.

The review digest covers the operation, endpoint family, byte-exact request hash and the complete task or package JSON returned by the server. Changing request whitespace or server metadata can invalidate a review. A loopback receipt cannot approve an EU run. The digest records a comparison. It carries no permission and does not validate file contents, cost, or sample identity.

## 3. Start only after separate authorization

**These examples can incur charges.** Use only the command for the reviewed action. Set `REVIEW` to its 64-character lowercase review_sha256. Reuse the exact request file.

```sh
java -jar "$JAR" sb-task start --input draft.json --python "$PYTHON" --live eu --allow start-task --reviewed-sha256 "$REVIEW" --out launched-task --no-log --no-config
java -jar "$JAR" sb-task rheo-run --input run.json --python "$PYTHON" --live eu --allow start-automation --reviewed-sha256 "$REVIEW" --out launched-run --no-log --no-config
```

Each operation reads the platform again and compares the review before issuing a single POST. There is a gap between that GET and POST. Avoid concurrent edits. A review cannot prevent changes during that interval or guarantee that an automation will execute only once. **Check the platform before retrying any uncertain submission.** Use `status` or `rheo-status` with the returned IDs. Review [completed task outputs](sevenbridges-outputs.md) separately.

Previously supported launches without a review hash remain available. They warn that inputs are unpinned. A legacy task start takes only project, app and task. An unpinned RHEO run can still submit custom inputs after manual review. Prefer the reviewed commands when supported.

* **SKIP3** means a prerequisite is missing. Install the permitted SDK or restore the missing file or private account configuration before trying again.
* **FAIL2** means validation or execution failed. Read the warning and inspect remote status. For a stale receipt review the changed task or package before authorizing another launch. Never use an incomplete result table.

## Repeat the local test

Use Python 3.11+, the separate SDK interpreter, OpenSSL, Java and the JAR. Save the official [deployment tutorial](https://docs.sevenbridges.com/docs/deploy-and-run-automations-on-the-seven-bridges-platform) as deployment.html for the three vendor package checks. Omit `--tutorial` to run the synthetic cases alone.

```sh
python -B tools/literature/sevenbridges/verify_review.py --jar "$JAR" --java java --python "$PYTHON" --openssl openssl --tutorial deployment.html --out checks.json
```

The verifier uses local HTTPS with synthetic credentials. It checks request counts, exact identifiers, receipt calculations, output redaction and rejected submissions. The test service cannot establish that hosted execution works on a particular account.
