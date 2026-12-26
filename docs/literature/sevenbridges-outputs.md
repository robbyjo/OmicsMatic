# Check files from one completed Seven Bridges task

**Keep the inventory private.** File IDs can reveal which data belong to a project. An inventory verifies the shape and identity of file references. Check sample identity, authorization, integrity and analysis quality before using the files.

For [R047](https://doi.org/10.1038/s41586-025-09272-9), [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describes Vanguard processing on the European platform and programmatic execution through the Python client. This check helps review results of such tasks. The study did not prescribe this check or report the SDK version used here. Hosted execution and the study's original outputs remain **unverified**. Use [RHEO reporting](sevenbridges-rheo/report.md) for automation runs.

## Start with a local export

Use the [full task details](https://docs.sevenbridges.com/reference/get-details-of-a-task), including output values. A response limited to `fields=outputs` cannot establish identity or completion. Obtain expectations independently from the approved job list and the deployed app, before inspecting the results.

Save this synthetic example as `expected.json`.

```json
{
  "project": "team/study",
  "app": "team/tools/report/7",
  "task": "a23b1200-5555-4666-8000-000000000001",
  "ports": {
    "report": {"type": "File"},
    "tracks": {"type": "File[]", "count": 2, "secondary": 1}
  }
}
```

Save the following matching export as `task.json`.

```json
{
  "id": "a23b1200-5555-4666-8000-000000000001",
  "project": "team/study",
  "app": "team/tools/report/7",
  "batch": false,
  "status": "COMPLETED",
  "outputs": {
    "tracks": [
      {"class": "File", "path": "000000000000000000000002",
       "secondaryFiles": [{"class": "File", "path": "000000000000000000000003"}]},
      {"class": "File", "path": "000000000000000000000004",
       "secondaryFiles": [{"class": "File", "path": "000000000000000000000005"}]}
    ],
    "report": {"class": "File", "path": "000000000000000000000001"}
  }
}
```

Run with Java 17 or newer. Choose a fresh directory for every attempt.

```sh
java -jar omicsmatic-0.4.1.jar sb-task outputs --input expected.json --task task.json --out inventory --no-log --no-config
```

Expect five rows in `outputs.tsv`. The report comes first in request order. Each track is followed by its companion. Within each port, `index` starts at one and follows task array order. A primary has `secondary_index` zero. Its companions share the primary index and start at one. Check `WARNINGS.md` for unrequested ports. Their names and data are omitted. The check accepts only requested File or File[] outputs and one level of File companions. It never fetches file contents.

* Specify a numeric revision, lowercase task UUID and the exact project. The app can be owned by a different project.
* Specify a positive integer `count` only for File[]. An optional nonnegative integer `secondary` sets the exact number of companions per primary, default zero.
* Use platform IDs in `path`. Port names and IDs start with an ASCII letter, digit or underscore and may also contain periods and hyphens thereafter. Port names are limited to 256 characters. A repeated ID within a port is ambiguous. Distinct ports may refer to the same file.
* Use UTF-8 JSON with unique keys. Limit requests to 2 MiB and task details to 32 MiB. If a task is too large, export a smaller document preserving identity, state, error flags and all requested ports. Verify the origin of local exports separately.

## Optional read-only client

**Skip the live check without your own authorized EU account, private credentials and permission to access the task.** If installation is prohibited, keep using local exports. If permitted, install [sevenbridges-python 2.11.2](https://pypi.org/project/sevenbridges-python/2.11.2/) in an isolated environment. Set `SB_AUTH_TOKEN` privately. Never put it in the request, command line or repository.

```sh
java -jar omicsmatic-0.4.1.jar sb-task outputs --input expected.json --python /path/to/venv/bin/python --live eu --out checked --no-log --no-config
```

Use your actual expectations in place of the example. The client makes one task detail request with retries disabled. It cannot create or start a task with this action. Omit `--allow` and `--task` for this mode.

| Exit | What to do |
| --- | --- |
| 0 | Check `outputs.tsv` against the sample sheet and verify each file independently. |
| 3 SKIP3 | Restore missing files or the permitted SDK and credentials. Otherwise skip the analysis. |
| 2 FAIL2 | Hold results. Check the request, project, revision, task errors, exact `COMPLETED` status, file counts and companion links. Batch parents are unsupported. Check a single completed task. |

Inspect standard error and, when created, `analysis-status.json` and `WARNINGS.md`. A failed check publishes no table in a fresh destination. An existing destination is never updated.

## Reproduce the checks locally

Run [the verifier](../../tools/literature/sevenbridges/verify_outputs.py) from the project root with Python 3.11+, Java, OpenSSL and the isolated interpreter. The HTTPS server binds to loopback and uses a synthetic credential.

```sh
python tools/literature/sevenbridges/verify_outputs.py --jar build/cli/omicsmatic-0.4.1.jar --python /path/to/venv/bin/python --out checks
```

For the additional public example, pass `--projection outputs.json` containing just the eight-port response from [Get task outputs](https://docs.sevenbridges.com/docs/api-quickstart#get-task-outputs). The verifier supplies synthetic task identity and status for this projection. The [validation record](sevenbridges-outputs/VALIDATION.json) distinguishes that case from the complete vendor example and records the source fingerprints.
