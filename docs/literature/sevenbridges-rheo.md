# Seven Bridges RHEO local validation and automation

[Review a draft or automation before launch](sevenbridges-review.md). The reviewed path stops when the inputs, package or deployment details change or a type cannot be checked.

[Check completed task files](sevenbridges-outputs.md) with `sb-task outputs`. Use a local task export or one authorized read-only SDK request. Hosted execution remains pending.

[Review saved RHEO runs](sevenbridges-rheo/report.md) in Java with `sb-task rheo-report`. Identify missing, failed and incomplete runs before using any outputs.

[Compute sample NRD from bcftools reports](sevenbridges-nrd.md) for R047. Review informative SNP counts before accepting identity. Hosted execution remains pending.

**Skip live use without a RHEO-enabled EU account, an approved deployment and permission to use the data and billing group.** A run can start work immediately and incur charges. There is no draft step for automation runs. Check the platform before retrying any uncertain submission.

The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) describes Seven Bridges and the Python client during Vanguard and adds RHEO automation in the main phase. [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) does not specify the installed client release, original automation code package, account settings or historical requests. The [local study QC](catalog-20261220/README.md#apply-the-r047-main-phase-sequencing-checks) uses existing measurements independently.

This integration uses the [automation API](https://docs.sevenbridges.com/docs/automation-glossary) for an existing deployment. The [original Python client](https://github.com/sbg/sevenbridges-python/blob/ed3de94bab744a33f614111c1845af68b5433c54/sevenbridges/models/automation.py) handles the requests. The [private development kit](https://docs.sevenbridges.com/docs/automation-installation-and-configuration) is required for developing RHEO workflows and has separate access terms. No development kit is installed or bundled here. The tests use an isolated HTTPS endpoint. Hosted execution, analysis results and billing remain unverified.

## Validate a local export with Java

**Use this check before any API call.** You need the executable JAR, a private request and one saved export. No platform account, Python installation, network or billing group is used for this operation. If the hosted client cannot be installed, keep live processing skipped. This local result only checks the files you supplied.

```sh
java -jar "$JAR" sb-task rheo-validate --input check.json --package package.json --out local-check --no-log --no-config
java -jar "$JAR" sb-task rheo-validate --input check.json --schema schema.json --out schema-check --no-log --no-config
```

Use the `check.json` example below, or a complete `rheo-run` request. Include an `inputs` object, even if empty. Both the offline and API commands accept at most 2 MiB of request JSON. Keep the export, request, console output and reports private. Use UTF-8, unique JSON keys, finite values, integer literals within the signed 64-bit range and nesting up to 80 levels.

* With `--package`, supply the saved [code package](https://docs.sevenbridges.com/reference/add-a-code-package-to-an-automation-template) object. The command matches its `id`, parent `automation` and exact `version` against the request. It requires `archived: false` and reads `schema.inputs`.
* With `--schema`, supply the [exported input and output schema](https://docs.sevenbridges.com/docs/manage-automations-via-cli) directly. This checks the `inputs` definitions only. It cannot verify that the schema belongs to a particular deployment. Use a fresh full package export to check identity.

For example, save the following synthetic file as `package.json` to test the first command with the example request below. The object under `schema` alone also works as `schema.json` for the second command.

```json
{
  "id": "00000011-0012-4013-8014-000000000015",
  "automation": "00000001-0002-4003-8004-000000000005",
  "version": "0.0.1",
  "archived": false,
  "schema": {
    "inputs": {
      "project_name": {"type": "String", "required": true, "default": null}
    }
  }
}
```

### Effective values

The [vendor's input documentation](https://docs.sevenbridges.com/docs/automation-inputs) describes typed defaults for omitted inputs. Both Java and the API adapter apply these checks locally.

1. Reject undeclared input names and non-Boolean `required` flags. An omitted flag is treated as false.
2. Use a supplied value when its key is present. Otherwise check the declared default, including zero, false and the empty string. A valid explicit override can replace an invalid default. No defaults are inserted into the request.
3. A required field needs a non-null effective value. Explicit null suppresses the fallback in this local check and is accepted only for optional fields. Verify how your deployed code treats nulls.
4. Check non-null `String`, `Boolean` or `Bool`, `Int` and `Float` fields using a JSON string, Boolean, signed integer literal or finite number respectively. Booleans are distinct from numbers.
5. Check the resource and list shapes below for supplied and default values. A missing type declaration, unfamiliar type, enum or unspecified element type requires manual review. Generic checks for embedded credentials and malformed CWL File or Folder paths also apply to defaults in use.

### Resource and list inputs

These are local checks based on the [documented input conventions](https://docs.sevenbridges.com/docs/automation-inputs). Resource syntax cannot establish existence, file type, access, volume attachment or suitability for the study. Confirm those separately in the authorized project. Use the package's actual declarations and keep the original export intact.

| Type in the input definition | Example JSON value | Check |
| --- | --- | --- |
| `File` or `Folder` | `"5f12345678000000abcd0123"` | A single platform ID. Supply the ID directly. CWL objects and filesystem paths fail. |
| `Project` | `"owner/project-a"` | Two slash-separated identifiers. |
| `VolumeFile` | `"owner/volume:batch 1/metrics.tsv"` | A volume slug and a nonempty relative path separated by a colon. |
| `VolumeFolder` | `"owner/volume:batch 1"` | Same format. Empty, dot and parent components, control characters and backslashes fail. |
| `List[File]` | `["5f12345678000000abcd0123"]` | Every element must satisfy the named type. Null elements fail. An empty array is allowed. |
| `List` | `["item"]` | The outer value must be an array. Its elements need manual review. |

The ID check accepts ASCII letters, digits or underscore at the start and also allows dots and hyphens after that. The adapter recognizes literal `List[T]` declarations for the scalar and resource types above and the spellings `List[str]`, `List[int]`, `List[bool]` and `List[float]`. These list forms are tested with synthetic declarations based on the developer notation. The public deployment example contains a String field. It does not establish how every development kit version serializes structured declarations. Unrecognized encodings remain partial. Check enums, custom types, metadata constraints, settings and defaults against the deployed code.

**Stop on a partial check and review the inputs before requesting a run.** The check commands make no submission. An explicit `rheo-run --allow start-automation` can still submit a custom type that the local validator cannot verify. A PARTIAL warning accompanying a run status means a request already went through. Check the run on the platform before taking any further action.

### Interpret the local result

`validation.tsv` contains one row. The `fields` total is the sum of `supplied` (explicit non-null), `defaulted` (non-null fallback), `absent` (omitted without a non-null fallback) and `nulls` (explicit null). The separate `unchecked` count overlaps supplied or defaulted values whose type is missing or unsupported. The manifest records both file hashes. The offline report omits identifiers, input names and values.

| Signal | Next action |
| --- | --- |
| **LOCAL_CHECKED** | Confirm that the export is current and that the workflow, data and costs are authorized. The command never starts a run. |
| **LOCAL_PARTIAL** | Review every unsupported non-null input against the deployment. Resolve these checks before submission. |
| **SKIP3** | Restore the missing or unreadable local file and retry in a fresh directory. |
| **FAIL2** | Correct the request, identity, flags or field values. Field positions count from one in the order printed in the schema. A type mismatch in a default requires a valid override or a corrected package. |

Read `WARNINGS.md` and `analysis-status.json`. A failed or skipped check writes no validation table. A successful local check does not establish hosted readiness or validate any UK Biobank analysis.

## Read the API outcome first

| Signal | What to do |
| --- | --- |
| **SKIP3** | Supply a readable request, the permitted Python installation and private credentials. Skip the analysis if a prerequisite is unavailable. |
| **FAIL2** | Review the package, version, inputs, permissions, connection and platform history. An error after a submission can leave a remote run active. Never resubmit blindly. |
| **READY** | The package matched and was active. Omitting `inputs` checks identity and archive status only. Verify settings, permissions and cost separately. |
| **PARTIAL** | A non-null supplied or defaulted field needs manual review. Use `rheo-validate` with a current export, then verify its custom declarations. |
| **CREATED**, **RUNNING**, **SENT_TO_EXECUTION**, **QUEUED_FOR_EXECUTION**, **QUEUED_FOR_TERMINATION** | Use `rheo-status` later on the same run. Do not start it again. |
| **FAILED** or **ABORTED** | Inspect platform logs, costs and incomplete data. An API command can exit successfully while reporting a failed remote run. |
| **FINISHED** | Check the actual outputs, sample identities and workflow version independently. |

Read `WARNINGS.md`, `analysis-status.json` and the successful command's `automation.tsv`. The first two describe the local operation. The TSV gives the action, automation and package IDs, version, run ID, remote status and optional state fingerprint. Keep identifiers, requests and reports private. No logs or step data are copied to the report.

## Prepare a private request for the API

For API commands only, install [sevenbridges-python 2.11.2](https://pypi.org/project/sevenbridges-python/2.11.2/) in an isolated Python environment if allowed. This version was chosen for reproducibility. Set `PYTHON` to the absolute interpreter path and `JAR` to the executable JAR. Set `SB_AUTH_TOKEN` privately for the approved EU account. Keep secrets out of commands and files. The adapter uses the [EU API](https://docs.sevenbridges.com/reference/create-a-new-automation-run), disables redirects and retries, and does not upload code or local files.

The following `check.json` uses synthetic IDs and a placeholder port. Replace all values with the correct ones for your deployment. Use UTF-8 JSON up to 2 MiB. UUIDs must be lowercase and hyphenated. Version strings allow letters, digits, dot, underscore, plus and hyphen, start with a letter or digit and are limited to 128 characters.

```json
{
  "automation": "00000001-0002-4003-8004-000000000005",
  "package": "00000011-0012-4013-8014-000000000015",
  "version": "0.0.1",
  "inputs": {"project_name": "authorized-project"}
}
```

Run a read-only check first. Omitting `inputs` limits the check to package identity, version and archive status. Include `inputs` to check declared names, required entries and effective values as described above. Both `rheo-check` and `rheo-run` reject invalid values for supported types after the package lookup and before submission. Malformed requests can fail before any lookup.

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

Use Python 3.11 or later, an isolated SDK interpreter with the official wheel, Java 17 or later and OpenSSL with a working configuration. If OpenSSL cannot find its configuration, set `OPENSSL_CONF` to the installation's `openssl.cnf` in the test process. The [offline verifier](../../tools/literature/sevenbridges/verify_offline.py) compares the packaged Java command with the original client checks for 14 supplied and default cases. It also checks the vendor example, a schema export, an archived package and an unsupported type. The tests create short-lived certificates for the loopback address only. They do not use a platform account.

```sh
python -B docs/literature/catalog-20261220/verify_sb_rheo.py --jar "$JAR" --python "$PYTHON" --tutorial deployment.html --out rheo-checks.json
python -I -B tools/literature/sevenbridges/verify_offline.py --java /path/to/java --jar "$JAR" --tutorial deployment.html --loopback rheo-checks.json --out local-checks.json
python -B docs/literature/catalog-20261220/verify_sb_task.py --jar "$JAR" --python "$PYTHON" --out task-checks.json
python -B tools/literature/sevenbridges/verify_inputs.py --java /path/to/java --openssl /path/to/openssl --jar "$JAR" --python "$PYTHON" --tutorial deployment.html --out structured-checks.json
```

The [structured-input comparison](sevenbridges-rheo/INPUTS.json) checks the standalone tutorial schema and the nested package separately. It compares Java validation, a package check and an explicitly permitted run on the local HTTPS test server, including request counts, submitted values, redaction and partial warnings. It uses no study data. R047 reports use of the Python client and RHEO in [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx). Its deployed code and settings have not been verified.
