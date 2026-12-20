# Isabl analyses and local Mondrian jobs

[Billing et al., Nature (P011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645644/) report running Mondrian within Isabl for the COLO320DM study. The methods describe alignment and joint breakpoint analysis across four populations. They do not specify the Isabl release, analysis IDs, deployment settings or submission commands.

**Local execution leaves the server unchanged.** This independent Java implementation reads Isabl analysis records and schedules a limited set of local jobs. It works without the Python SDK. The original institutional service, study application classes and full P011 alignment and breakpoint run remain unverified. Use your own authorized environment for private data. Keep exports, local paths, output directories and command histories private.

## Find completed analyses

Use a JSON array of records from the analyses endpoint, a complete page with `count`, `next` and `results`, or an object containing an ordered `pages` array. Retain the expanded application and targets, including each target's projects and sample. Incomplete pagination or duplicate analysis IDs invalidate an export.

```sh
java -jar "$JAR" isabl inventory --analyses export.json --application MONDRIAN-QC \
  --project "$PROJECT" --individual "$SUBJECT" --out qc --no-log --no-config
```

With permission to query a live service, set `ISABL_API_URL` to its HTTPS root ending in `/api/v1/` and supply `ISABL_API_TOKEN` through your private environment. Replace `inventory --analyses export.json` with `fetch` and use a fresh output path. The client sends the selectors in the request URL. Service logs may retain them. Use de-identified values and check your institution's rules. The client only issues GET requests to the analyses endpoint. It rejects redirects, changed filters, cross-origin pagination and inconsistent counts. Live access was tested on a loopback fixture only.

The [Shah lab DLP tutorial](https://github.com/shahcompbio/dlp_tutorial/blob/c31b2293be8ca756e9b8a331f646448f27b21561/notebooks/analyze_isabl_dlp.ipynb) defines the lookup pattern. The tutorial is a separate dataset. The query keeps all matching FINISHED and SUCCEEDED analyses across versions. At least one target must match both the project title and the individual identifier. Join `targets.tsv` to `results.tsv` by analysis ID. Check the application version and target set before choosing a result. The command lists file paths without opening them.

| Application | Requested result keys |
| --- | --- |
| MONDRIAN-QC | reads, metrics |
| MONDRIAN-SNVGENOTYPING | vartrix |
| SIGNALS | hscn |

## Schedule local jobs

Supply a trusted tab-delimited binding file with the following header. This example binds a synthetic analysis to the existing P011 study importer. Replace the final field with the lowercase SHA-256 of the input file. The operator chooses the local operation explicitly. An application name alone never selects a command.

```tsv
analysis_id	application	version	target_ids	reference_ids	operation	input	sha256
123	MONDRIAN-QC	1.0	1,2,3,4	-	study	P011-alignment-inputs.tsv	INPUT_SHA256
```

Use the exact analysis primary key, application name and version from the export. List all numeric target and reference keys in ascending order, separated by commas. Use `-` for no references. Relative input paths resolve against the binding file's directory. Absolute paths are accepted. The binding must identify the same data as the analysis. The program checks metadata and file integrity. Operators must verify the underlying sample identities.

```sh
java -jar "$JAR" isabl run --analyses analyses.json --jobs jobs.tsv \
  --runinfo P011-SRA-runinfo.csv --cell-support COLO320DM-destruct-reads-cells.csv.gz \
  --out local --no-log --no-config
```

| Local operation | Bound input | Additional requirements |
| --- | --- | --- |
| study | P011 ENA table | Optional runinfo and cell-support files apply to all study jobs |
| manifest | Mondrian WDL inputs JSON | Inspects file roles and cell identifiers |
| cell-counts | Eight-column DeStruct read table | Cell barcodes in read comments |
| alignment or breakpoint | Workflow inputs JSON | Supply trusted `--source-dir` and `--cromwell` paths and a configured backend. See `mondrian run --help` |

Only use trusted local WDL, runtime and configuration files. These operations can execute workflow tasks. Check access, licensing and available storage first. Original Cromwell tasks were outside this Isabl validation. The runner never executes a command taken from the API response.

The [Isabl application model](https://docs.isabl.io/writing-applications) and [documented states](https://github.com/papaemmelab/isabl_cli/blob/77554bfa64e1b468c78242f6ccbd37d99b0d9531/isabl_cli/options.py#L37-L55) inform the local rules. Local submission accepts CREATED and STAGED only. Linked analyses in the `analyses` array must be FINISHED or SUCCEEDED in the export or finish locally first. Independent branches continue after a blocked job. Links enforce ordering only. Each operation has a separately specified input. This runner never restarts an active or failed job and never marks results SUCCEEDED. `events.tsv` records local transitions. Read `jobs.tsv` and `jobs/<id>/WARNINGS.md` before using outputs.

## Warnings and recovery

**Check stderr, WARNINGS.md and analysis-status.json.** Exit 2 takes precedence over exit 3. A mixed batch can contain completed jobs and incomplete ones.

* **SKIP3** means a required input, dependency, result, permission or runtime is missing. Restore it or leave that analysis skipped. Review held jobs in your own deployment before making another submission.
* **FAIL2** means a binding, export, checksum, dependency graph or operation failed. Correct the issue and retry in a fresh directory. Discard affected outputs. Never treat a partial table as complete.
* **no_result** means no eligible match or no new local work. Check the selectors and statuses. No study result can be inferred.

## Reproduce the P011 comparison

[Study checksums](../mondrian/STUDY-VALIDATION.json) and [source references](../mondrian/STUDY-REFERENCES.json) identify the exact ENA and SRA tables for PRJNA1505691 and the [released data archive](https://zenodo.org/records/21725678). Use the archived versions because services may regenerate the tables. Extract `mmej-ecdna-paper-repo/data/COLO320DM-destruct-reads-cells.csv.gz` from `mmej-ecdna.tar.gz`. Run the [offline verifier](verify_isabl.py) with Python 3.11 or later.

```sh
python3 -B verify_isabl.py --java "$JAVA" --jar "$JAR" --runs P011-alignment-inputs.tsv \
  --runinfo P011-SRA-runinfo.csv --cell-support COLO320DM-destruct-reads-cells.csv.gz --out check.json
```

The verifier creates synthetic Isabl metadata and runs the same public inputs directly and through the local scheduler. It requires byte-identical four-library, cell-support and summary outputs against the prior validation. The measurements cover 1,420,302 released rows and 3,558 cells summed across four libraries. The verifier also exercises a failed dependency, a changed checksum and missing private configuration. No institutional service or original P011 job records are needed.
