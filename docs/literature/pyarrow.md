# PyArrow for MILTON cohort files

[P250, Garg et al., Nature Genetics](https://doi.org/10.1038/s41588-024-01898-1) used PyArrow 14.0.2 for MILTON. These commands run the [released conversion operations](https://github.com/astrazeneca-cgr-publications/milton-release/blob/98dc4a5402f6de7d030cabd2e37c60a0b4d6cdb3/milton/ukb_csv_to_parquet.py) and [Parquet selection](https://github.com/astrazeneca-cgr-publications/milton-release/blob/98dc4a5402f6de7d030cabd2e37c60a0b4d6cdb3/milton/data_source.py) locally. Use trusted files that you are authorized to process. The adapter requires no network and performs no disease modeling.

## Install once

If installation is allowed, use a private Python 3.10 environment with [these pinned packages](pyarrow/requirements.txt). The comparison used CPython 3.10.13, [PyArrow 14.0.2](https://pypi.org/project/pyarrow/14.0.2/), pandas 2.1.4 and NumPy 1.22.4. On Unix run

```sh
python3.10 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r docs/literature/pyarrow/requirements.txt
```

On Windows use `py -3.10 -m venv .venv` and substitute `.venv\Scripts\python.exe` for `.venv/bin/python`. Choose a fresh output path. Optional `--timeout SECONDS` defaults to 3600.

**SKIP3** means an input or runtime is missing or incompatible. Restore the file or set `--python` to the pinned interpreter. If installation is prohibited, leave this analysis skipped.

**FAIL2** indicates invalid input, an execution failure or an unusable output path. Check stderr and `WARNINGS.md` where available. Correct the issue and use a fresh output path. Skipped or failed analyses publish no tables.

## Convert clinical events

```sh
java -jar omicsmatic.jar pyarrow ehr --input gp_clinical.txt --python .venv/bin/python --out events
```

Use a CP1252 tab-separated file with a header. The [MILTON example](https://github.com/astrazeneca-cgr-publications/milton-release/blob/98dc4a5402f6de7d030cabd2e37c60a0b4d6cdb3/README.md) selects `eid`, `data_provider`, `event_dt`, `read_2` and `read_3` in that order, dropping other fields. Repeated IDs represent separate events. Give integer IDs and dates like `31/10/2023`. Arrow uses day/month/year timestamp parsing, nullable strings, automatic dictionary inference and Parquet dictionary encoding for the two read-code columns. One `part-N.parquet` is written per record batch with statistics disabled.

`--block-bytes` defaults to 1073741824 as in the release example. Reduce it to limit memory or increase it if records exceed a block. The first block determines Arrow types. Changing block size can change type inference and file boundaries. A warning about `event_dt` means dates were retained under a different inferred type. Check date formatting and missing values in the first block before relying on dates.

## Convert a cohort CSV partition

```sh
java -jar omicsmatic.jar pyarrow ukb --input cohort.csv --schema fields.tsv --python .venv/bin/python --out cohort
```

The CP1252 CSV begins with `eid`, a non-null integer, then fields such as `21001-0.0`. Start each partition with a header. Provide a UTF-8 tab-separated schema with integer columns `field_id` and `value_type`. Only the numeric prefix before the first hyphen is used for lookup. Here is an example.

```text
field_id	value_type
21001	31
53	51
```

| Type code | Conversion |
| --- | --- |
| 11, 31 | float64 with nulls, including integer fields |
| 21, 22, 41, 101 | pandas string, retaining leading zeros |
| 51, 61 | Parsed dates or timestamps |

MILTON omits `393-0.0` and fields without a schema entry. Review `omitted.tsv` and `WARNINGS.md` before using the output. At least one non-ID column must remain. This mode holds one partition in memory and produces `part-0.parquet` without dictionary encoding or statistics. Supply manageable partitions separately. It leaves the original files untouched and requires no distributed scheduler.

## Select columns and exclude participants

```sh
java -jar omicsmatic.jar pyarrow project --input events --columns read_3,event_dt,read_2 --exclude eids.txt --python .venv/bin/python --out selected
```

Supply one Parquet file or a directory of top-level `.parquet` parts. Files named `part-N.parquet` are read in numeric order, then other files by name. The UTF-8 `cohort.tsv` starts with `eid` and follows MILTON's sorted selection order, here `event_dt`, `read_2`, `read_3`. Dates use pandas nanosecond resolution before text export. Null fields are empty. Request fields once each without `eid`. If supplied, `--exclude` takes one nonnegative integer per line without a header. Every row for a listed ID is dropped. Absent IDs are ignored. All other rows retain within-file order, including repeats. Projection holds the selected columns of one part at a time in memory.

Each success writes `summary.tsv` with versions, row and part counts and omitted-column count. Review it together with the manifest. Keep results and exclusions under the same access controls as the source.

## Reproduce the comparison

Save [ukb_csv_to_parquet.py](https://raw.githubusercontent.com/astrazeneca-cgr-publications/milton-release/98dc4a5402f6de7d030cabd2e37c60a0b4d6cdb3/milton/ukb_csv_to_parquet.py) and [data_source.py](https://raw.githubusercontent.com/astrazeneca-cgr-publications/milton-release/98dc4a5402f6de7d030cabd2e37c60a0b4d6cdb3/milton/data_source.py) under `sources/`. The [verifier](pyarrow/verify.py) checks both source digests before executing five original file methods, omitting progress display and distributed imports.

```sh
.venv/bin/python -I -B docs/literature/pyarrow/verify.py --source sources --jar omicsmatic.jar --java java --out check.json
```

Tests compare Parquet bytes, decoded schemas and values on 160 synthetic clinical events across six parts and three synthetic cohort rows. They compare all 140 exported events after exclusions, including dates and order, and check warnings and exit codes. No UK Biobank records or published association results were used.
