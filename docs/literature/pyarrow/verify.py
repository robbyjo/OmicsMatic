"""Test the pinned P250 file methods with generated cohort records and a packaged JAR."""
import argparse
import ast
import csv as stdcsv
import hashlib
import json
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import warnings

import numpy as np
import pandas as pd
import pyarrow as pa
from pyarrow import csv
import pyarrow.parquet as pq

BASE = "https://raw.githubusercontent.com/astrazeneca-cgr-publications/milton-release/98dc4a5402f6de7d030cabd2e37c60a0b4d6cdb3/milton/"
SOURCES = {
    "ukb_csv_to_parquet.py": "9e7267921a500376ea46e8a1592589e04ff3ac670075956125798fb089a0761f",
    "data_source.py": "732361fd8c95ded6e7bd268074e5f628dea2f3cbe6aec23b8049ae01075bd34e",
}


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(buf)
    return digest.hexdigest()


def originals(directory):
    scope = dict(re=re, pd=pd, np=np, pa=pa, pq=pq, csv=csv, Path=Path,
                 read_table=pq.read_table, tqdm=lambda batches: batches)
    names = {"ehr_csv_to_parquet", "load_csv_partition", "csv_to_parquet", "_read_raw_file", "_read_parquet"}
    for name, checksum in SOURCES.items():
        source = (directory/name).read_bytes()
        if hashlib.sha256(source).hexdigest() != checksum:
            raise ValueError("Restore the original from "+BASE+name)
        nodes = [n for n in ast.walk(ast.parse(source)) if isinstance(n, ast.FunctionDef) and n.name in names]
        exec(compile(ast.Module(nodes, type_ignores=[]), name, "exec"), scope)
    dataset = type("Dataset", (), {k: scope[k] for k in ("_read_raw_file", "_read_parquet")})
    return SimpleNamespace(dataset=dataset(), **{k: scope[k] for k in names})


def compare(a, tmp):
    ref = originals(a.source)
    versions = [platform.python_version(), pa.__version__, pd.__version__, np.__version__]
    if versions[1:] != ["14.0.2", "2.1.4", "1.22.4"]:
        raise ValueError("Use the versions in requirements.txt")

    def invoke(name, cmd, expected=0, python=sys.executable):
        dest = tmp/name
        p = subprocess.run([a.java,"-jar",a.jar,"pyarrow",*cmd,"--python",python,"--out",dest,"--no-config","--no-log"],
                           cwd=tmp, capture_output=True, text=True, timeout=120)
        if p.returncode != expected:
            raise RuntimeError(p.stdout+p.stderr)
        if expected:
            token = "SKIP3" if expected == 3 else "FAIL2"
            if token not in p.stderr or token not in (dest/"WARNINGS.md").read_text():
                raise ValueError("Missing failure warning")
            if list(dest.glob("*.parquet")) or list(dest.glob("*.tsv")):
                raise ValueError("Results retained on failure")
        else:
            with (dest/"summary.tsv").open() as buf:
                summary = next(stdcsv.reader(buf, delimiter="\t"))
                values = next(stdcsv.reader(buf, delimiter="\t"))
                if values[:4] != versions or summary[1] != "pyarrow":
                    raise ValueError("Unexpected runtime")
        return dest

    def check(actual, expected):
        if sha(actual) != sha(expected):
            raise ValueError(f"Parquet bytes differ for {actual.name}")
        x, y = pq.read_table(actual), pq.read_table(expected)
        if not x.equals(y, check_metadata=True):
            raise ValueError("Mismatch in decoded values or schema")
        cols = pq.ParquetFile(actual).metadata.row_group(0)
        if any(cols.column(i).statistics is not None for i in range(cols.num_columns)):
            raise ValueError("MILTON requests no Parquet statistics")
        return len(x)

    gp = tmp/"synthetic.txt"
    fields = ["eid","data_provider","event_dt","read_2","read_3"]
    with gp.open("w", encoding="cp1252", newline="") as f:
        writer = stdcsv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields + ["value1", "value2"])
        for i in range(160):
            writer.writerow([700+i%16, 1+i%3, f"{1+i%24:02d}/10/2023" if i%5 else "",
                             "A.1" if i%4 else "É.3", "D13" if i%6 else "", "unused", i])
    block = 1024
    ehr = ["ehr", "--input", gp, "--block-bytes", str(block)]
    dest = invoke("ehr", ehr)
    oracle = tmp/"oracle"
    ref.ehr_csv_to_parquet(gp, oracle, read_options=csv.ReadOptions(block_size=block, encoding="cp1252", use_threads=True),
        parse_options=csv.ParseOptions(delimiter="\t"),
        convert_options=csv.ConvertOptions(include_columns=fields, strings_can_be_null=True, auto_dict_encode=True,
            column_types={"value1": pa.string(), "value2": pa.string()}, timestamp_parsers=["%d/%m/%Y"]),
        use_dictionary=["read_2", "read_3"], write_statistics=False)
    expected = [oracle/f"part-{i}.parquet" for i in range(len(list(oracle.glob("*.parquet"))))]
    if len(expected) < 2 or len(expected) != len(list(dest.glob("*.parquet"))):
        raise ValueError("Expected multiple matching Parquet parts")
    total = sum(check(dest/p.name, p) for p in expected)
    if total != 160:
        raise ValueError("Clinical row count mismatch")

    exclude = tmp/"exclude.txt"
    exclude.write_bytes(b"700\n705\n999\n")
    cols = ["read_3", "event_dt", "read_2"]
    output = invoke("projection", ["project","--input",dest,"--columns",",".join(cols),"--exclude",exclude])
    frames = [ref.dataset._read_parquet(p, cols, "eid", [700,705,999]) for p in expected]
    projected = "".join(df.to_csv(sep="\t", header=i==0, lineterminator="\n") for i, df in enumerate(frames))
    if projected.encode() != (output/"cohort.tsv").read_bytes() or sum(map(len, frames)) != 140:
        raise ValueError("Projection, excluded IDs, order or date conversion differs")

    schema = tmp/"schema.tsv"
    schema.write_bytes(b"field_id\tvalue_type\n1\t11\n2\t21\n3\t31\n4\t41\n5\t51\n393\t11\n")
    cohort = tmp/"cohort.csv-split-00"
    rows = [
        "eid,1-0.0,2-0.0,3-0.0,4-0.0,5-0.0,393-0.0,999-0.0",
        '1,4,002,4.1,"café, text",2021-12-13,9,12',
        "2,,001,5.2,missing,,1,43",
        "3,7,,3.8,control,2021-10-02,0,21",
    ]
    cohort.write_bytes(("\n".join(rows)+"\n").encode("cp1252"))
    types = {"eid":"int64", "1-0.0":"float64", "2-0.0":pd.StringDtype(), "3-0.0":"float64", "4-0.0":pd.StringDtype()}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="The argument 'infer_datetime_format' is deprecated.*")
        known = ref.csv_to_parquet(cohort, oracle, dict(types, **{"5-0.0":"timestamp"}), rows[0].split(","), types, ["5-0.0"])
    converted = invoke("converted", ["ukb","--input",cohort,"--schema",schema])
    n = check(converted/"part-0.parquet", known)
    if n != 3 or "omitted.tsv" not in (converted/"WARNINGS.md").read_text():
        raise ValueError("Missing MILTON omitted-field warning")
    invalid = tmp/"invalid.tsv"
    invalid.write_bytes(b"eid\tx\n10\t3\n")
    invoke("invalid", ["ehr","--input",invalid], 2)
    invalid.write_bytes(b"eid\tdata_provider\tevent_dt\tread_2\tread_3\nABC\t2\t01/01/2022\tA1\tB2\n")
    invoke("invalid_id", ["ehr","--input",invalid,"--block-bytes","1024"], 2)
    invalid.write_bytes(b"eid\tdata_provider\tevent_dt\tread_2\tread_3\n12\t2\tno-date\tA1\tB2\n")
    unparsed = invoke("unparsed", ["ehr","--input",invalid,"--block-bytes","1024"])
    if "event_dt" not in (unparsed/"WARNINGS.md").read_text():
        raise ValueError("Require a date inference warning")
    invoke("runtime", ehr, 3, str(tmp/"missingpython"))
    return {
        "jar_sha256": sha(a.jar), "verifier_sha256": sha(Path(__file__)),
        "source_sha256": {BASE+k:v for k,v in SOURCES.items()},
        "versions": dict(zip(["python","pyarrow","pandas","numpy"], versions)),
        "data": "synthetic", "clinical_rows": total, "clinical_parts": len(expected),
        "cohort_rows": n, "projected_rows": sum(map(len,frames)),
        "matching_parquet_bytes_and_tables": True, "matching_projection_bytes": True,
        "invalid_header_exit": 2, "invalid_id_exit": 2, "inferred_string_date_warning": True, "missing_runtime_exit": 3,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory() as temp:
        result = compare(args, Path(temp))
    args.out.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False)+"\n", encoding="utf-8", newline="\n")
