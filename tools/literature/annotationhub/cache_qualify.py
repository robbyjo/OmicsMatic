"""Compare packaged cache inspection with independently generated BiocFileCache results."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        assert rows.fieldnames == ["rid","rname","rtype","fpath","rpath","local_exists"]
        return list(rows)


def compare(jar, cache, reference, dest):
    dest.mkdir(parents=True, exist_ok=False)
    expected = table(reference / "all.tsv")
    selected = table(reference / "selected.tsv")
    assert expected and selected
    database = cache / "BiocFileCache.sqlite"
    before = sha(database)

    def run(label, op, args, result):
        out = dest / label
        call = ["java","-jar",str(jar),"biocfilecache",op,"--cache",str(cache),*args,"--out",str(out)]
        p = subprocess.run(call, capture_output=True, text=True)
        assert p.returncode == result, (label,p.returncode,p.stderr[-1500:])
        return out

    checks = {}
    cases = [
        ("inventory","list",[],expected),
        ("multiple_ids","resolve",["--rids",str(reference / "ids.txt")],selected),
        ("single_id","resolve",["--rid",expected[-1]["rid"]],[expected[-1]]),
        ("exact_name","list",["--name",expected[0]["rname"]],[r for r in expected if r["rname"]==expected[0]["rname"]]),
    ]
    for label, op, args, wanted in cases:
        out = run(label,op,args,0)
        assert table(out / "resources.tsv") == wanted, label
        missing = sum(r["local_exists"] == "false" for r in wanted)
        if missing:
            assert "restore the payload" in (out / "WARNINGS.md").read_text()
        checks[label] = dict(rows=len(wanted), missing_paths=missing, all_core_columns_match=True)
    invalid = "BFC0000000000"
    assert not any(r["rid"]==invalid for r in expected)
    rejected = run("unknown","resolve",["--rid",invalid],2)
    assert invalid in (rejected / "WARNINGS.md").read_text() and not (rejected / "resources.tsv").exists()
    assert sha(database)==before
    receipt=dict(status="PASS", jar_sha256=sha(jar), database_sha256=before,
                 runtime=(reference / "versions.txt").read_text().splitlines(), records=len(expected),
                 by_type={k:sum(r["rtype"]==k for r in expected) for k in sorted({r["rtype"] for r in expected})},
                 unknown_resource_exit_code=2, database_bytes_unchanged=True, comparisons=checks)
    with (dest / "qualification.json").open("x") as f:
        json.dump(receipt,f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","cache","reference","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    a=parser.parse_args()
    compare(a.jar.resolve(),a.cache.resolve(),a.reference.resolve(),a.out.resolve())
