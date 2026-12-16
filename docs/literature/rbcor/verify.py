# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged rbcor CLI against rbcor 1.0.0 in R on a fresh workspace."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess

if not __debug__:
    raise SystemExit("Run without -O to perform the comparisons.")


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(p):
    with p.open(newline="", encoding="utf-8") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def value(x):
    return None if x == "NA" else float(x)


def evaluate(label, matrix="data.bcor", options=(), mode=None, code=0):
    cli = ["read", *options]
    if mode:
        cli = ["locus", "--z", root/"locus.z", "--gwas", root/"study.tsv", "--model", mode,
               "--lead", "28", "--window", "13", "--maf-limit", "0.125"]
    out = root/label
    proc = subprocess.run([args.java, "-jar", args.jar, "rbcor", *cli, "--bcor", root/matrix,
                           "--out", out, "--no-config", "--no-log"], capture_output=True,
                          text=True, check=False, timeout=150)
    assert proc.returncode == code, (label, proc.returncode, proc.stderr)
    assert json.loads((out/"analysis-status.json").read_text())["exit_code"] == code
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in proc.stderr
        assert not list(out.glob("*.tsv"))
        return
    expected = [[value(x) for x in row] for row in table(root/("ref-"+label+".tsv"))]
    n, m = len(expected), len(expected[0])
    head, record = table(out/"shape.tsv")
    size = dict(zip(head, record))
    assert (n, m) == (int(size["rows"]), int(size["columns"]))
    if matrix == "data.bcor":
        assert size["samples"] == "5363" and size["variants"] == "55"
        assert table(out/"variants.tsv") == table(root/"ref-variants.tsv")
    axes = table(out/"axes.tsv")[1:]
    row, col = [list(range(1, 56)) for _ in range(2)] if matrix == "data.bcor" else [list(range(1, 4)) for _ in range(2)]
    if mode:
        row = col = [int(x) for x in (root/(mode+".txt")).read_text().split()]
        selected = table(out/"selection.tsv")[1:]
        assert [int(x[0]) for x in selected if x[2] == "retained"] == row
    elif label in ("columns", "fallback"):
        col = first
    elif label == "rect":
        row, col = first, second
    elif label == "pack":
        row = col = first
    assert axes == [[name, str(i), str(index)] for name, axis in (("row",row), ("column",col))
                    for i, index in enumerate(axis,1)]
    fmt = size["format"]
    assert fmt == ({"sparse":"sparse", "masked":"sparse", "pack":"packed"}.get(label,"dense"))
    data = table(out/(fmt+".tsv"))
    if fmt == "sparse":
        assert data[0] == ["row", "column", "r"]
        actual = [[0.] * m for _ in range(n)]
        for i,j,x in data[1:]:
            actual[int(i)-1][int(j)-1] = float(x)
        assert len(data)-1 == sum(x != 0 for line in expected for x in line)
    elif fmt == "packed":
        assert n == m and len(data) == n*(n+1)//2
        actual = [[value(data[max(i,j)*(max(i,j)+1)//2+min(i,j)][0]) for j in range(m)] for i in range(n)]
    else:
        actual = [[value(x) for x in line] for line in data]
    assert actual == expected, label
    if label.startswith("width") or label in ("fallback", "masked"):
        assert "WARNING" in proc.stderr
    results[label] = dict(rows=n, columns=m, format=fmt, compared=n*m)


parser = argparse.ArgumentParser(description=__doc__)
for key in ("java", "jar", "work", "receipt", "rscript", "provider"):
    parser.add_argument("--"+key, type=lambda x: Path(x).resolve(), required=True)
args = parser.parse_args()
pkg = args.provider/"rbcor"
source = pkg/"extdata/data.bcor"
assert sha(source) == "c5acdffe73d8291d583170a41840f25750bec83275cfa9a0e8e5e8a246916893"
commit = "7b433dd19a729e0eab117e6da616faf440ef09d6"
description = (pkg/"DESCRIPTION").read_text(encoding="utf-8")
if "RemoteSha:" in description:
    assert "RemoteSha: "+commit in description
root = args.work
assert not args.receipt.exists()
root.mkdir(parents=True)
os.chdir(root)
os.environ.update(TMP=str(root), TEMP=str(root), TMPDIR=str(root), LANG="C", LC_ALL="C")
shutil.copyfile(source, root/"data.bcor")
first, second = [3,21,1,3], [1,43]
for name, vals in [("first.txt",first),("second.txt",second)]:
    (root/name).write_text("".join(f"{v}\n" for v in vals))
# Use three metadata records from the pinned example, then -0.5, +0.25 and NA.
body = source.read_bytes()[32:32+31*3]
offset = 32+len(body)
for code, width in enumerate((2,4,8,1)):
    block = b"".join(bytes(width-1)+bytes([v]) for v in (32,80,208))
    header = struct.pack("<7sQIIBQ", b"bcor1.1", offset+len(block), 101, 3, code, offset)
    (root/f"test{code}.bcor").write_bytes(header+body+block)
ref = Path(__file__).resolve().with_name("reference.R")
subprocess.run([args.rscript, "--vanilla", ref, args.provider], check=True, timeout=150)
results = {}
snps = ["--snps", root/"first.txt"]
evaluate("full")
evaluate("columns", options=snps)
evaluate("rect", options=[*snps,"--snps2",root/"second.txt"])
evaluate("sparse", options=["--format","sparse","--threshold","0.33"])
evaluate("pack", options=[*snps,"--format","packed","--packed-threshold","1"])
evaluate("fallback", options=[*snps,"--format","packed"])
for code in range(4):
    evaluate("width"+str(code), f"test{code}.bcor")
evaluate("masked", "test0.bcor", options=["--format","sparse","--threshold","0.25"])
for mode in ("cohort","meta"):
    evaluate(mode, mode=mode)
evaluate("missing","absent.bcor",code=3)
evaluate("invalid","first.txt",code=2)
report = dict(tool="rbcor", jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
              rbcor_commit=commit, fixture_sha256=sha(source), reference_sha256=sha(ref),
              versions=(root/"versions.txt").read_text().splitlines(), cases=results,
              checked=sum(v["compared"] for v in results.values()), metadata_rows=55,
              exact=True, exits=[0,2,3], phenotype="Synthetic, both R042 MAF branches")
with args.receipt.open("x", encoding="utf-8") as out:
    print(json.dumps(report, indent=2), file=out)
print("Matched", report["checked"], "matrix entries in", len(results), "comparisons.")
