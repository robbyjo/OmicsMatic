"""Offline SNPTracker 1.0 comparison for R016. Requires the unmodified authors' ZIP."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import zipfile
from collections import Counter
from pathlib import Path

ARCHIVE = "7874ecd728fd5ef4236f7c08521877831505050c72a360ff42e75385435d3ba3"
ORIGINAL = "0c4d38c7eb17f89ca0d4ebd5c57ff8de2d2ea3a88f093a5f42b155486e6d551a"


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
        return h.hexdigest()


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def bcp(path, rows):
    body = "".join("\t".join(map(str, row)) + "\n" for row in rows)
    path.write_bytes(gzip.compress(body.encode(), mtime=0))


def fixture(case, ids):
    case.mkdir()
    history = [(20, "Deleted"), (21, "Re-activated"), (22, "deleted")]
    bcp(case / "history.gz", [(i, 0, 0, 0, status) for i, status in history])
    pairs = [(30, 10, 11), (31, 12, 12), (32, 20, 20), (33, 31, 12),
             (34, 12, 12), (35, 50, 50), (36, 18, ""), (37, 22, 22),
             (38, 14, 14), (40, 30, ""), (41, 50, 50), (42, 41, 41),
             (43, 10, ""), (44, 10, ""), (45, 44, ""), (46, 21, 21)]
    bcp(case / "merge.gz", [(i, low, 0, 0, 0, 0, last, 0) for i, low, last in pairs])
    coords = [(10, 1, 0), (11, 1, 90), (12, "Y", 123), (13, "MT", 13),
              (14, "Un", 22), (15, "NotOn", 0), (16, "AltOnly", 2),
              (17, "Multi", 22), (18, "X", ""), (21, 2, 33), (22, 5, 10),
              (23, "XY", 456), (24, 2, 39), (24, 3, 54)]
    bcp(case / "coords.gz", [(i, chrom, pos, 1, 1) for i, chrom, pos in coords])
    body = "rsid\tp\n" + "".join(f"rs{i}\t0.{k}\n" for k, i in enumerate(ids))
    (case / "input.tsv").write_bytes(body.encode())


def invoke(case, java, jar, args, code=0):
    p = subprocess.run([java, "-Xmx256m", "-jar", jar, *args], cwd=case, timeout=120,
                       capture_output=True, text=True, errors="replace")
    require(p.returncode == code, (case, p.returncode, p.stdout, p.stderr))
    return p


def project(case, opts, name, code=0, **overrides):
    files = dict(input="input.tsv", merge="merge.gz", history="history.gz", coordinates="coords.gz")
    files.update(overrides)
    args = ["snptracker", "update", "--out", name]
    for key, val in files.items():
        args.extend(["--" + key, val])
    invoke(case, opts.java, opts.jar, [*args, "--no-config", "--no-log"], code)
    dest = case / name
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == code, status)
    if code:
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        require(("FAIL2" if code == 2 else "SKIP3") in warnings, warnings)
        for file in ("updated.tsv", "excluded.tsv"):
            require(not (dest / file).exists(), "Partial product on a failure")
    return dest


def compare(case, opts, upstream, ids):
    fixture(case, ids)
    args = ["--no-web", "--in", "input.tsv", "--rsid", "1", "--out", "ref",
            "--ref", "hg38", "--merge-file", "merge.gz", "--hist-file", "history.gz",
            "--coor-file", "coords.gz"]
    p = invoke(case, opts.java, upstream, args)
    require("v1.0" in p.stdout and not p.stderr, (p.stdout, p.stderr))
    dest = project(case, opts, "native")
    original = table(case / "ref.result.txt")
    actual = table(dest / "updated.tsv")
    require(original[0] == ["CHR", "SNP", "BP", "rsid", "p"], original[0])
    require(actual[0] == ["updated_chr", "updated_rsid", "updated_bp", "rsid", "p"], actual[0])
    require(actual[1:] == original[1:], (original, actual))

    errors = [row[:2] for row in table(case / "ref.error.txt")
              if row and not row[0].startswith(("#", "-"))]
    dropped = table(dest / "excluded.tsv")[1:]
    # The original names the input ID on duplicate/deletion and the resolved ID otherwise.
    categories = [[reason, src if reason in {"Deleted", "DuplicatedRs"} else final]
                  for _, final, reason, src, _ in dropped]
    require(categories == errors, (categories, errors))
    rows = table(case / "input.tsv")
    for n, final, reason, src, prob in dropped:
        require(rows[int(n)] == [src, prob], (n, src, prob))
    require(Counter(tuple(row[3:]) for row in actual[1:] + dropped)
            == Counter(map(tuple, rows[1:])), "Rows lost or duplicated")
    return dict(input=len(ids), updated=len(actual)-1, excluded=len(errors),
                reasons=dict(Counter(row[0] for row in errors)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "work", "receipt", "jar", "java"):
        parser.add_argument("--" + arg, type=Path, required=True)
    opts = parser.parse_args()
    opts.java = opts.java.resolve(strict=True)
    opts.jar = opts.jar.resolve(strict=True)
    archive = opts.source / "snptracker.zip"
    require(digest(archive) == ARCHIVE, "Expected the pinned SNPTracker distribution")
    require(not opts.receipt.exists(), "Choose a new receipt")
    opts.work.mkdir(parents=True)
    upstream = (opts.work / "comparison.jar").resolve()
    with zipfile.ZipFile(archive) as z:
        upstream.write_bytes(z.read("snptracker/snptracker.jar"))
    require(digest(upstream) == ORIGINAL, "SNPTracker JAR mismatch")
    project_hash = digest(opts.jar)
    cases = {
        "direct": [30, 10, 11, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 31, 32, 33, 34, 35],
        "aliases": [30, 31, 32, 33, 34, 35, 36, 37, 38, 40, 41, 42, 43, 19, 21, 22, 23, 24],
        "chain": [45, 30, 46, 31, 13, 19],
    }
    results = {name: compare(opts.work / name, opts, upstream, ids) for name, ids in cases.items()}
    case = opts.work / "direct"
    project(case, opts, "missing", 3, history="absent.gz")
    bcp(case / "cycle.gz", [(10, 11, 0, 0, 0, 0, 11), (11, 10, 0, 0, 0, 0, 10)])
    project(case, opts, "cycle", 2, merge="cycle.gz")
    require(digest(opts.jar) == project_hash, "Changed project JAR")
    report = dict(jar_sha256=project_hash, upstream_sha256=ORIGINAL, archive_sha256=ARCHIVE,
                  cases=results, missing_resource="SKIP3", cyclic_merge="FAIL2")
    with opts.receipt.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
