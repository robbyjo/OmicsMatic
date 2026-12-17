"""POIBM full-overlap numerical comparison using the authors' R and C source."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

C = "77e5a4b22629485e5cc328cff35a5799493461ba36e3e28466d1cec4d0682dd1"
R = "d561b01175cb1c2f429eb9c65e27c53401ad8a6c6a34525477cef6af611c6518"


def require(ok, details):
    if not ok:
        raise ValueError(details)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()


def invoke(cwd, args, expected=0, env=None):
    p = subprocess.run(args, cwd=cwd, capture_output=True, timeout=480, env=env)
    require(p.returncode == expected, (args, p.returncode, p.stdout[-400:], p.stderr[-1100:]))


def backend(opts):
    source = opts.source
    require(digest(source / "poibm.c") == C and digest(source / "poibm.R") == R,
            "Expected POIBM source at commit 6e187db289c13a2864ffcc9b473b1c856194a819")
    work = opts.work
    (work / "poibm.c").write_bytes((source / "poibm.c").read_bytes())
    if os.name == "nt":
        env = dict(os.environ, ZIG_GLOBAL_CACHE_DIR=str(source / "cache"),
                   ZIG_LOCAL_CACHE_DIR=str(source / "local"), TMP=str(work), TEMP=str(work))
        (work / "alloca.h").write_text("#include <malloc.h>\n", encoding="ascii")
        rhome = opts.rscript.parent
        while rhome.name.lower() != "bin" and rhome.parent != rhome:
            rhome = rhome.parent
        dll = work / "poibm.dll"
        invoke(work, [source / "tool" / "ziglang" / "zig.exe", "cc", "-target", "x86_64-windows-gnu",
                      "-O1", "-shared", "-o", dll, "poibm.c", "-I.", "-I", rhome.parent / "include",
                      rhome / "x64" / "R.dll"], env=env)
        return dll
    invoke(work, [opts.rscript.parent / "R", "CMD", "SHLIB", "poibm.c"])
    return work / "poibm.so"


def write(path, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def fixture(path, mode):
    path.mkdir()
    samples = ["A1", "CD1", "A2", "CD2", "A3"]
    vals = [
        [35, 67, 32, 85, 27], [2, 0, 7, 3, 5], [0, 12, 7, 18, 4],
        [60, 29, 50, 41, 82], [42, 33, 55, 27, 72], [19, 27, 12, 21, 22],
    ]
    if mode == "r006":
        samples += ["A_low", "CD_low_coding"]
        vals = [[2100000, 3100000, 2250000, 1800000, 3000000, 500, 200000],
                [5000000, 4450000, 5250000, 5850000, 4310000, 600, 600000],
                [1250000, 1510000, 1350000, 1640000, 1200000, 400, 70000],
                [4750000, 3000000, 4450000, 4100000, 3760000, 300, 9300000],
                [2, 1, 4, 1, 0, 0, 0],
                [3, 14, 1, 12, 0, 0, 0]]
    write(path / "batches.tsv", [["sample", "batch"]] +
          [[s, "target" if s.startswith("A") else "source"] for s in reversed(samples)])
    write(path / "counts.tsv", [["gene", "protein_coding", *samples]] +
          [[f"G{i}", int(i != 3), *r] for i, r in enumerate(vals)])


def project(opts, path, mode, name, batches="batches.tsv", code=0):
    invoke(path, [opts.java, "-jar", opts.jar, "poibm", "adjust", "--counts", "counts.tsv",
                  "--batches", batches, "--filter", mode, "--out", name, "--no-config", "--no-log"], code)
    dest = path / name
    require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code, name)
    if code:
        require(("SKIP3" if code == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text(), name)
        for stem in ("adjusted", "rounded", "factors", "samples", "excluded"):
            require(not (dest / (stem + ".tsv")).exists(), stem)
    return dest


def compare(opts, dll, mode):
    path = opts.work / mode
    fixture(path, mode)
    invoke(path, [opts.rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R"),
                  dll, opts.source / "poibm.R", mode])
    native = project(opts, path, mode, "native")
    qc = [[r[0], r[-1]] for r in read(native / "samples.tsv")]
    require(qc == read(path / "ref-qc.tsv"), qc)
    exclusions = [[r[0]] for r in read(native / "excluded.tsv")]
    require(exclusions == read(path / "ref-excluded.tsv"), exclusions)
    report = dict(removed_samples=sum(r[1] == "excluded" for r in qc), removed_genes=len(exclusions)-1)
    for stem in ("factors", "adjusted", "rounded"):
        actual = read(native / (stem + ".tsv"))
        expected = read(path / ("ref-" + stem + ".tsv"))
        require(len(actual) == len(expected) and actual[0] == expected[0], (stem, expected[0], actual[0]))
        errors = []
        for left, right in zip(actual[1:], expected[1:]):
            require(left[0] == right[0] and len(left) == len(right), (left, right))
            for x, y in zip(left[1:], right[1:]):
                a, b = float(x), float(y)
                require(math.isfinite(a) and math.isfinite(b), (a, b))
                require(a == b if stem == "rounded" else math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-10),
                        (mode, stem, left, right))
                errors.append(abs(a-b))
        report[stem] = dict(fields=len(errors), max_abs_error=max(errors))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "source", "work", "receipt", "rscript"):
        parser.add_argument("--" + arg, type=Path, required=True)
    opts = parser.parse_args()
    for arg in ("java", "jar", "source", "work", "rscript"):
        setattr(opts, arg, getattr(opts, arg).resolve())
    require(not opts.receipt.exists(), "Use a new receipt")
    opts.work.mkdir(parents=True)
    sha = digest(opts.jar)
    dll = backend(opts)
    results = {mode: compare(opts, dll, mode) for mode in ("none", "r006")}
    path = opts.work / "none"
    project(opts, path, "none", "missing", "missing.tsv", 3)
    project(opts, path, "invalid", "bad", code=2)
    require(digest(opts.jar) == sha, "Project JAR changed")
    report = dict(jar_sha256=sha, source_c_sha256=C, source_r_sha256=R, comparisons=results,
                  missing_batch="SKIP3", invalid_filter="FAIL2")
    with opts.receipt.open("x", encoding="utf-8") as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write("\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
