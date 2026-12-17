"""Compare packaged TelSeq on synthetic BAM and SAM with the v0.0.2 Linux reference run."""
import argparse
import base64
import csv
import hashlib
import json
from pathlib import Path
import runpy
import subprocess

REFERENCE = runpy.run_path(str(Path(__file__).with_name("reference.py")))
TABLE_DIGEST = "ba9b77a979db1928fdeb42996bd4051b76f886f34bace6651ba6fc4282c65b71"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def run(opts, filename, name, extra=(), code=0):
    output = opts.work / name
    p = subprocess.run([opts.java, "-jar", opts.jar, "telseq", "estimate", "--input", filename,
                        "--out", name, *extra, "--no-config", "--no-log"], cwd=opts.work,
                       capture_output=True, timeout=120)
    require(p.returncode == code, (name, p.returncode, p.stderr[-550:]))
    status = json.loads((output / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == code, status)
    if code:
        require(("FAIL2" if code == 2 else "SKIP3") in (output / "WARNINGS.md").read_text(), name)
        for stem in ("estimates", "diagnostics"):
            require(not (output / (stem + ".tsv")).exists(), stem)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "source", "work", "receipt"):
        parser.add_argument("--" + arg, required=True, type=Path)
    opts = parser.parse_args()
    opts.java = opts.java.resolve(strict=True)
    opts.jar = opts.jar.resolve(strict=True)
    jar_hash = sha(opts.jar)
    source = opts.source / "telseq-reference.json"
    evidence = json.loads(source.read_text(encoding="utf-8"))
    require(evidence["commit"] == REFERENCE["COMMIT"] and evidence["source_sha256"] == REFERENCE["PINS"],
            "Expected the unmodified v0.0.2 sources")
    require(evidence["banner"] == "TelSeq Version 0.0.1", "Unexpected embedded version")
    tables = {k: v["table"] for k, v in evidence["cases"].items()}
    require(REFERENCE["digest"](json.dumps(tables, sort_keys=True).encode()) == TABLE_DIGEST,
            "Upstream results differ from the pinned source comparison")
    require(not opts.receipt.exists(), "Choose a new receipt")
    opts.work.mkdir(parents=True)
    reports = {}
    for name, length, threshold, sam in REFERENCE["cases"]():
        case = evidence["cases"][name]
        bam = base64.b64decode(case["bam"], validate=True)
        require(REFERENCE["digest"](sam) == case["sam_sha256"] and
                REFERENCE["digest"](bam) == case["bam_sha256"], name)
        args = [] if (length, threshold) == (150, 10) else [
            "--read-length", str(length), "--threshold", str(threshold)]
        if name in ("merge", "ignore"):
            args.extend(["--grouping", name])
        expected = [row.rstrip("\t").split("\t") for row in case["table"].splitlines()]
        unknown = sum(row[6] == "UNKNOWN" for row in expected[1:])
        for ext, data in (("bam", bam), ("sam", sam)):
            filename = f"{name}.{ext}"
            (opts.work / filename).write_bytes(data)
            out = run(opts, filename, f"native-{name}-{ext}", args)
            actual = read(out / "estimates.tsv")
            require(actual == expected, (name, ext, actual, expected))
            details = read(out / "diagnostics.tsv")[1:]
            require([(r[0], r[-1] == "estimated") for r in details]
                    == [(r[0], r[6] != "UNKNOWN") for r in expected[1:]], details)
            if unknown:
                require("UNKNOWN" in (out / "WARNINGS.md").read_text(encoding="utf-8"), name)
        reports[name] = dict(groups=len(expected)-1, unknown=unknown, columns=len(expected[0]))
    require(set(reports) == set(tables), "Case coverage mismatch")
    run(opts, "absent.bam", "missing-file", code=3)
    run(opts, "groups.bam", "pooled", ["--grouping", "merge"], code=2)
    run(opts, "groups.bam", "bad-k", ["--threshold", "26"], code=2)
    out = run(opts, "groups.bam", "single-pass", ["--terminal-record", "once"])
    c = next(row for row in read(out / "estimates.tsv") if row[0] == "C")
    require(c[3] == "3" and c[6] == "4822.04", c)
    require(sha(opts.jar) == jar_hash, "Project JAR changed")
    report = dict(jar_sha256=jar_hash, commit=evidence["commit"], banner=evidence["banner"],
                  upstream_tables_sha256=TABLE_DIGEST, formats=["bam", "sam"], reports=reports,
                  missing_file="SKIP3", pooled_individuals="FAIL2", invalid_threshold="FAIL2",
                  count_terminal_once=True)
    with opts.receipt.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
