"""Independent P110 table checks on artificial, already marked observations."""
import argparse
import csv
import hashlib
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path


def fixture(path):
    """Small artificial alignments. Modified calls are inputs, never inferred here."""
    pattern = "ATCG" * 20
    with (path / "ref.fa").open("w", encoding="ascii", newline="\n") as f:
        f.write(">toy\n" + pattern + "\n")
    with (path / "calls.sam").open("w", encoding="ascii", newline="\n") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:toy\tLN:80\n")
        for i in range(21):
            # Encoded probabilities bracket the strict research threshold.
            m = [255, 254, 253, 252, 251, 246, 200, 128, 50, 12, 0]
            probs = [m[(i + k) % len(m)] for k in range(5)]
            probs += [250 if i % 2 else 8, 255, 30]
            fields = ["toy%d" % i, "0", "toy", "1", "60", "80M", "*", "0", "0",
                      pattern, "I" * 80, "MM:Z:A+a.,0,0,0,0,0;C+m.,0,0,0;",
                      "ML:B:C," + ",".join(map(str, probs)), "MN:i:80"]
            f.write("\t".join(fields) + "\n")
    subprocess.run(["samtools", "faidx", "ref.fa"], cwd=path, check=True)
    subprocess.run(["samtools", "view", "-b", "-o", "calls.bam", "calls.sam"], cwd=path, check=True)
    subprocess.run(["samtools", "index", "calls.bam"], cwd=path, check=True)


def run(args, expected=0):
    result = subprocess.run(args, capture_output=True, timeout=180)
    if result.returncode != expected:
        raise ValueError(f"Unexpected exit {result.returncode}, expected {expected}: "
                         + result.stderr.decode(errors="replace")[-1000:])
    return result


def require(check, what):
    if not check:
        raise ValueError(what)


def read(file):
    with file.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def integer(x):
    return int(x)


def counts(row, kit):
    # tabular source formats have different meanings for the coverage field
    if kit:
        valid, mod, canonical, other, fail = [integer(row[i]) for i in (9, 11, 12, 13, 15)]
    else:
        canonical, mod, fail, _, other = map(integer, row[11:])
        valid = canonical + mod + other
    require(valid == canonical + mod + other, "conditional denominator")
    return valid, mod, canonical, other, fail


def check_table(data, folder, summary, kit, mark):
    rows = list(csv.reader(data.decode().splitlines(), delimiter="\t"))
    first11 = [r[:11] for r in rows]
    actual = read(folder / "sites.tsv")
    require(rows and len(rows) == len(actual), "unexpected site count")
    totals = [0] * 5
    covered = 0
    columns = ("valid", "modified", "canonical", "other", "filtered")
    for raw, value in zip(rows, actual):
        require((raw[0], raw[1], raw[2], raw[5]) == tuple(value[k] for k in
                ("chrom", "start", "end", "strand")) and value["mark"] == mark, "site key")
        expected = counts(raw, kit)
        require(expected == tuple(int(value[k]) for k in columns), "site counts")
        totals = [a + b for a, b in zip(totals, expected)]
        if expected[0]:
            covered += 1
            require(abs(float(value["fraction"]) - expected[1] / expected[0]) < 1e-14, "site fraction")
        else:
            require(value["fraction"] == "NA", "undefined site")
    require(int(summary["rows"]) == len(rows) and int(summary["covered"]) == covered, "coverage")
    require(totals == [int(summary[k]) for k in columns], "pooled counts")
    require(abs(float(summary["fraction"]) - totals[1] / totals[0]) < 1e-14, "pooled fraction")
    return dict(rows=len(rows), covered=covered, valid=totals[0], modified=totals[1],
                canonical=totals[2], other=totals[3], filtered=totals[4],
                sha256=hashlib.sha256(data).hexdigest()), first11


def compare(root, java, jar, exe, tool, mark, thresholds):
    kit = tool == "modkit"
    prefix = tool + "-" + mark
    dest = root / prefix
    bam = root / "calls.bam"
    ref = root / "ref.fa"
    cli = [java, "-jar", jar, "modcalls"]
    args = ["--tool", tool, "--mark", mark]
    flags = [] if len(thresholds) == 1 else ["--thresholds", ",".join(thresholds)]
    run([*cli, "run", *args, "--bam", bam, "--reference", ref, "--executable", exe,
         "--out", dest, *flags])
    table = read(dest / "summary.tsv")
    require(len(table) == len(thresholds), "threshold count")
    state = json.loads((dest / "analysis-status.json").read_text())
    require(state["status"] == "complete", "unexpected study comparison status")
    reports = []
    for i, threshold in enumerate(thresholds, 1):
        folder = dest / f"run-{i}"
        if kit:
            cmd = [exe, "pileup", bam, "-", "--ref", ref, "--motif", "AN", "0",
                   "--mod-thresholds", "a:" + threshold, "--threads", "1"]
        else:
            cmd = [exe, "-e", "-m", mark, ref, bam]
        data = run(cmd).stdout
        require(data == (folder / "calls.bed").read_bytes(), "upstream bytes changed")
        summary = table[i - 1]
        require(summary["threshold"] == threshold and summary["mark"] == mark, "threshold or mark")
        entry, first11 = check_table(data, folder, summary, kit, mark)
        if not kit:
            standard = run([exe, "-m", mark, ref, bam]).stdout
            require(first11 == list(csv.reader(standard.decode().splitlines(), delimiter="\t")),
                    "extended output changed the original 11 columns")
        replay = root / f"{prefix}-replay-{i}"
        run([*cli, "summarize", *args, "--bed", folder / "calls.bed", "--out", replay])
        require(digest(folder / "sites.tsv") == digest(replay / "run-1/sites.tsv"), "table-only mode")
        reports.append(dict(threshold=threshold, **entry))
    return reports


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "modkit", "modbam2bed", "out"):
        ap.add_argument("--" + name, type=Path, required=True)
    a = ap.parse_args()
    if a.out.exists() or not a.out.parent.is_dir() or not shutil.which("samtools"):
        ap.error("Provide samtools on PATH and a new report path in an existing directory.")
    java, jar, modkit, modbam = (p.resolve(strict=True) for p in (a.java, a.jar, a.modkit, a.modbam2bed))
    report = dict(jar_sha256=digest(jar), modkit_sha256=digest(modkit), modbam2bed_sha256=digest(modbam),
                  samtools=run(["samtools", "--version"]).stdout.splitlines()[0].decode())
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fixture(root)
        for mark in ("6mA", "5mC"):
            report[mark] = compare(root, java, jar, modbam, "modbam2bed", mark, ["NA"])
        report["study"] = compare(root, java, jar, modkit, "modkit", "6mA", ["0.995"])
        alternative = root / "other"
        alternative.mkdir()
        for path in root.iterdir():
            if path.is_file():
                shutil.copyfile(path, alternative / path.name)
        report["comparison"] = compare(alternative, java, jar, modkit, "modkit", "6mA", ["0.9", "0.995"])
        low, high = report["comparison"]
        require(report["study"][0] == high and low["modified"] > high["modified"], "threshold behavior")
        cli = [java, "-jar", jar, "modcalls", "run", "--tool", "modkit", "--mark", "6mA",
               "--bam", root / "calls.bam", "--reference", root / "ref.fa"]
        for name, program in (("missing", root / "absent"), ("wrong-version", modbam)):
            dest = root / name
            proc = run([*cli, "--executable", program, "--out", dest], 3)
            require(b"SKIP3" in proc.stderr and not (dest / "summary.tsv").exists(), "runtime skip")
        require(report["jar_sha256"] == digest(jar), "package changed")
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
