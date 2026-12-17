# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the SVRare command with Oxford-Eye/SVRare-GEL and R029."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)
    return path


def fixture(work):
    calls = [["family", "sample", "chrom", "start", "end", "sv_id", "copies", "filter"]]
    panel = [["gene", "chrom", "start", "end", "cds_start", "cds_end", "hi"]]

    def add(chrom, start, end, sample=None, copies=1, flag="PASS"):
        if sample is None:
            sample = len(calls)
        calls.append([f"F{sample//3}", f"P{sample}", chrom, start, end,
                      "MantaINV:"+str(len(calls)), copies, flag])

    # Transitive and nested events, exact and subthreshold overlaps, repeat
    # carriers, filtered calls, homozygous dosage and AC 5 versus 6.
    panel.extend([["A", "1", 100, 500, 220, 235, 3],
                  ["A", "1", 100, 500, 405, 420, 3],
                  ["B", "1", 480, 550, 490, 510, 3],
                  ["C", "1", 50, 500, 300, 350, 2]])
    add("chr1", 190, 290, copies=2)
    add("1", 200, 300, copies=2)
    add("1", 210, 310)
    add("1", 210, 310, sample=3)
    add("1", 120, 170)
    add("1", 120, 160)
    add("1", 320, 370)
    add("1", 320, 359)
    add("1", 220, 235)
    add("1", 220, 234)
    add("1", 1, 560)
    add("1", 390, 510, flag="MinQUAL")
    add("1", 395, 512, flag="NoPairSupport;MinQUAL")
    for _ in range(3):
        add("1", 40, 140, copies=2)
    # The same coordinates on different chromosomes must never share a cluster.
    for chrom in ("2", "X", "Y"):
        for i in range(34):
            pos = 10000 + 2000*i
            panel.append([f"G{chrom}_{i}", chrom, pos+110, pos+1200, pos+210, pos+240, 3])
            for j in range(1+i % 7):
                add(chrom, pos+23*j, pos+490+7*j)
    calls.append(["F0", "P0", "1", 40, 140, "MantaDEL:1", 1, "PASS"])
    save(work / "calls.tsv", [calls[0], *reversed(calls[1:])])
    save(work / "targets.tsv", panel)
    return calls, panel


def expected(calls, panel, clusters):
    index = {row[5]: row for row in calls[1:] if row[5].startswith("MantaINV:")}
    check(sorted(index) == sorted(x for group in clusters for x in group), "Incomplete reference")
    regions = {}
    for gene, chrom, left, right, lo, hi, score in panel[1:]:
        if score == 3:
            regions.setdefault((gene, chrom, left, right), set()).add((lo, hi))

    def order(key):
        _, _, chrom, start, end, *_ = index[key]
        return chrom.removeprefix("chr"), start, end

    summary = [["cluster", "chrom", "outer_start", "outer_end", "calls", "participants",
                "families", "apparent_ac", "rare"]]
    screen = [["cluster", "family", "sample", "sv_id", "chrom", "start", "end", "copies", "filter", "status"]]
    hits = [["cluster", "family", "sample", "sv_id", "chrom", "start", "end", "gene", "criterion", "filter", "apparent_ac"]]
    clusters.sort(key=lambda group: min(map(order, group)))
    for number, group in enumerate(clusters, 1):
        cid = "INV"+str(number)
        group.sort(key=lambda key: (*order(key), -int(key.split(":")[1])))
        chrom = order(group[0])[0]
        families = {index[key][0] for key in group}
        carriers = {index[key][1]: index[key][6] for key in group}
        ac = sum(carriers.values())
        summary.append([cid, chrom, min(index[k][3] for k in group), max(index[k][4] for k in group),
                        len(group), len(carriers), len(families), ac, str(ac <= 5).lower()])
        for key in group:
            family, sample, _, p, q, _, copies, flag = index[key]
            row = [cid, family, sample, key, chrom, p, q]
            if ac > 5:
                status = "above_ac_limit"
            elif "NoPairSupport" in flag.split(";"):
                status = "no_pair_support"
            else:
                status = "no_target_breakpoint"
                matches = []
                for (gene, c, start, end), coding in regions.items():
                    if c != chrom:
                        continue
                    n = sum(start <= bp <= end for bp in (p, q))
                    if n == 1:
                        matches.append((gene, "one_breakpoint"))
                    elif n == 2:
                        status = "no_coding_exon_spanned"
                        if any(p <= lo <= hi <= q for lo, hi in coding):
                            matches.append((gene, "coding_exon"))
                for gene, reason in matches:
                    hits.append([*row, gene, reason, flag, ac])
                    status = "prioritized"
            screen.append([*row, copies, flag, status])
    check(len({r[-1] for r in screen[1:]}) == 5, "Exercise every outcome")
    return {"clusters.tsv": summary, "screen.tsv": screen, "prioritized.tsv": hits}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("java", "jar", "python", "work", "receipt", "source"):
        p.add_argument("--" + opt, required=True, type=Path)
    a = p.parse_args()
    check(not a.receipt.exists(), "Choose a new receipt path")
    a.work.mkdir(parents=True)
    source = a.source / "interval.py" if a.source.is_dir() else a.source
    source_hash, jar_hash = digest(source), digest(a.jar)
    calls, targets = fixture(a.work)
    ref = Path(__file__).resolve().with_name("reference.py")
    python = a.python.resolve() if a.python.is_file() else a.python
    subprocess.run([python, "-I", "-B", ref, source.resolve()], cwd=a.work, timeout=180, check=True,
                   env=dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
    oracle = json.loads((a.work / "reference.json").read_text())
    tables = expected(calls, targets, oracle["clusters"])
    outputs = {}

    def run(name, panel, code):
        out = a.work / name
        cmd = [a.java, "-jar", a.jar, "svrare", "inversions", "--calls", a.work / "calls.tsv",
               "--targets", panel, "--out", out, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        check(proc.returncode == code, f"{name} exited {proc.returncode}\n{proc.stderr}")
        check(json.loads((out / "analysis-status.json").read_text())["exit_code"] == code, name)
        log = (out / "WARNINGS.md").read_text(encoding="utf-8")
        if code:
            tag = "SKIP3" if code == 3 else "FAIL2"
            check(tag in proc.stderr and tag in log and not list(out.glob("*.tsv")), tag)
            return
        check("each carrier once" in log and "non-MantaINV" in log and "Review FILTER" in log, "Warnings")
        for file, rows in tables.items():
            expected_rows = [list(map(str, row)) for row in rows]
            check(read(out / file) == expected_rows, f"Incorrect {file}")
            outputs[file] = dict(rows=len(rows)-1, sha256=digest(out / file))

    run("screen", a.work / "targets.tsv", 0)
    run("missing", a.work / "absent.tsv", 3)
    run("invalid", save(a.work / "invalid.tsv", [targets[0], ["A", 1, 100, 200, 30, 40, 3]]), 2)
    check(digest(source) == source_hash and digest(a.jar) == jar_hash, "Source or JAR changed")
    receipt = dict(jar_sha256=jar_hash, source_sha256=source_hash, verifier_sha256=digest(Path(__file__)),
                   reference_sha256=digest(ref), runtime=oracle["runtime"], outputs=outputs,
                   exit_codes={"missing": 3, "invalid": 2})
    with a.receipt.open("x", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
        f.write("\n")
    print("SVRare verified", {name: data["rows"] for name, data in outputs.items()}, "SKIP3 FAIL2")


if __name__ == "__main__":
    main()
