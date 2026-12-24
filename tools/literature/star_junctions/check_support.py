#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check custom STAR support statistics, spill boundaries and withheld results on synthetic tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(root, java, jar):
    samples, sites = 96, 2048
    cap = 177  # Cross the 32 x 32 merge boundary.
    rng = random.Random(1224)
    (root / "dictionary.tsv").write_text("chr1\t20000\n", encoding="ascii")
    listed = ["sample_id\tpath"]
    expected = [[] for _ in range(sites)]
    for i in range(samples):
        listed.append(f"s{i}\ts{i}.tab")
        rows = []
        for j in range(sites):
            u = (1 << 32) - 1 if j == 0 else rng.randrange(1, 8)
            m, h = rng.randrange(6), rng.randrange(2, 50)
            expected[j].append((u, m, h))
            rows.append(f"chr1\t{j+10}\t{j+110}\t1\t1\t0\t{u}\t{m}\t{h}\n")
        rng.shuffle(rows)
        (root / f"s{i}.tab").write_text("".join(rows), encoding="ascii")
    (root / "samples.tsv").write_text("\n".join(listed) + "\n", encoding="ascii")

    def invoke(dest, code, limit=cap):
        args = [java, "-Xmx128m", "-jar", jar, "star-tools", "--method", "junctions",
                "--dictionary", "dictionary.tsv", "--samples", "samples.tsv",
                "--profile", "custom", "--scope", "pooled", "--support", "total",
                "--min-overhang", 22, "--min-reads", 354, "--min-samples", 55,
                "--max-records-in-ram", str(limit), "--out", dest, "--no-config"]
        proc = subprocess.run(list(map(str, args)), cwd=root, capture_output=True, timeout=240)
        require(proc.returncode == code, f"{dest}: {proc.returncode}, {proc.stderr[-640:]!r}")
        out = root / dest
        if code:
            require(("FAIL2" if code == 2 else "SKIP3") in (out / "WARNINGS.md").read_text(encoding="utf8"),
                    "Missing recovery guidance")
            require(not any((out / f).exists() for f in ("inputs.tsv", "results.tsv", "junctions.tab")),
                    "Failed operation released partial tables")
        require(not list(out.rglob("*.gz")), "Temporary sort data retained")
        return out

    small = invoke("spill", 0)
    large = invoke("memory", 0, 250000)
    outputs = ("inputs.tsv", "results.tsv", "junctions.tab")
    for f in outputs:
        require(sha(small / f) == sha(large / f), f"Spill disagreement in {f}")
    selected = []
    with (small / "results.tsv").open(encoding="utf8") as table:
        for j, (row, obs) in enumerate(zip(csv.DictReader(table, delimiter="\t"), expected, strict=True)):
            eligible = [u + m for u, m, h in obs if h >= 22]
            reason = ("pooled_support" if sum(eligible) < 354 else
                      "sample_count" if len(eligible) < 55 else "pass")
            wanted = (j + 10, j + 110, sum(u for u, _, _ in obs), sum(m for _, m, _ in obs),
                      max(h for _, _, h in obs), samples, sum(eligible), len(eligible),
                      sum(count >= 354 for count in eligible))
            keys = ("start", "end", "unique_reads", "multimapping_reads", "max_overhang", "observed_samples",
                    "eligible_reads", "supporting_samples", "qualifying_samples")
            require(tuple(int(row[k]) for k in keys) == wanted and row["reason"] == reason
                    and row["selected"] == str(reason == "pass").lower(), f"Wrong aggregate at site {j}")
            if reason == "pass":
                selected.append(f"chr1\t{j+10}\t{j+110}\t1")
    require(0 < len(selected) < sites and selected == (small / "junctions.tab").read_text().splitlines(),
            "Unexpected selected junction list")
    # Repeat an early observation after multiple flushes in the last sample.
    last = root / f"s{samples-1}.tab"
    duplicate = last.read_text(encoding="ascii").splitlines()[0]
    with last.open("a", encoding="ascii") as f:
        f.write(duplicate + "\n")
    invoke("duplicate", 2, 4096)
    with (root / "samples.tsv").open("a", encoding="ascii") as f:
        f.write("absent\tmissing.tab\n")
    invoke("missing", 3)
    return dict(synthetic=True, samples=samples, sites=sites, input_rows=sites*samples, selected=len(selected),
                memory_limits=[cap, 250000], failures=[2, 3], audit_sha256=sha(small / "results.tsv"),
                selected_sha256=sha(small / "junctions.tab"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report filename")
    java = shutil.which(args.java)
    require(java, "Supply a Java executable")
    jar = args.jar.resolve(strict=True)
    before = sha(jar)
    with tempfile.TemporaryDirectory(prefix="sj-audit-") as tmp:
        result = check(Path(tmp), str(Path(java).resolve()), str(jar))
    require(before == sha(jar), "JAR changed during verification")
    result.update(jar_sha256=before, verifier_sha256=sha(Path(__file__)))
    with args.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print(result)


if __name__ == "__main__":
    main()
