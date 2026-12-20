#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged Java implementation with three exact PLINK Win64 builds.

The two-study region exercises the P072 field aliases. It is a technical control,
not a replay of the original multi-ancestry cohorts. Additional small reports
exercise release-specific behavior. Only aggregate comparisons are retained.
"""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


BUILDS = (
    ("old", "1.90b6.21", "19 Oct 2020", "cc18208102779ad856e430a9b48f18d04287dec871e2103ce584b7938952944e"),
    ("sep", "1.9.0", "27 Sep 2026", "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b"),
    ("dec", "1.9.2", "8 Dec 2026", "6e39ff6fd81b854e650958ba1622820647acc9ba6c9813bdd5c7b7cf661a5e3a"),
)
ALIASES = dict(snp="MARKERNAME", a1="EA", a2="NEA", bp="POSITION", chr="CHROMOSOME", se="SE")
STUDIES = ("BBJ", "EUR")
SOURCE_HEADER = "CHROMOSOME POSITION MARKERNAME EA NEA BETA SE".split()
IDENTITY = "CHR BP SNP A1 A2 N".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def execute(args, directory, name):
    result = subprocess.run([str(x) for x in args], cwd=directory, stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    if result.returncode:
        tail = result.stdout[-2000:].decode("utf-8", "replace")
        raise RuntimeError(f"{name} exited with {result.returncode}\n{tail}")


def stage_real(source, directory):
    """Make the command-line input names relative, short and independent of the checkout."""
    info = {}
    for study in STUDIES:
        file = source / (study + ".tsv")
        local = directory / file.name
        shutil.copyfile(file, local)
        sha = digest(local)
        require(sha == digest(file), f"{study} changed during copy")
        with local.open("rt", encoding="utf-8") as stream:
            header = stream.readline().rstrip("\r\n").split("\t")
            require(header == SOURCE_HEADER, f"Unexpected {study} study fields")
            count = sum(1 for _ in stream)
            require(count > 0, f"Empty {study} study")
        info[file.name] = dict(rows=count, sha256=sha)
    return info


# Columns are BP, ID, A1, A2, effect on the beta/log scale, SE and a separate OR.
# Two different IDs share position 100. 'move' deliberately changes position.
LEFT = """\
100 flip G T .20 .20 1.35
100 same T C .40 .30 1.50
101 miss C A NA .20 NA
102 single A C .20 .40 1.90
103 wrong G C .40 .10 1.10
104 twice G A .40 .10 1.30
104 twice G A .20 .40 1.80
105 retry G C NA .20 NA
105 retry G C .10 .20 1.20
106 repair G C .30 .20 1.10
107 neg C T 1.0 -1.0 1.50
108 move A G -.10 .10 1.40
"""
RIGHT = """\
100 flip T G .20 .10 1.30
100 same T C .40 .30 1.50
101 miss A C .30 .40 1.30
103 wrong A G .40 .10 1.70
104 twice A G -.20 .10 .70
105 retry G C .10 .20 1.20
106 repair T G .40 .10 1.10
106 repair G C .30 .10 1.10
107 neg C T 1.0 1.0 1.00
109 move G A .20 .10 1.20
"""


def controls(directory, effect):
    """Use one plain and one compressed input in each directed comparison."""
    names = ("left.tsv", "right.tsv.gz")
    field = "OR" if effect == "or" else "BETA"
    for name, block in zip(names, (LEFT, RIGHT)):
        lines = [f"CHR\tBP\tSNP\tA1\tA2\t{field}\tSE"]
        for row in block.splitlines():
            bp, snp, a1, a2, beta, se, odds = row.split()
            value = odds if effect == "or" else beta
            lines.append("\t".join(("1", bp, snp, a1, a2, value, se)))
        payload = ("\n".join(lines) + "\n").encode("ascii")
        (directory / name).write_bytes(gzip.compress(payload, mtime=0) if name.endswith(".gz") else payload)
    return names


def original(exe, directory, names, effect, real, banner):
    args = [exe, "--meta-analysis", *names, "+"]
    if effect != "or":
        args.append(effect)
    args.append("study")
    if real:
        for field, name in ALIASES.items():
            args.extend((f"--meta-analysis-{field}-field", name))
    else:
        args.extend(("report-all", "--meta-analysis-report-dups"))
    args.extend(("--memory", "256", "--threads", "1", "--out", "reference"))
    execute(args, directory, banner)
    with (directory / "reference.log").open("rt", encoding="utf-8", errors="replace") as stream:
        require(stream.readline().strip() == banner, "PLINK executable banner mismatch")


def native(java, jar, directory, names, effect, real, profile):
    manifest = directory / "studies.tsv"
    with manifest.open("wt", encoding="utf-8", newline="") as stream:
        stream.write("study\tfile\n")
        for label, name in zip(STUDIES, names):
            path = directory / name
            require(not any(c in str(path) for c in "\t\r\n"), "Unsupported manifest path")
            stream.write(f"{label}\t{path}\n")
    args = [java, "-jar", jar, "plink-meta", "--manifest", manifest, "--profile", profile,
            "--layout", "p072" if real else "plink", "--effect", effect, "--study", "true"]
    if not real:
        args.extend(("--report-all", "true", "--chunk-rows", "1"))
    args.extend(("--out", "native", "--no-config", "--no-log"))
    execute(args, directory, "Java plink-meta " + profile)


def compare_issues(directory):
    """PLINK reports input filename, ID, reason. Java additionally records input line and coordinates."""
    labels = dict(zip(("left.tsv", "right.tsv.gz"), STUDIES))
    labels.update({study + ".tsv": study for study in STUDIES})
    reference = Counter()
    prob = directory / "reference.prob"
    if prob.exists():
        with prob.open(encoding="utf-8") as stream:
            for line in stream:
                filename, snp, reason = line.split()
                require(filename in labels, "Unexpected PLINK problem file name")
                reference[labels[filename], snp, reason] += 1
    observed = Counter()
    conflicts = 0
    with (directory / "native" / "issues.tsv").open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == "study line SNP CHR BP reason".split(), "Invalid issues header")
        for row in reader:
            require(row["study"] in STUDIES and int(row["line"]) >= 2, "Invalid study or input line")
            if row["reason"] == "POSITION_CONFLICT":
                conflicts += 1
            else:
                observed[row["study"], row["SNP"], row["reason"]] += 1
    require(reference == observed,
            f"PLINK issue counts differ, missing {(reference - observed).most_common(2)}, "
            f"unexpected {(observed - reference).most_common(2)}")
    return dict(exclusions=dict(sorted(Counter(reason for _, _, reason in reference.elements()).items())),
                position_conflicts=conflicts)


def allowance(column, ref, value):
    """Allow half a unit of the last printed place, plus a small floating-point margin."""
    if column in ("P", "P(R)"):
        # PLINK uses four significant figures and suppresses trailing zeroes.
        # Use the finer spacing at a power-of-ten boundary reached by rounding.
        if not ref or not value:
            return 0.0
        exponent = math.floor(math.log10(min(abs(ref), abs(value))))
        return 0.500001 * 10.0 ** (exponent - 3)
    return (0.005 if column == "I" else 0.00005) + 1e-11


def check_controls(rows, profile, effect):
    """Check that the reference run really exercised each distinguishing case."""
    latest = profile == "1.9.2"
    by_id = {r[2]: r for r in rows.values()}
    require(set(by_id) == {"flip", "same", "miss", "single", "wrong", "twice", "retry", "repair", "neg", "move"},
            "Missing directed control ID")
    require(len(rows) == (11 if latest else 10), "Unexpected variant count for positional mismatch")
    require(by_id["move"][5] == ("1" if latest else "2"), "Unexpected treatment of shifted position")
    for snp in ("retry", "repair"):
        require(by_id[snp][5] == ("2" if latest else "1"), f"Unexpected retry policy for {snp}")
    for snp in ("miss", "single", "wrong", "neg"):
        require(by_id[snp][5] == "1" and by_id[snp][10:12] == ["NA", "NA"], "Bad singleton")
    require(float(by_id["same"][11]) == 0, "Identical effects should have zero I-squared")
    switched = {"qt": -0.2, "logscale": math.exp(-0.2), "or": 1 / 1.30}[effect]
    require(abs(float(by_id["flip"][13]) - switched) <= 0.000050001, "Unexpected allele flip")


def compare_tables(directory, profile, effect, real):
    estimate = "BETA" if effect == "qt" else "OR"
    fields = ["P", "P(R)", estimate, estimate + "(R)", "Q", "I", "F0", "F1"]
    header = IDENTITY + fields
    ref_file = directory / "reference.meta"
    java_file = directory / "native" / "meta.tsv"
    expected = {}
    counts = Counter()
    with ref_file.open(encoding="utf-8") as stream:
        require(stream.readline().split() == header, "Unexpected PLINK result header")
        for line in stream:
            row = line.split()
            require(len(row) == len(header), "Unexpected PLINK row width")
            key = tuple(row[:3])
            require(key not in expected, f"Duplicate PLINK result {key}")
            expected[key] = row
            counts[row[5]] += 1
    require(expected and counts["2"] > 0, "No shared variants were tested")
    if not real:
        check_controls(expected, profile, effect)
    metrics = {f: dict(compared=0, missing=0, max_abs_error=0.0) for f in fields}
    with java_file.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        columns = next(reader, [])
        require(columns[:len(header)] == header and len(set(columns)) == len(columns), "Unexpected native header")
        for row in reader:
            require(len(row) == len(columns), "Unexpected native row width")
            key = tuple(row[:3])
            ref = expected.pop(key, None)
            require(ref is not None, f"Unmatched or repeated native result {key}")
            require(row[:6] == ref[:6], f"Identity, orientation or study count differs at {key}")
            for j, name in enumerate(fields, 6):
                values = metrics[name]
                if ref[j] == "NA" or row[j] == "NA":
                    require(ref[j] == row[j], f"{name} missingness differs at {key}")
                    values["missing"] += 1
                    continue
                printed, value = float(ref[j]), float(row[j])
                if not (math.isfinite(printed) and math.isfinite(value)):
                    raise ValueError(f"Nonfinite {name} at {key}")
                delta = abs(printed - value)
                limit = allowance(name, printed, value)
                if delta > limit:
                    raise ValueError(f"{profile} {effect} {key} {name}: Java {value}, "
                                     f"PLINK {printed}, allowance {limit}")
                values["max_abs_error"] = max(values["max_abs_error"], delta)
                values["compared"] += 1
    if expected:
        raise ValueError(f"{len(expected)} PLINK rows missing, first key {next(iter(expected))}")
    return dict(rows=sum(counts.values()), studies_per_row=dict(sorted(counts.items())), columns=metrics,
                plink_meta_sha256=digest(ref_file), native_meta_sha256=digest(java_file),
                issues=compare_issues(directory))


def verify(opts):
    out = opts.out.resolve()
    jar = opts.jar.resolve(strict=True)
    java = opts.java.resolve(strict=True)
    script = Path(__file__).resolve()
    executables = {}
    for flag, profile, _, sha in BUILDS:
        exe = getattr(opts, flag).resolve(strict=True)
        require(digest(exe) == sha, f"Wrong Windows executable for PLINK {profile}")
        executables[profile] = exe
    report = dict(script_sha256=digest(script), jar_sha256=digest(jar), profiles={},
                  scope="BBJ and EUR regional summary statistics using P072 aliases, plus separate directed controls",
                  comparison="Match CHR, BP, SNP and require exact A1, A2, N and missingness. "
                             "P and P(R) use 4 significant figures, I uses 2 decimals, other fields use 4 decimals.")
    out.mkdir(parents=True, exist_ok=False)
    for _, profile, date, sha in BUILDS:
        exe = executables[profile]
        banner = f"PLINK v{profile} 64-bit ({date})"
        result = dict(version=banner, executable_sha256=sha, controls={})
        for real, effect in ((True, "qt"), (False, "qt"), (False, "or"), (False, "logscale")):
            label = "regional" if real else "control"
            print(f"{profile} {label} {effect}", flush=True)
            with TemporaryDirectory(dir=out, prefix="check-") as tmp:
                directory = Path(tmp)
                if real:
                    sources = stage_real(opts.data, directory)
                    require(report.setdefault("source_files", sources) == sources,
                            "Input changed across PLINK versions")
                    names = tuple(sources)
                else:
                    names = controls(directory, effect)
                original(exe, directory, names, effect, real, banner)
                native(java, jar, directory, names, effect, real, profile)
                scores = compare_tables(directory, profile, effect, real)
                if real:
                    result["regional"] = scores
                    for name, info in sources.items():
                        require(digest(directory / name) == info["sha256"], f"Changed staged input {name}")
                else:
                    result["controls"][effect] = scores
        require(digest(exe) == sha, f"PLINK {profile} changed during comparison")
        report["profiles"][profile] = result
    require(report["jar_sha256"] == digest(jar) and report["script_sha256"] == digest(script),
            "JAR or comparison script changed while running")
    for name, info in report["source_files"].items():
        require(digest(opts.data / name) == info["sha256"], f"Input {name} changed during comparison")
    report["status"] = "PASS"
    with (out / "comparison.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "old", "sep", "dec", "data", "out"):
        parser.add_argument("--" + option, required=True, type=Path)
    verify(parser.parse_args())
