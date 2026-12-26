# SPDX-License-Identifier: GPL-3.0-or-later
"""Check local R047 Sanger report ingestion and the existing metrics command offline."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "docs/literature/catalog-20261220")]
from reference import SOURCES
from verify_seven_bridges_qc import INPUT, OUTPUT, expected, sha, table

MANIFEST = "sample selfsm read_haps coverage_15x proper_pairs min_length nrd".split()
SUMMARY = "samples proceed top_up hold phase2_fail identity_pass identity_fail identity_missing".split()
HAPS = b"SNP_PAIRS ERROR_PAIRS DOUBLE_ERROR_PAIR_COUNT DOUBLE_ERROR_FRACTION PASS_FAIL\n"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def examples(selfsm, haps):
    for key, data in (("selfsm", selfsm), ("haps", haps)):
        check(sha256(data).hexdigest() == SOURCES[key][1], "Restore the pinned public " + key + " example")
    # Only the report pair is from public software tests. Other measurements are controls.
    yield ("UNKNOWN_SM", "0.00093", "26/1032256", "0.95", "0.96", "151", "-"), selfsm, haps, None

    mix = ("0.00999999999999999999", "0.01", "0.01000000000000000001",
           "0.04999999999999999999", "0.05", "0.05000000000000000001")
    counts = (500001, 500000, 499999, 0, None)
    cover = ("0.94999999999999999999", "0.95", "0.95000000000000000001")
    pairing = ("0.95", "0.95000000000000000001")
    identity = ("-", "0.01999999999999999999", "0.02", "0.02000000000000000001")
    number = 0
    for freq, n, coverage, pairs, length in product(mix, counts, cover, pairing, ("100", "101")):
        ratio = f"1000/{n}" if n else "-"
        values = (freq, ratio, coverage, pairs, length)
        phase = expected(*values, "-")[-2]
        for nrd in (identity if phase == "PROCEED" else ("-",)):
            number += 1
            sample = f"S{number:04d}"
            mix_bytes = table(["#SEQ_ID", "RG", "FREEMIX"], [(sample, "ALL", freq)])
            report = None
            if n == 0:
                report = HAPS + b"0 0 0 NaN FAIL\n"
            elif n:
                # The three ratios have the same six-digit display. The upstream flag
                # is deliberately independent of the study's fraction comparison.
                flag = "FAIL" if n == 500001 else "PASS"
                report = HAPS + f"{n} 1001 1000 0.002 {flag}\n".encode("ascii")
            yield (sample, *values, nrd), mix_bytes, report, "0.002" if n else None


def build(directory, public):
    directory.mkdir()
    rows, metrics, decisions, sources = [], [], [], []
    changed = 0
    for line, (values, mix, haps, display) in enumerate(examples(*public), 2):
        sample, freq, ratio, *other = values
        paths = []
        for role, data in (("selfsm", mix), ("read_haps", haps)):
            if data is None:
                paths.append("-")
                continue
            name = f"{sample}.{role}"
            (directory / name).write_bytes(data)
            paths.append(name)
            sources.append([str(line), role, sha256(data).hexdigest()])
        rows.append((sample, *paths, *other))
        metrics.append(list(values))
        decision = expected(freq, ratio, *other)
        decisions.append([sample, *decision])
        if display:
            # A change in contamination status can be masked by another failed gate.
            changed += decision[0] != expected(freq, display, *other[:-1], "-")[0]
    manifest = directory / "manifest.tsv"
    manifest.write_bytes(table(MANIFEST, rows))
    sources.append(["1", "reports", sha(manifest)])
    return manifest, metrics, decisions, sources, changed


def verify(root, command, public):
    manifest, metrics, decisions, sources, changed = build(root / "reports", public)
    phase, identity = (Counter(row[k] for row in decisions) for k in (-2, -1))
    check(set(phase) == {"PROCEED", "TOP_UP", "HOLD", "FAIL"} and
          set(identity) == {"PASS", "FAIL", "MISSING", "NOT_REACHED"} and changed > 0, "Incomplete controls")
    totals = [len(metrics), phase["PROCEED"], phase["TOP_UP"], phase["HOLD"], phase["FAIL"],
              identity["PASS"], identity["FAIL"], identity["MISSING"]]

    def run(target, status, *args):
        result = subprocess.run([*command, *args, "--out", target, "--no-log", "--no-config"],
                                cwd=root, capture_output=True, timeout=180)
        check(result.returncode == 0, target.name + " command failed")
        info = json.loads((target / "analysis-status.json").read_bytes())
        check(info["exit_code"] == 0 and info["status"] == status, target.name + " status mismatch")
        check(read(target / "decisions.tsv") == [OUTPUT, *decisions], target.name + " decision mismatch")
        check(read(target / "summary.tsv") == [SUMMARY, list(map(str, totals))], target.name + " summary mismatch")
        return (target / "WARNINGS.md").read_text(encoding="utf8"), result.stderr

    reports, direct = root / "imported", root / "direct"
    warnings, stderr = run(reports, "completed-with-warnings", "sanger", "--reports", manifest)
    for marker in ("ROUNDING", "UNBOUND SAMPLE", "UPSTREAM FAIL"):
        check(marker in warnings and marker.encode() in stderr, "Missing warning " + marker)
    source_rows = read(reports / "sources.tsv")
    check(source_rows[0] == ["line", "role", "sha256"] and sorted(source_rows[1:]) == sorted(sources),
          "Report digests or manifest line assignments differ")
    for line, role, digest in sources:
        path = manifest if role == "reports" else manifest.parent / f"{metrics[int(line) - 2][0]}.{role}"
        check(sha(path) == digest, "Source changed during import")
    imported = reports / "metrics.tsv"
    check(read(imported) == [INPUT, *metrics], "Report fields or unrounded fractions differ")
    run(direct, "completed", "--input", imported)
    for filename in ("decisions.tsv", "summary.tsv"):
        check(sha(reports / filename) == sha(direct / filename), "Metrics replay differs for " + filename)
    return dict(status="verified", samples=len(metrics), synthetic_rows=len(metrics) - 1,
                public_report_pairs=1, public_digests={k: SOURCES[k][1] for k in ("selfsm", "haps")},
                phase2=phase, identity=identity, intermediate_display_disagreements=changed,
                checked_source_hashes=len(sources), checked_decisions_per_mode=len(decisions),
                checked_warning_markers=3, replay_identical=True, hosted_execution=False,
                outputs={name: sha(reports / name) for name in
                         ("metrics.tsv", "decisions.tsv", "summary.tsv", "sources.tsv")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for name in ("jar", "selfsm", "haps", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Choose a new output JSON path.\n")
    java = shutil.which(args.java)
    if not java or not all(p.is_file() for p in (args.jar, args.selfsm, args.haps)):
        parser.exit(3, "SKIP3. Supply Java, the JAR and both pinned public example files.\n")
    command = [Path(java).resolve(), "-jar", args.jar.resolve(), "seven-bridges-qc"]
    with TemporaryDirectory(prefix="sanger-qc-") as tmp:
        report = verify(Path(tmp), command, (args.selfsm.read_bytes(), args.haps.read_bytes()))
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
