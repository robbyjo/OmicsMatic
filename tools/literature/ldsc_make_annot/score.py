#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native BED annotation through LD scoring on the synthetic binary panel."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[3]
EXAMPLE = ROOT / "examples/ldsc-reference/binary-annotations"
EVIDENCE = ROOT / "docs/literature/ldsc-reference-workflow"
# The similarly named L002 API case uses a different coordinate scale and window.
MEMBER = "controls/examples-validation-1/binary-annotations/linux-result/"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def run(d, name, command):
    log = d / (name + ".log")
    with log.open("xb") as stream:
        try:
            result = subprocess.run([str(x) for x in command], cwd=d, stdin=subprocess.DEVNULL,
                                    stdout=stream, stderr=subprocess.STDOUT, timeout=180, check=False)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise RuntimeError(f"{name} could not finish. Read {log}. {exc}") from exc
    if result.returncode:
        tail = log.read_bytes()[-4096:].decode("utf-8", errors="replace")
        raise RuntimeError(f"{name} exited {result.returncode}. Read {log}.\n{tail}")


def rows(raw):
    return [line.split("\t") for line in raw.decode("utf-8").splitlines()]


def compare(name, actual, expected, keys, tolerance=0):
    """Match ordered headers and keys literally, then compare every numeric field."""
    require(len(actual) == len(expected) > 1, f"{name}: unexpected row count")
    require(actual[0] == expected[0], f"{name}: wrong header or annotation order")
    width = len(expected[0])
    maximum = 0.0
    for i, (a, e) in enumerate(zip(actual[1:], expected[1:]), 2):
        require(len(a) == len(e) == width and a[:keys] == e[:keys],
                f"{name}:{i}: row width, key or order differs")
        for j in range(keys, width):
            error = abs(float(a[j]) - float(e[j]))
            require(math.isfinite(error) and error <= tolerance,
                    f"{name}:{i} {expected[0][j]}: got {a[j]}, expected {e[j]}")
            maximum = max(maximum, error)
    return maximum


def prepare(d, request, table):
    bim = [line.split() for line in (d / "panel.bim").read_text(encoding="utf-8").splitlines()]
    labels = request["annotations"]
    require(table[0] == ["variant", "coordinate", *labels] and len(table) == len(bim) + 1,
            "The annotation panel does not match the example BIM")
    beds = d / "intervals"
    beds.mkdir()
    manifest = ["annotation\tbed\tgene_set\twindow"]
    for j, label in enumerate(labels, 2):
        intervals = []
        for variant, row in zip(bim, table[1:]):
            chromosome, snp, _, bp, _, _ = variant
            require(row[:2] == [snp, "retained-index"] and len(row) == len(table[0]),
                    f"Expected {snp} in selected BIM order")
            value = float(row[j])
            require(value in (0, 1), f"Nonbinary annotation for {snp} in {label}")
            if value:
                intervals.append(f"chr{chromosome}\t{int(bp) - 1}\t{bp}\n")
        filename = label + ".bed"
        (beds / filename).write_bytes("".join(intervals).encode("ascii"))
        manifest.append(f"{label}\tintervals/{filename}\t.\t.")
    (d / "NAME.tsv").write_bytes(("\n".join(manifest) + "\n").encode("ascii"))


def check(java, jar, d):
    """Create a new workspace and return JSON-compatible counts and maximum errors."""
    java, jar, d = Path(java), Path(jar), Path(d)
    require(all(p.is_absolute() for p in (java, jar, d)), "Supply absolute Java, JAR and output paths")
    d.mkdir(parents=True, exist_ok=False)
    archive = EVIDENCE / "checks.zip"
    pin = json.loads((EVIDENCE / "VALIDATION.json").read_bytes())["archive"]
    require(archive.stat().st_size == pin["bytes"]
            and hashlib.sha256(archive.read_bytes()).hexdigest() == pin["sha256"],
            "Restore the qualified LD-score checks.zip before comparing results")
    with zipfile.ZipFile(archive) as z:
        def saved(name):
            return z.read(MEMBER + name)

        request = json.loads((EXAMPLE / "request.json").read_bytes())
        require(request == json.loads(saved("source-request.json")), "Different reference request")
        for suffix in ("bed", "bim", "fam"):
            raw = (EXAMPLE / ("reference." + suffix)).read_bytes()
            expected = saved("source-bed/reference." + suffix)
            require(raw == expected if suffix == "bed" else raw.splitlines() == expected.splitlines(),
                    f"Different source panel .{suffix}")
            (d / ("panel." + suffix)).write_bytes(raw)
        table = rows((EXAMPLE / "reference.tsv").read_bytes())
        require(table == rows(saved("source-reference.tsv")), "Different source annotation panel")
        prepare(d, request, table)
        run(d, "make-annot", [java, "-jar", jar, "ldsc-tools", "make-annot",
             "--bimfile", "panel.bim", "--genome-build", "GRCh37",
             "--annotations", "NAME.tsv", "--coordinate", "retained-index",
             "--out", "prepared"])
        prepared = d / "prepared/reference.tsv"
        annotation_error = compare("reference.tsv", rows(prepared.read_bytes()), table, 2)

        request.update(bed_prefix="panel", reference_table="prepared/reference.tsv",
                       annotation_provenance="Synthetic BED membership reconstructed from the binary example")
        job = d / "request.json"
        job.write_text(json.dumps(request, indent=2) + "\n", encoding="utf-8")
        run(d, "ld-scores", [java, "-cp", jar, "org.jlinalg.cli.LdscReferenceCli", "--request", job])
        out = d / request["out"]
        analysis = json.loads((out / "analysis.json").read_bytes())
        completed = json.loads((out / "COMPLETED.json").read_bytes())
        require(analysis["result_admitted"] is True and completed["status"] == "PASS_NATIVE_REFERENCE_LD_SCORES",
                f"LD scores were not admitted. Read {out / 'WARNINGS.md'}")
        require((out / "source-reference.tsv").read_bytes() == prepared.read_bytes(),
                "The scorer did not capture the generated reference table")

        def actual(name):
            return (out / name).read_bytes()

        for name in ("selected-samples.tsv", "variant-map.tsv", "filter-audit.tsv"):
            require(rows(actual(name)) == rows(saved(name)), f"{name}: scoring population changed")
        scores = rows(actual("scores.tsv"))
        score_error = compare("scores.tsv", scores, rows(saved("scores.tsv")), 1, 1e-12)
        name = "reference.l2.ldscore.gz"
        export_error = compare(name, rows(gzip.decompress(actual(name))),
                               rows(gzip.decompress(saved(name))), 3, 1e-12)
        for name in ("annotation-counts.tsv", "reference-overlap.tsv", "reference-common-overlap.tsv"):
            compare(name, rows(actual(name)), rows(saved(name)), 1)
        totals = {}
        for suffix in ("M", "M_5_50"):
            name = "reference.l2." + suffix
            require(rows(actual(name)) == rows(saved(name)), f"{name}: annotation counts changed")
            totals[suffix] = [int(float(x)) for x in rows(actual(name))[0]]

    k = len(request["annotations"])
    return dict(fixture=MEMBER, archive_sha256=pin["sha256"], input_variants=len(table) - 1,
                retained_variants=analysis["retained_variants"], selected_samples=analysis["selected_samples"],
                annotations=k, membership_fields=k * (len(table) - 1), annotation_max_error=annotation_error,
                score_fields=k * (len(scores) - 1), score_max_error=score_error,
                export_max_error=export_error, overlap_fields=2 * k * k, **totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(check(args.java.resolve(), args.jar.resolve(), args.out.resolve()), indent=2))
