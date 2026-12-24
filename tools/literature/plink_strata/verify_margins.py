#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Simulate the R039 iPSYCH group sizes with explicitly assumed overlap. No patient data."""
import argparse
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from verify import PCS, compare, digest, execute, read, table, upstream
from verify_contrasts import NAMES, check_plink


CONTROLS = 36667
CASES = (9500, 9231, 5451)
N = CONTROLS + CASES[0] + CASES[1]
MARKERS = ["low", "common", "major", "gaps"]


def simulate(work):
    rng = random.Random(12571882)
    people = []
    for i in range(N):
        label = "S" + str(i + 1)
        people.append(dict(fid=label, iid=label, **{name: "%.9f" % (rng.random() - .5) for name in PCS}))
    table(work / "test.fam", ([p["fid"], p["iid"], 0, 0, 0, -9] for p in people))
    table(work / "test.bim", ([1, name, 0, i+1, "C", "A"] for i, name in enumerate(MARKERS)))
    with (work / "test.bed").open("xb") as f:
        f.write(b"\x6c\x1b\x01")
        for j, freq in enumerate((.025, .33, .84, .17)):
            packed = bytearray((N + 3) // 4)
            for i in range(N):
                copies = (rng.random() < freq) + (rng.random() < freq)
                code = 1 if j == 3 and i % 13 == 0 else (3, 2, 0)[copies]
                packed[i // 4] |= code << (2 * (i % 4))
            f.write(packed)

    def cohort():
        yield ["fid", "iid", *NAMES, *PCS]
        for i in reversed(range(N)):
            p = people[i]
            k = i - CONTROLS
            if k < 0:
                roles = (0, 0, 0)
            elif k < CASES[0]:
                roles = (1, ".", 1 if k < CASES[2] else ".")
            else:
                roles = (".", 1, ".")
            yield [p["fid"], p["iid"], *roles, *(p[name] for name in PCS)]

    table(work / "cohort.tsv", cohort())
    return people


def check(work, java, jar, plink):
    people = simulate(work)
    dest = work / "batch"
    execute([java, "-Xmx2g", "-jar", jar, "plink-tools", "--task", "glm", "--engine", "native",
             "--model", "logistic", "--binary-coding", "0/1", "--cohort", "cohort.tsv", "--bfile", "test",
             "--genome-build", "GRCh38", "--contrasts", ",".join(NAMES), "--covariates", ",".join(PCS),
             "--missing", "error", "--out", dest, "--no-config", "--no-log"], work)
    m = read(dest / "membership.tsv")
    pairs = read(dest / "overlap.tsv")
    assert len(m) == len(pairs) == 3
    assert [(r["left"], r["right"], int(r["shared_cases"]), int(r["shared_controls"])) for r in pairs] == [
        ("before11", "after10", 0, CONTROLS), ("before11", "before9", CASES[2], CONTROLS),
        ("after10", "before9", 0, CONTROLS)]
    fits = []
    for j, name in enumerate(NAMES):
        # Build an independent participant list from ranges, without reading the batch table.
        start = CONTROLS + (CASES[0] if j == 1 else 0)
        indices = list(range(CONTROLS)) + list(range(start, start + CASES[j]))
        selected = [dict(people[i], group=name, phenotype=int(i >= CONTROLS)) for i in indices]
        refs, used = upstream(work, plink, selected, name, "base", "logistic")
        assert used == CONTROLS + CASES[j]
        assert m[j] == dict(stratum=name, panel="base", cases=str(CASES[j]), controls=str(CONTROLS),
                            outside=str(N - used), missing="0")
        for row in read(dest / "results.tsv"):
            if row["stratum"] == name:
                called = [i for i in indices if row["id"] != "gaps" or i % 13]
                assert int(row["controls"]) == sum(i < CONTROLS for i in called)
                assert int(row["cases"]) == sum(i >= CONTROLS for i in called)
        fit = compare(dest, refs, name, "base", "logistic", MARKERS)
        assert fit["reported"] == len(MARKERS) and not fit["withheld"]
        fit["raw_sha256"] = digest(work / ("logistic-" + name + "-base.Y.glm.logistic"))
        fits.append(fit)
    return dict(assumption="Synthetic common control roster, disjoint primary case groups and nested before9 cases.",
                scope="R039 reported sample counts only. No study genotypes, phenotypes or effect estimates.",
                participants=N, markers=MARKERS, membership=m, overlap=pairs, fits=fits,
                input_sha256={f: digest(work / f) for f in ["test.bed", "test.bim", "test.fam", "cohort.tsv"]})


def main():
    args = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar", "plink2", "out"):
        args.add_argument("--" + flag, required=True, type=Path)
    args.add_argument("--java", type=Path, default=Path("java"))
    opts = args.parse_args()
    if not __debug__ or opts.out.exists():
        raise ValueError("Run without Python optimization and use a new report path")
    jar, plink = opts.jar.resolve(), opts.plink2.resolve()
    java = opts.java.resolve() if opts.java.is_file() else str(opts.java)
    version = check_plink(plink)
    hashes = (digest(jar), digest(plink))
    with tempfile.TemporaryDirectory(prefix="plink-shared-counts-") as folder:
        report = check(Path(folder), java, jar, plink)
    assert hashes == (digest(jar), digest(plink))
    report.update(jar_sha256=hashes[0], plink_sha256=hashes[1], plink_version=version)
    with opts.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")
    print("Verified", N, "synthetic people and", len(MARKERS)*3, "associations.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore the required file {exc.filename} and retry.", file=sys.stderr)
        sys.exit(3)
    except (AssertionError, OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc or 'Check participant counts, model and variant results'}. Use a new report path.",
              file=sys.stderr)
        sys.exit(2)
