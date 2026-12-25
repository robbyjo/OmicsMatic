#!/usr/bin/env python3
"""Check native R024 calibration against the pinned estimation job and a separate R lm fit."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
from contextlib import closing
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys

UPSTREAM = "13e7188a65a82dbe09de28bd9d58cab3656fdd63585d337706bbce0b375352a9"
GENES = ("A.1", "B.2", "C.3", "NoModel.4")
EXTRA = (("C.3", "C", 2, 0.125, 0.01, 0.02),
         ("Other.5", "D", 1, 0.5, None, None),
         ("B.2", "B", 1, 0.0625, 0.05, 0.1),
         ("A.1", "A", 1, 0.25, 0.005, None))
WEIGHTS = (("rs1", "v1", "C.3", -0.25, "A", "C"),
           ("rs2", "v2", "Other.5", 0.125, "T", "C"),
           ("rs3", "v3", "B.2", -0.125, "G", "A"),
           ("rs4", "v4", "A.1", 0.25, "T", "G"),
           ("rs4", "v4", "C.3", 0.375, "T", "G"))
INDEXES = {"metab_model_summary": ("extra", ("gene",)),
           "weights_snpid": ("weights", ("varID",)),
           "weights_metabolite": ("weights", ("gene",)),
           "weights_snpid_metab": ("weights", ("varID", "gene"))}
ATOL, RTOL = 1e-14, 1e-12


class Unavailable(Exception):
    """A required external runtime or reference input is missing."""


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def create_inputs(folder):
    with closing(sqlite3.connect(folder / "source.db")) as db, db:
        db.execute('CREATE TABLE extra (gene TEXT, genename TEXT, "n.snps.in.model" INTEGER, '
                   '"pred.perf.R2" REAL, "pred.perf.pval" REAL, "pred.perf.qval" REAL)')
        db.execute('CREATE TABLE weights (rsid TEXT, varID TEXT, gene TEXT, weight REAL, '
                   'ref_allele TEXT, eff_allele TEXT)')
        db.executemany("INSERT INTO extra VALUES (?,?,?,?,?,?)", EXTRA)
        db.executemany("INSERT INTO weights VALUES (?,?,?,?,?,?)", WEIGHTS)

    def squared_z(path, means, cell):
        # Each column cycles over all 1,000 scaled values with the specified mean.
        with path.open("x", encoding="ascii", newline="\n") as f:
            f.write("\t".join(GENES) + "\n")
            for r in range(1000):
                values = (mean * (2 * ((73 * r + 11 * j + 19 * cell) % 1000) + 1) / 1000
                          for j, mean in enumerate(means))
                f.write("\t".join(f"{v:.12f}" for v in values) + "\n")

    # B clamps to zero. C has a mean below 1 but its uncertainty lifts phi above 0.
    squared_z(folder / "job.tsv", (5, 0.4, 0.99, 2), 0)
    inputs = folder / "inputs"
    inputs.mkdir()
    with (inputs / "settings.tsv").open("x", encoding="ascii", newline="\n") as f:
        f.write("sample_size\th2\tpath\n")
        for i, n in enumerate((2000, 6000, 10000, 14000, 16000, 18000, 20000)):
            for j, h2 in enumerate((0, 0.25, 0.5, 0.75, 1)):
                cell = 5 * i + j
                name = f"cell-{cell:02d}.tsv"
                f.write(f"{n}\t{h2}\t{name}\n")
                x = n * h2
                noise = ((7 * cell + i * j) % 13 - 6) / 100
                squared_z(inputs / name, (1 + x / 10000 + noise, 2 - x / 20000 - noise,
                                          1.1 + x / 40000 + noise**2, 1 + x / 50000 - noise), cell)


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def database(path):
    require(all(not Path(str(path) + s).exists() for s in ("-wal", "-journal", "-shm")),
            f"Unexpected SQLite sidecar for {path}")
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "Invalid model")
        indexes = {}
        for table in ("weights", "extra"):
            for _, key, unique, _, partial in db.execute(f"PRAGMA index_list({table})"):
                require(key in INDEXES and not unique and not partial, f"Unexpected index {key}")
                indexes[key] = (table, tuple(r[2] for r in db.execute(f"PRAGMA index_info({key})")))
        require(indexes == INDEXES, f"Index definitions differ in {path}")
        weights = db.execute("SELECT * FROM weights ORDER BY rowid").fetchall()
        require(tuple(weights) == WEIGHTS, f"Coefficients changed in {path}")
        extra = db.execute("SELECT * FROM extra ORDER BY gene").fetchall()
        require([r[:-1] for r in extra] == sorted(r for r in EXTRA if r[0] in GENES),
                f"Annotation values or gene intersection differ in {path}")
        return dict(db.execute("SELECT gene, phi FROM extra"))


def compare(folder, method, upstream):
    def by_gene(path):
        records = rows(path)
        keyed = {r["gene"]: r for r in records}
        require(len(records) == len(GENES) and set(keyed) == set(GENES), f"Gene mismatch in {path}")
        return keyed

    expected = by_gene(folder / f"{method}-reference.tsv")
    actual = by_gene(folder / method / "phi.tsv")
    model = database(folder / method / "model.db")
    require(set(model) == set(upstream), "Matched genes differ from the authors' job")
    errors = {}

    def check(field, gene, received, reference):
        a, b = float(received), float(reference)
        require(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, abs_tol=ATOL, rel_tol=RTOL),
                f"{method} {gene} {field} differs. Got {a}, expected {b}")
        if field.endswith("phi"):
            require(a >= 0 and (a == 0) == (b == 0), f"{method} {gene} floor differs")
        errors[field] = max(errors.get(field, 0), abs(a - b))

    for gene, reference in expected.items():
        for key, value in reference.items():
            if key != "gene":
                check(key, gene, actual[gene][key], value)
        if gene in model:
            check("model_phi", gene, model[gene], reference["phi"])
            if method == "job":
                check("upstream_phi", gene, model[gene], upstream[gene])
    require(model["B.2"] == 0 < model["C.3"], "Boundary controls unavailable")
    if method == "grid":
        require(float(actual["B.2"]["slope"]) < 0 and float(actual["A.1"]["slope_se"]) > 0,
                "Expected a decreasing control and nonzero slope uncertainty")
    return {"max_absolute_error": errors, "model_phi": model}


def run(args):
    for name in ("java", "rscript"):
        binary = shutil.which(str(getattr(args, name)))
        if not binary:
            raise Unavailable(f"Install {name} or supply its path with --{name}")
        setattr(args, name, Path(binary).resolve())
    if not args.jar.is_file() or not args.upstream.is_file():
        raise Unavailable("Supply the packaged JAR and unmodified local est_phi.R")
    require(sha(args.upstream) == UPSTREAM, "Unexpected est_phi.R. Check the revision in predixcan.md")
    folder = args.out
    folder.mkdir(parents=True)
    create_inputs(folder)
    initial = sha(folder / "source.db")

    def execute(*command):
        status = subprocess.run(command, cwd=folder, stdin=subprocess.DEVNULL, timeout=300)
        if status.returncode == 3:
            raise Unavailable("Restore the prerequisite reported above and retry with a fresh --out")
        status.check_returncode()
        require(sha(folder / "source.db") == initial, "Original database changed")

    reference = Path(__file__).resolve().with_name("reference_phi.R")
    if not reference.is_file():
        raise Unavailable("Restore reference_phi.R beside this verifier")
    execute(args.rscript, "--vanilla", reference)
    execute(args.rscript, "--vanilla", args.upstream, "--sample_size", "100000", "--h2", "0.9",
            "--chi_table", "job.tsv", "--input_db", "source.db", "--output_db", "upstream.db")
    upstream = database(folder / "upstream.db")
    results = {"scope": "R024 simulated squared Z statistics, no cohort data",
               "est_phi_sha256": UPSTREAM,
               "versions": {r["package"]: r["version"] for r in rows(folder / "versions.tsv")},
               "absolute_tolerance": ATOL, "relative_tolerance": RTOL,
               "genes": len(GENES), "matched": len(upstream), "weights": len(WEIGHTS),
               "indexes": len(INDEXES), "replicates_per_setting": 1000}
    for method, options in (("job", ["--sample-size", "100000", "--h2", "0.9", "--chi-table", "job.tsv"]),
                            ("grid", ["--grid-files", "inputs/settings.tsv"])):
        execute(args.java, "-jar", args.jar, "predixcan", "estimate-phi", "--method", method, *options,
                "--model", "source.db", "--out", method)
        results[method] = compare(folder, method, upstream)
    results["job"].update(sample_size=100000, h2=0.9)
    results["grid"]["settings"] = 35
    with (folder / "comparisons.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(results, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS. Job, grid, model rows and indexes agree. See comparisons.json.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for arg in ("--jar", "--upstream", "--out"):
        parser.add_argument(arg, type=lambda p: Path(p).resolve(), required=True)
    try:
        run(parser.parse_args())
    except Unavailable as exc:
        print(f"SKIP3. {exc}", file=sys.stderr)
        sys.exit(3)
    except (KeyError, ValueError, TypeError, OSError, sqlite3.Error, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check the inputs and rerun in a fresh output directory.", file=sys.stderr)
        sys.exit(2)
