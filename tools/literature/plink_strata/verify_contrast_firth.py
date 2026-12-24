#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit Firth and fallback results, retaining deviations from the logistic test tolerances."""
import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import verify as api
import verify_contrasts as vc


def compare_panel(dest, reference, group, model, ids):
    def index(name):
        rows = [x for x in vc.read(dest / name) if x["stratum"] == group]
        data = {x["id"]: x for x in rows}
        assert len(rows) == len(data)
        return data

    rows, missing = index("results.tsv"), index("issues.tsv")
    assert set(rows) | set(missing) == set(ids) and not set(rows) & set(missing)
    assert [r["ID"] for r in reference] == ids
    maxima = dict.fromkeys(("beta", "se", "stat", "p"), 0.0)
    fallback = 0
    differences = []
    for ref in reference:
        marker = ref["ID"]
        if ref["ERRCODE"] != ".":
            assert marker in missing and marker == "fixed" and ref["ERRCODE"] == "CONST_OMITTED_ALLELE"
            assert missing[marker]["reason"] == "CONSTANT_OR_DEPENDENT_GENOTYPE"
            continue
        row = rows[marker]
        assert [row[k] for k in ("chr", "pos", "a1", "a2", "n", "a1_count")] == [
            ref[k] for k in ("#CHROM", "POS", "A1", "REF", "OBS_CT", "A1_CT")]
        fit = model
        if model == "firth-fallback" and ref["FIRTH?"] == "N":
            fit = "logistic"
        assert row["fit"] == fit and ref["TEST"] == "ADD"
        fallback += fit == "firth-fallback"
        target = [math.log(float(ref["OR"])), *[float(ref[k]) for k in ("LOG(OR)_SE", "Z_STAT", "P")]]
        for field, tol, value in zip(maxima, (6e-6, 6e-6, 2e-5, 2e-6), target):
            native = float(row[field])
            error = abs(native - value)
            assert math.isfinite(error)
            maxima[field] = max(maxima[field], error)
            if error > tol:
                differences.append(dict(marker=marker, field=field, native=native, plink2=value,
                                        absolute_error=error, tolerance=tol))
    return dict(group=group, model=model, reported=len(rows), withheld=list(missing), fallback=fallback,
                maxima=maxima, discrepancies=differences)


def audit(tmp, java, plink):
    # Use the same ten PC columns as the logistic example in all models.
    result = []
    for profile in vc.PROFILES:
        folder = tmp / profile
        folder.mkdir()
        cmd, ids, _, members, _, membership, overlap = vc.reference(folder, plink, profile)
        rows = vc.read(folder / "cohort.tsv")
        for model in ("firth-fallback", "firth"):
            args = cmd.copy()
            args[args.index("--model") + 1] = model
            args[args.index("--out") + 1] = "output-" + model
            vc.execute([*java, *args], folder)
            dest = folder / ("output-" + model)
            vc.check_table(dest / "membership.tsv", membership)
            vc.check_table(dest / "overlap.tsv", overlap)
            for group in vc.NAMES:
                cases, controls = members[group]
                selected = []
                for row in rows:
                    key = row["fid"], row["iid"]
                    if key in cases or key in controls:
                        selected.append(dict(row, group=group, phenotype=int(key in cases)))
                original_model = api.MODELS[model]
                try:
                    api.MODELS[model] = api.MODELS["logistic"]
                    original, n = api.upstream(folder, plink, selected, group, "base", model)
                finally:
                    api.MODELS[model] = original_model
                assert n == len(cases) + len(controls)
                report = compare_panel(dest, original, group, model, ids)
                raw, = folder.glob(model + "-" + group + "-base.Y.glm.*")
                report.update(profile=profile, input_cohort=vc.digest(folder / "cohort.tsv"),
                              reference_sha256=vc.digest(raw))
                result.append(report)
    return result


def main():
    if not __debug__:
        raise ValueError("Run without Python optimization to enable all checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for name in ("jar", "plink2", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("Choose a new report file")
    plink = args.plink2.resolve()
    version = vc.check_plink(plink)
    script = Path(__file__).with_name("sparse_firth.R").resolve()
    with tempfile.TemporaryDirectory(prefix="plink-firth-") as temp:
        folder = Path(temp)
        java = str(Path(args.java).resolve()) if Path(args.java).is_file() else args.java
        result = audit(folder, [java, "-jar", args.jar.resolve()], plink)
        audit_r = subprocess.run([args.rscript, "--vanilla", script, folder], check=True,
                                 stdout=subprocess.PIPE, text=True, timeout=120)
        checks = []
        fields = ("stopping_se", "plink_se", "converged_se", "java_se", "stopping_beta",
                  "plink_log_or", "converged_beta", "java_beta")
        for line in audit_r.stdout.splitlines():
            profile, group, stopped, converged, *values = line.split()
            assert len(values) == len(fields)
            checks.append(dict(profile=profile, group=group, stopping_step=int(stopped),
                               converged_step=int(converged), **dict(zip(fields, map(float, values)))))
    assert len(checks) == 6 and len(result) == 12
    discrepancies = [(r, d) for r in result for d in r["discrepancies"]]
    data = dict(plink=version, jar_sha256=vc.digest(args.jar), plink_sha256=vc.digest(plink),
                r_sha256=vc.digest(script), verifier_sha256=vc.digest(Path(__file__)),
                runs=result, reported=sum(r["reported"] for r in result),
                fallback=sum(r["fallback"] for r in result),
                withheld=sum(len(r["withheld"]) for r in result),
                differences=len(discrepancies), sparse_checks=checks)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")
    if discrepancies:
        print(f"WARNING. {len(discrepancies)} fields exceed the original tolerances. "
              "Review discrepancies and sparse_checks in the report before using Firth results.",
              file=sys.stderr)
    for report, diff in discrepancies:
        assert diff["marker"] == "sparse" and diff["field"] == "se", diff
        check, = [s for s in checks if s["group"] == report["group"] and s["profile"] == report["profile"]]
        assert abs(check["java_se"] - diff["native"]) < 1e-12 and check["plink_se"] == diff["plink2"]


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Missing {exc.filename}. Supply Rscript, Python, Java, PLINK 2, the JAR and fixtures.",
              file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, AssertionError, KeyError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc or 'Firth comparison failed'}. Review model output and R diagnostics. "
              "Keep the report for diagnosis and retry with a new output path.", file=sys.stderr)
        sys.exit(2)
