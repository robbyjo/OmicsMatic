#!/usr/bin/env python3
"""Check packaged dupRadar count and logistic calculations against the original R functions."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(cmd, status=0):
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != status:
        raise ValueError(f"{cmd}: expected {status}, got {res.returncode}: {res.stdout[-800:]}")


def compare(x, y):
    if x in {"NA","NaN"} or y in {"NA","NaN"}:
        if x.strip() != y.strip():
            raise ValueError(f"Missing-value mismatch ({x}, {y})")
        return 0.0
    x, y = float(x), float(y)
    if x == y:
        return 0.0
    if not math.isfinite(x) or not math.isfinite(y):
        raise ValueError(f"Nonfinite mismatch: {x}, {y}")
    return abs(x-y) / max(1.0, abs(x), abs(y))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "direct", "historical-lib", "current-lib", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    java = ["java", "-jar", str(args.jar), "dupradar"]
    oracle = Path(__file__).resolve().with_name("native_fit_reference.R")
    result = {"status":"PASS","jar_sha256":sha(args.jar),"fit_reference_sha256":sha(oracle),
              "qualifier_sha256":sha(Path(__file__)), "measured_counts":[], "glm_controls":[]}
    for release, library in (("historical",args.historical_lib),("current",args.current_lib)):
        references = args.out / "fit-references"
        run(["Rscript", "--vanilla", str(oracle), str(library), str(references), release])
        version = (references/(release+"-version.txt")).read_text().strip()
        for strand in range(3):
            name = f"{release}-s{strand}"
            source = args.direct / name
            out = args.out / ("rates-" + name)
            mapped = {r["mode"]:r["mapped"] for r in rows(source/"denominators.tsv")}
            run([*java,"rates","--counts",str(source/"counts.tsv"),"--mapped-multi",mapped["allCountsMulti"],
                 "--mapped-unique",mapped["allCounts"],"--out",str(out)])
            expected, actual = rows(source/"rates.tsv"), rows(out/"rates.tsv")
            assert len(expected) == len(actual) and len(actual) > 0 and len(actual[0]) == 14
            largest = 0.0
            nan_cells = 0
            for e,a in zip(expected,actual):
                assert list(e) == list(a) and e["ID"] == a["ID"]
                for k in e:
                    if k != "ID":
                        largest = max(largest,compare(e[k],a[k]))
                        nan_cells += e[k] in {"NaN","NA"}
            assert largest < 2e-13, (name, largest)
            fit_dir = args.out/("fit-"+name)
            positive = (source/"fit.tsv").exists()
            run([*java,"fit","--rates",str(out/"rates.tsv"),"--out",str(fit_dir)], status=0 if positive else 2)
            status = {"edition":version, "case":name, "genes":len(expected), "compared_numeric_fields":len(actual)*13,
                      "undefined_rate_fields":nan_cells, "max_scaled_rate_error":largest,
                      "counts_sha256":sha(source/"counts.tsv"), "rates_expected_sha256":sha(source/"rates.tsv"),
                      "java_rates_sha256":sha(out/"rates.tsv"), "mapped_denominators":mapped,
                      "original_fit_estimable":positive}
            if positive:
                m, ref = rows(fit_dir/"fit.tsv")[0], rows(source/"fit.tsv")
                assert len(ref) == 2 and m["rank"] == "2"
                error = max(compare(m[k],ref[j][v].strip()) for k,j,v in
                    (("log_intercept",0,"coefficient"),("log_slope",1,"coefficient"),
                     ("intercept",0,"exponentiated"),("slope",1,"exponentiated"),("deviance",0,"deviance")))
                assert error < 1e-10 and int(m["iterations"]) == int(float(ref[0]["iterations"]))
                status["max_scaled_fit_error"] = error
            else:
                assert not (fit_dir/"fit.tsv").exists() and "No estimable genes" in (fit_dir/"WARNINGS.md").read_text()
            result["measured_counts"].append(status)
        for folder in sorted(references.glob(release+"-*")):
            if not folder.is_dir():
                continue
            name = folder.name
            target = args.out/("model-"+name)
            usable = (folder/"status.txt").read_text().strip() == "ESTIMATED"
            run([*java,"fit","--rates",str(folder/"input.tsv"),"--out",str(target)],status=0 if usable else 2)
            data = {"edition":version,"case":name,"source_sha256":sha(folder/"input.tsv"),"fit_estimable":usable}
            if usable:
                e, a = rows(folder/"reference-fit.tsv")[0], rows(target/"fit.tsv")[0]
                for field in ("genes_total","genes_used","iterations","rank"):
                    assert int(float(e[field])) == int(a[field]), (name, field, e[field], a[field])
                assert e["converged"].lower() == a["converged"]
                error = max(compare(e[k],a[k]) for k in ("log_intercept","log_slope","intercept","slope","deviance"))
                ep, ap = rows(folder/"reference-fitted.tsv"), rows(target/"fitted.tsv")
                assert len(ep) == len(ap) == int(a["genes_used"])
                prob_error = 0.0
                for u,v in zip(ep,ap):
                    assert u["ID"] == v["ID"] and int(float(u["input_row"])) == int(v["input_row"])
                    prob_error = max(prob_error, *(compare(u[k],v[k]) for k in ("log10_RPK","dupRate","fitted")))
                # All-zero/all-one data have no finite ML intercept. Independent QR implementations can
                # give different numerical coefficient directions even when fitted means and deviance agree.
                # Preserve that discrepancy and validate the boundary, rather than treating the iterate as an MLE.
                constant_boundary = name.endswith("-duplicates") or name.endswith("-noduplicates")
                if constant_boundary:
                    limit = 1.0 if name.endswith("-duplicates") else 0.0
                    assert all(abs(float(row["fitted"]) - limit) < 1e-9 for row in ap + ep)
                    assert compare(e["deviance"],a["deviance"]) < 1e-12
                    assert "finite maximum-likelihood intercept" in (target/"WARNINGS.md").read_text()
                else:
                    assert error < (1e-6 if a["converged"] == "false" else 1e-9), (name,error)
                assert prob_error < 1e-10, (name,prob_error)
                data.update(raw_boundary_iterate=constant_boundary,genes_used=len(ep),iterations=int(a["iterations"]),rank=int(a["rank"]),
                            converged=a["converged"]=="true",max_scaled_model_error=error,
                            max_abs_or_scaled_fitted_error=prob_error,ordered_fitted_fields=len(ep)*3)
            else:
                assert (target/"WARNINGS.md").is_file() and not (target/"fit.tsv").exists()
            result["glm_controls"].append(data)
    dest = args.out/"NATIVE-COMPARISON.json"
    dest.write_text(json.dumps(result,indent=2)+"\n")
    print(sha(dest),dest)


if __name__ == "__main__":
    main()
