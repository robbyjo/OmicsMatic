"""Compare the packaged Kernel SHAP estimator with original R and independently enumerated marginals."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def comparable(left, right, columns, tolerance):
    if len(left) != len(right) or not left:
        raise ValueError("Incomplete reference or native output")
    stats = {c: {"finite": 0, "both_undefined": 0, "max_abs": 0.0} for c in columns}
    for a, b in zip(left, right):
        if set(a) != set(b) or any(a[k] != b[k] for k in a if k not in columns):
            raise ValueError(f"Row or field identity mismatch {a} {b}")
        for k in columns:
            metric = stats[k]
            if a[k] == b[k] == "NA":
                metric["both_undefined"] += 1
                continue
            v, w = float(a[k]), float(b[k])
            error = abs(v - w)
            if not math.isfinite(error) or error > tolerance:
                raise ValueError(f"Failed numerical comparison {k}: {v} vs {w}")
            metric["finite"] += 1
            metric["max_abs"] = max(metric["max_abs"], error)
    return stats


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(exist_ok=False)
    ref = a.reference.resolve()
    report = {"status": "PASS", "jar_sha256": sha(a.jar), "upstream": rows(ref / "reference.tsv")[0],
              "source_package_sha256": "40bf27daf89d10771e2541853baa56377455141b5187186cf239878f268b359c",
              "native_reference_sha256": sha(Path(__file__).with_name("native_reference.R")), "cases": {}}
    for case in ("exact-probability", "hybrid-probability", "pure-probability","one-iteration",
                 "study-scale-margin", "blackbox-exact", "blackbox-hybrid", "blackbox-draw-replay"):
        source_case = "blackbox-hybrid" if case == "blackbox-draw-replay" else case
        if case.startswith("blackbox"):
            flags = ["--coalitions",ref/"coalitions.tsv","--features",ref/"features.txt"]
            if case == "blackbox-exact":
                flags += ["--method","exact"]
            else:
                flags += ["--method","hybrid","--hybrid-degree","1","--m","12","--max-iter","6","--tol","0"]
                flags += ["--draws",ref/"draws.tsv"] if case.endswith("replay") else ["--seed","43"]
        else:
            flags = ["--model",ref/"model.tsv","--data",ref/"data.tsv","--background",ref/"background.tsv",
                     "--weights",ref/"weights.tsv","--link","identity" if case=="study-scale-margin" else "logit"]
            if case == "exact-probability":
                flags += ["--method","exact"]
            else:
                sampling = case == "pure-probability"
                flags += ["--method","sampling" if sampling else "hybrid","--m","88" if sampling else "22",
                          "--hybrid-degree","0" if sampling else "2","--max-iter","1" if case == "one-iteration" else "8",
                          "--tol","0.005","--seed","225"]
        out = a.out/case
        run = subprocess.run(["java","-jar",a.jar,"kernelshap","explain",*flags,"--out",out],
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if run.returncode:
            raise ValueError(f"{case} returned {run.returncode}: {run.stdout[-400:]}")
        r = report["cases"][case] = {}
        for file, fields in (("shap.tsv",("shap","se")),("predictions.tsv",("prediction","baseline"))):
            rr = rows(ref/source_case/file)
            j = rows(out/file)
            r[file] = {"rows":len(rr),"numeric":comparable(rr,j,fields,2e-10),
                       "original_sha256":sha(ref/source_case/file),"packaged_sha256":sha(out/file)}
        direct, packed = rows(ref/source_case/"diagnostics.tsv"), rows(out/"diagnostics.tsv")
        assert len(direct) == len(packed) and all(
            x["sample"] == y["sample"] and x["iterations"] == y["iterations"]
            and x["converged"].lower() == y["converged"] for x,y in zip(direct,packed)), (direct,packed)
        r["iterations"] = [int(x["iterations"]) for x in direct]
        r["converged"] = [x["converged"] == "TRUE" for x in direct]
        r["warned"] = (out/"WARNINGS.md").is_file()
        assert r["warned"] == (not all(r["converged"]))
        if case == "blackbox-exact":
            ans = {x["feature"]:x for x in rows(ref/"independent-exact.tsv")}
            err = [abs(float(v["shap"])-float(ans[v["feature"]][v["output"]])) for v in rows(out/"shap.tsv")]
            assert max(err) < 1e-12
            r["independent_subset_marginals"] = {"cells":len(err),"max_abs":max(err)}
    report["scope"] = ("The esoph benchmark uses published aggregate French case-control strata and fitted "
                       "binomial coefficients. The independent nonlinear game checks dummy, pair and higher-order "
                       "interactions on both outputs. P191 is qualified by the separate study comparison.")
    (a.out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
