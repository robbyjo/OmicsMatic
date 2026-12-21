"""Compare paired Java PSIS and R loo results on identical R051 draws."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def verify(java, oracle, height):
    maxima = {}

    def check(key, a, b):
        a, b = float(a), float(b)
        if a == b:
            delta = 0
        elif not math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-8):
            raise ValueError(f"{key} differs ({a} vs {b})")
        else:
            delta = abs(a-b)
        maxima[key] = max(delta, maxima.get(key, 0))

    comparison = list(rows(java / "comparison.tsv"))
    references = {s["prior"]: s for s in rows(oracle / "summary.tsv")}
    if set(references) != {"1", "2", "3"} or len(comparison) != 3:
        raise ValueError("Expected three variance priors")
    for j, r in zip(comparison, rows(oracle / "comparison.tsv"), strict=True):
        if j["model"] != r["prior"]:
            raise ValueError("Different prior ranking")
        check("elpd_diff", j["elpd_diff"], r["elpd_diff"])
        check("se_elpd_diff", j["se_elpd_diff"], r["se_diff"])
        for key, value in references[j["model"]].items():
            if key != "prior":
                check(key, j[key], value)
    n = 0
    for j, r in zip(rows(java / "pointwise.tsv"), rows(oracle / "pointwise.tsv"), strict=True):
        if (j["model"], j["id"]) != (r["prior"], r["id"]):
            raise ValueError("Unpaired prior and variant")
        for key in ("elpd_loo", "p_loo", "looic", "pareto_k", "n_eff", "mcse", "r_eff", "tail_length"):
            other = {"mcse": "mcse_elpd_loo", "tail_length": "tail_len"}.get(key, key)
            check("point_"+key, j[key], r[other])
        n += 1

    # Independently evaluate the bivariate normal density at the posterior means.
    pars = {(s["prior"], s["parameter"]): float(s["mean"]) for s in rows(java / "parameters.tsv")}
    sites = {s["id"]: s for s in rows(height)}
    if n != 3*len(sites):
        raise ValueError("Incomplete pointwise results")
    seen = set()
    for j in rows(java / "classification.tsv"):
        p, key = j["prior"], j["id"]
        seen.add((p, key))
        s = sites[key]
        v = pars[p, "sigma2"]
        x, y = float(s["female_beta"]), float(s["male_beta"])
        a, b = float(s["female_se"])**2, float(s["male_se"])**2
        terms = []
        for i, (u, w) in enumerate(((0, 0), (math.sqrt(2), 1), (1, 1), (1, math.sqrt(2)))):
            det = a*b + v*(a*w*w + b*u*u)
            q = (b*x*x + a*y*y + v*(w*x-u*y)**2)/det
            terms.append(math.log(pars[p, f"pi{i}"]) - (math.log(det)+q)/2)
        z = [math.exp(t-max(terms)) for t in terms]
        names = ["null", "female_biased", "equal", "male_biased"]
        for k, value in zip(names, z, strict=True):
            check("probability", j[k], value/sum(z))
        label = names[z.index(max(z))].replace("_", "-") if max(z)/sum(z) > .8 else "uncategorized"
        if j["class"] != label:
            raise ValueError(f"Classification differs for {key}")
    if len(seen) != n:
        raise ValueError("Incomplete classification results")
    return {"status": "PASS", "pointwise": n, "max_absolute_error": maxima,
            "ranking": [r["model"] for r in comparison],
            "output_sha256": {s.name: sha(s) for s in sorted(java.glob("*.tsv"))},
            "oracle_tables": {s.name: sha(s) for s in sorted(oracle.glob("*.tsv"))}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "input", "draws", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    args.out.mkdir()
    oracle = Path(__file__).resolve().with_name("oracle.R")
    sources = {"jar": args.jar, "draws": args.draws, "input": args.input, "oracle": oracle}
    original = {k: sha(v) for k, v in sources.items()}
    j, r = args.out / "java", args.out / "r"
    subprocess.run([args.java, "-jar", args.jar, "loo", "r051", "--input", args.input,
                    "--draws", args.draws, "--out", j, "--no-config", "--no-log"], check=True)
    subprocess.run([args.rscript, "--vanilla", oracle, args.input, args.draws, r], check=True)
    result = verify(j, r, args.input)
    if original != {k: sha(v) for k, v in sources.items()}:
        raise ValueError("An input changed during verification")
    result["inputs_sha256"] = original
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
