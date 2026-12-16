"""Recheck the two R017 study endpoints against direct fits and the published blocks."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glmnet_study_prepare import SHA, sheet


def require(ok, what):
    if not ok:
        raise ValueError(what)


def rows(p):
    with p.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def keys(data, key):
    out = {key(r): r for r in data}
    require(len(out) == len(data), "Duplicate key in numerical output")
    return out


def deviation(x, y):
    require(x and x.keys() == y.keys(), "Missing or extra coefficient keys")
    delta = [abs(v - y[k]) for k, v in x.items()]
    require(all(map(math.isfinite, delta)), "Nonfinite coefficient")
    return max(delta)


def publication(p):
    require(hashlib.sha256(p.read_bytes()).hexdigest() == SHA, "Use the original R017 Supplementary Table 9")
    by_family = {"binomial": [], "gaussian": []}
    with zipfile.ZipFile(p) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        data = sheet(z, "xl/worksheets/sheet11.xml", strings)
        next(data)
        for term, _, value, _, analysis, treat in data:
            require(treat == "yes", "Unexpected treatment stratum")
            by_family[analysis.split("/")[0]].append((term, float(value)))
    # The printed repetition field cycles independently. Each contiguous
    # column-major block instead has the same ordered list of predictors.
    out = {}
    for family, n in (("binomial", 135), ("gaussian", 189)):
        records = by_family[family]
        terms = [r[0] for r in records[:n]]
        require(len(records) == n * 10 and len(set(terms)) == n and
                [r[0] for r in records] == terms * 10, "Unexpected published block structure")
        out[family] = {(k // n + 1, term): v for k, (term, v) in enumerate(records)}
    return out


def runtime(path):
    info = keys(rows(path / "runtime.tsv"), lambda r: r["key"])
    require(info["glmnet"]["value"] == "4.1-8", "These controls require glmnet 4.1-8")


def assess(base, result, family, published):
    runtime(result)
    reference = base / ("historical-rng-" + family)
    runs = keys(rows(reference / "runs.tsv"), lambda r: int(r["rep"]))
    draws = keys(rows(result / "tuning.tsv"), lambda r: int(r["repeat"]))
    require(set(runs) == set(draws) == set(range(1, 11)), "Expected ten repeats")
    require(all(r["version"] == "4.1.8" for r in runs.values()), "Expected direct glmnet 4.1-8")
    require(all(float(draws[i]["alpha"]) == float(runs[i]["alpha"]) for i in runs), "Selected alpha mismatch")

    def coefficients(p):
        data = keys(rows(p), lambda r: (int(r["repeat"]), r["term"]))
        return {k: float(r["coefficient"]) for k, r in data.items()}

    direct = coefficients(reference / "replicate-coefficients.tsv")
    package = coefficients(result / "repeated-coefficients.tsv")
    summary = keys(rows(result / "stability.tsv"), lambda r: r["term"])
    require(len(summary) == 498 and len(direct) == 4980, "Expected all retained predictors and repeats")
    stable = set()
    for term, r in summary.items():
        hits = sum(direct[i, term] != 0 for i in runs)
        require(int(r["nonzero_repeats"]) == hits and
                (r["selected_every_repeat"] == "TRUE") == (hits == 10), "Stability count mismatch")
        if hits == 10:
            stable.add(term)
    require(stable == {k[1] for k in published}, "Published stable predictor set differs")
    require(all(v * package[k] > 0 for k, v in published.items()), "Published sign mismatch")
    d = deviation(direct, package)
    p = deviation(published, {k: package[k] for k in published})
    require(max(d, p) <= 1e-10, "Coefficient comparison exceeded the prespecified limit")
    return dict(samples=12925, predictors=600, retained=len(summary), repeats=len(runs),
                selected_alphas_equal=True, stable_predictors=len(stable), published_signs_equal=True,
                published_coefficients=len(published), max_abs_vs_published=p,
                direct_coefficients=len(direct), max_abs_vs_author_helper=d)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("base", type=Path, help="R017.xlsx, data/, and historical-rng-* directories")
    parser.add_argument("out", type=Path, help="New private directory")
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--rscript", default="Rscript")
    a = parser.parse_args()
    with a.jar.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == a.sha256, "JAR checksum mismatch")
    published = publication(a.base / "R017.xlsx")
    a.out.mkdir(mode=0o700)

    def run(family):
        result = a.out / family
        cmd = ["java", "-Xmx1g", "-jar", str(a.jar.resolve()), "glmnet", "stability-original",
               "--data", str(a.base / "data" / ("stability-" + family + ".tsv.gz")),
               "--family", family, "--out", str(result), "--seed", "42", "--repeats", "10",
               "--alphas", "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9", "--rscript", a.rscript,
               "--prior-cv-calls", "810" if family == "binomial" else "990", "--no-config", "--no-log"]
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        subprocess.run(cmd, check=True, env=env, stdout=sys.stderr)
        return assess(a.base, result, family, published[family])

    with ThreadPoolExecutor(max_workers=2) as pool:
        results = dict(zip(published, pool.map(run, published)))
    print(json.dumps({"jar_sha256": a.sha256, "workbook_sha256": SHA, "outcomes": results},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        sys.exit(exc.returncode)
