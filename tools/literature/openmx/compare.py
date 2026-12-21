# SPDX-License-Identifier: GPL-3.0-or-later
"""Reproduce the OpenMx examples, public R049 extraction and independent fit checks."""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys
import study


def digest(p):
    with p.open("rb") as f:
        return sha256(f.read()).hexdigest()


def rows(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    if not __debug__:
        sys.exit("Run without -O to enable validation")
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "jar", "out"):
        ap.add_argument("--" + name, type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--rscript", default="Rscript")
    args = ap.parse_args()
    refs, jar, root = args.refs.resolve(), args.jar.resolve(), args.out.resolve()
    root.mkdir(parents=True)
    oracle = Path(__file__).resolve().with_name("oracle.R")
    for name, h in {
        "OpenMx_2.22.10.tar.gz": "09602133cd824f880018c0d70106075464c7d0ada9388d5bf8aaf71c81fc4dc4",
        "OpenMx_2.23.3.tar.gz": "d5805423a2211ce218f5488a8d0234d0318d98614db0903b286608324cfc46bd",
    }.items():
        assert digest(refs / name) == h, name
    published = study.prepare(refs, root)
    assert published["rows"] == 159
    demo = root / "oracle"
    demo.mkdir()
    subprocess.run([args.rscript, "--vanilla", oracle, refs, demo], check=True)
    definition = root / "traits.tsv"
    definition.write_text("trait\toperation\tinputs\ntotal\tsum\tx,y\nratio\tratio\tx,y\n", encoding="utf-8")
    exits, hashes, maxima = {}, {}, {}

    def invoke(name, *options, code=0):
        dest = root / name
        cmd = [args.java, "-jar", jar, "openmx", *options, "--out", dest, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, capture_output=True, timeout=900)
        exits[name] = proc.returncode
        assert code == proc.returncode, (name, proc.stderr[-1200:])
        assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code
        files = [dest / f for f in ("estimates.tsv", "coefficients.tsv")]
        assert not any(p.is_dir() for p in dest.iterdir())
        if code:
            marker = "SKIP3" if code == 3 else "FAIL2"
            assert marker in (dest / "WARNINGS.md").read_text(encoding="utf-8")
            assert marker.encode() in proc.stderr and not any(p.exists() for p in files)
            return
        hashes[name] = [digest(p) for p in files]
        return tuple(map(rows, files))

    def compare(group, a, b, fields, tolerance):
        for key in fields:
            delta = abs(float(a[key]) - float(b[key]))
            assert math.isfinite(delta) and delta <= tolerance, (group, key, delta, a, b)
            maxima[group] = max(maxima.get(group, 0), delta)

    config = ["ace", "--input", demo / "twins.tsv", "--traits", "bmi", "--missing", "fiml",
              "--models", "ACE,AE,CE,E"]
    ext = ["--engine", "openmx", "--rscript", args.rscript]
    observed = invoke("twins", *config)
    assert len(observed[0]) == len(observed[1]) == 4
    for r in observed[0]:
        assert [int(r[k]) for k in ("complete_mz", "complete_dz", "singletons", "omitted_pairs")] == [534,328,53,5]
    demo_rows = rows(demo / "demo.tsv")
    assert len(demo_rows) == 4
    for truth in demo_rows:
        r = next(x for x in observed[0] if x["model"] == truth["model"])
        r["intercept"] = next(x["estimate"] for x in observed[1] if x["model"] == truth["model"])
        compare("archive_examples", r, truth, ("A","C","E","intercept","minus2ll"), 0.00001)
    invoke("absent", "ace", "--input", root / "no.tsv", "--traits", "bmi", code=3)
    invoke("runtime", *config, "--engine", "openmx", "--rscript", root / "no-Rscript", code=3)
    invoke("invalid", *config, "--transform", "rank", "--offset", "1", code=2)
    invoke("wrong", *config, "--covariates", "bmi", code=2)

    def check(left, right):
        for k, (a, b) in enumerate(zip(left, right, strict=True)):
            for x, y in zip(a, b, strict=True):
                assert all(x[field] == y[field] for field in ("trait","model","adjustment"))
                if k == 0:
                    assert all(x[f] == y[f] for f in ("complete_mz","complete_dz","singletons","omitted_pairs"))
                    compare("variances_and_fractions", x, y, ("A","C","E","h2","c2","e2","r_mz","r_dz"), 0.00005)
                    compare("likelihood_and_aic", x, y, ("minus2ll","aic"), 0.00001)
                else:
                    assert x["term"] == y["term"]
                    compare("coefficients", x, y, ("estimate",), 0.0002)

    check(observed, invoke("twins-mx", *config, *ext))
    for tissue, n, fits in [("adipose", 243, 12), ("serum", 195, 3)]:
        opts = ["r049", "--tissue", tissue, "--traits", "x,total,ratio", "--input"]
        native = invoke(tissue, *opts, demo / (tissue + ".tsv"), "--derived", definition)
        assert len(native[0]) == fits
        for x in native[0]:
            assert int(x["ranked_observations"]) == 2*n
            assert int(x["complete_mz"]) + int(x["complete_dz"]) == n
            expected = published["covariates"][x["adjustment"]].split(",")
            assert [b["term"] for b in native[1] if b["trait"] == x["trait"]
                    and b["adjustment"] == x["adjustment"]] == ["(Intercept)", *expected]
        external = invoke(tissue + "-mx", *opts, demo / (tissue + "-rank.tsv"), "--transform", "raw", *ext)
        check(native, external)
    result = dict(status="PASS", jar_sha256=digest(jar), oracle_sha256=digest(oracle),
                  published=published, published_sha256=digest(root / "published.tsv"),
                  demo=demo_rows, exit_codes=exits, table_hashes=hashes,
                  paired_fits=19, max_absolute_error=maxima)
    (root / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(maxima))


if __name__ == "__main__":
    main()
