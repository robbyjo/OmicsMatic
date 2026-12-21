# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit R050 and compare the packaged CLI with identical resamples in R."""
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
    assert digest(refs / "qcr.analysis.ajhg.r") == "4a92ce4bef8c343255bbcb744a26e8e6bc3b1292ab89970a824cc8642c8f9388"
    published = study.prepare(refs, root)
    assert published["rows"] == 25
    demo = root / "oracle"
    demo.mkdir()
    subprocess.run([args.rscript, "--vanilla", oracle, refs, demo], check=True)
    wrapper = (demo / "wrapper.txt").read_text().strip()
    assert "subscript out of bounds" in wrapper
    exits, hashes, maxima, counts = {}, {}, {}, {}

    def invoke(name, *options, code=0):
        dest = root / name
        cmd = [args.java, "-jar", jar, "score-trend", *options, "--out", dest, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, capture_output=True, timeout=900)
        exits[name] = proc.returncode
        assert code == proc.returncode, (name, proc.stderr[-1200:])
        assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code
        files = sorted(dest.glob("*.tsv"))
        if code:
            marker = "SKIP3" if code == 3 else "FAIL2"
            assert marker in (dest / "WARNINGS.md").read_text(encoding="utf-8")
            assert marker.encode() in proc.stderr and not files
        else:
            hashes[name] = {p.name: digest(p) for p in files}
        return dest

    def check(key, actual, expected):
        a, b = float(actual), float(expected)
        error = abs(a-b)
        if key in ("p","qm_p") and b:
            error /= abs(b)
            key += "_relative"
        assert math.isfinite(error) and error < 1e-7, (key, a, b, error)
        maxima[key] = max(maxima.get(key, 0), error)

    def check_matrix(dest, name, expected, labels):
        actual = rows(dest / name)
        assert [r["tau"] for r in actual] == labels
        for row, truth in zip(actual, rows(demo / expected), strict=True):
            assert list(row)[1:] == labels
            for label, value in zip(labels, truth.values(), strict=True):
                check(name, row[label], value)

    opts = ["r050","--input",demo / "input.tsv","--draws",demo / "draws.tsv"]
    for mode in ("paper","zenodo"):
        dest = invoke(mode,*opts,"--scaling",mode)
        assert mode in (dest / "WARNINGS.md").read_text(encoding="utf-8")
        effects = rows(dest / "effects.tsv")
        labels = [r["tau"] for r in effects]
        assert labels[0] == "OLS" and [float(x) for x in labels[1:]] == [i/20 for i in range(1,20)]
        check_matrix(dest, "covariance.tsv", mode+"-cov.tsv", labels)
        check_matrix(dest, "ratio-covariance.tsv", mode+"-ratio-cov.tsv", labels[1:])
        for a, b in zip(effects,rows(demo / "slopes.tsv"),strict=True):
            check("slope",a["slope"],b["slope"])
            check("r2",a["r2"],float(b["slope"])**2)
        truth = rows(demo / (mode+"-intervals.tsv"))
        for a, b, c in zip(effects[1:],rows(demo / "ratios.tsv"),truth,strict=True):
            check("ratio",a["ratio"],b["ratio"])
            for k in ("lower","upper"):
                check(k,a[k],c[k])
        for name in ("trends.tsv","comparison.tsv"):
            for a,b in zip(rows(dest / name),rows(demo / name),strict=True):
                for k,v in b.items():
                    check(k,a[k],v)
        total = {}
        bands = rows(dest / "bands.tsv")
        assert len(bands) == 95
        for a in bands:
            k = float(a["lambda"])
            r = truth[labels.index(a["tau"])-1]
            decision = "below" if float(r["upper"]) < 1/k else "above" if float(r["lower"]) > k else "overlap"
            assert a["decision"] == decision
            total[str(k)] = total.get(str(k),0) + int(decision != "overlap")
        counts[mode] = total

    assert counts["paper"]["1.2"] == 9 and counts["zenodo"]["1.2"] == 7
    gls = ["gls","--input",root / "paper/effects.tsv","--covariance"]
    invoke("replay",*gls,root / "paper/covariance.tsv")
    assert hashes["replay"] == {k:hashes["paper"][k] for k in ("trends.tsv","comparison.tsv")}
    # Cover the full 1,000-replicate JIT path as well as the shorter reference fits.
    # At m=n both calculation modes must agree on every table.
    full = ["r050","--input",demo / "input.tsv"]
    invoke("full",*full)
    invoke("full-archive",*full,"--scaling","zenodo")
    assert len(hashes["full"]) == 6 and hashes["full"] == hashes["full-archive"]
    invoke("absent","fit","--input",root / "absent.tsv",code=3)
    invoke("missing",*gls,root / "missing.tsv",code=3)
    invoke("mismatch",*gls,root / "paper/ratio-covariance.tsv",code=2)
    invoke("invalid",*opts,"--m","127",code=2)
    invoke("wrong",*opts,"--scaling","unscaled",code=2)
    result = dict(status="PASS",jar_sha256=digest(jar),oracle_sha256=digest(oracle),
                  published=published,published_sha256=digest(root / "published.tsv"),
                  wrapper_error=wrapper,exit_codes=exits,table_hashes=hashes,counts=counts,
                  n=512,m=256,replicates=120,max_error=maxima)
    (root / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(maxima))
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
