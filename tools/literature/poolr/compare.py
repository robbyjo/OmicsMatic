# SPDX-License-Identifier: GPL-3.0-or-later
"""Rebuild R controls and verify effective tests, study classifications and error behavior."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

from study import prepare


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def verify(opts, tmp):
    oracle = Path(__file__).resolve().with_name("oracle.R")
    jar = opts.jar.resolve(strict=True)
    refs = opts.refs.resolve(strict=True)
    results = {}
    exits = {}
    expected_warnings = {}
    limits = dict(eigenvalues=0., correlations=0., observations=0.)
    study = prepare(refs, tmp)

    def run(key, args, code=0, warning=None):
        dest = tmp / ("result-"+key)
        cmd = [opts.java, "-jar", jar, "poolr", *args, "--out", dest, "--no-log", "--no-config"]
        proc = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True, timeout=150)
        assert proc.returncode == code, (key, proc.stdout, proc.stderr)
        exits[key] = code
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code
        if code:
            warning = "SKIP3" if code == 3 else "FAIL2"
            assert not list(dest.glob("*.tsv"))
        if warning:
            assert warning in proc.stderr and warning in (dest/"WARNINGS.md").read_text(encoding="utf-8")
            expected_warnings[key] = warning
        return dest

    def field(label, actual, expected):
        err = abs(float(actual)-float(expected))
        assert math.isfinite(err) and err <= (0 if label=="observations" else 5e-12), (
            label, actual, expected)
        limits[label] = max(limits[label], err)

    for version in ("1.1-1", "1.2-0"):
        lib = opts.libs.resolve(strict=True) / ("rlib-"+version)
        subprocess.run([opts.rscript, "--vanilla", oracle, lib, version], cwd=tmp, check=True, timeout=120)
        for key in ("grid","identity","indefinite","dimension36","dimension38",
                    "direct","signed","complete","pairwise"):
            tag = version+"-"+key
            cmd = ["meff", "--method", "all", "--release", version]
            if key in ("direct", "signed"):
                cmd.extend(["--eigen", key+".tsv"])
            elif key in ("complete", "pairwise"):
                cmd.extend(["--traits", "traits.tsv", "--missing", key])
            else:
                cmd.extend(["--matrix", key+".tsv"])
            if key.startswith("dimension"):
                cmd.extend(["--gao",".9"])
                if version=="1.2-0":
                    cmd.extend(["--chen","2.25"])
            elif key=="identity":
                cmd.extend(["--gao",".5"])
            dest = run(tag, cmd, warning="negative eigenvalues" if key in ("signed","indefinite")
                       else "Comparing estimators")
            counts = {}
            for r, ref in zip(read(dest/"effective-tests.tsv"), read(tmp/(key+".ref")), strict=True):
                method = ref["method"]
                assert r["method"] == method and float(r["effective_tests"]) == float(ref["count"]), (
                    tag, r, ref)
                if float(ref["count"]) > 0:
                    assert math.isclose(float(r["study_threshold"]),float(ref["threshold"]),rel_tol=1e-14)
                else:
                    assert r["study_threshold"]=="NA"
                counts[method] = int(ref["count"])
            assert len(counts)==(5 if version=="1.2-0" and key not in ("direct","signed") else 4)
            spectrum = read(dest/"spectrum.tsv")
            for r, ref in zip(spectrum,read(tmp/(key+".spectrum")),strict=True):
                field("eigenvalues",r["eigenvalue"],ref["eigenvalue"])
            results[tag] = dict(counts=counts, dimension=len(spectrum))
            if key in ("complete","pairwise"):
                for name, ext in (("observations",".n"),("correlations",".cor")):
                    for r, ref in zip(read(dest/(name+".tsv")),read(tmp/(key+ext)),strict=True):
                        assert list(r)==list(ref) and r["trait"]==ref["trait"]
                        for column in list(r)[1:]:
                            field(name,r[column],ref[column])

    for key in ("discovery","sensitivity","pgs"):
        inp = key+".tsv"
        if key=="pgs":
            cmd = ["threshold","--count","13","--genome","0.05","--suggestive","0.1"]
            tests = dict(genome_wide=.05, suggestive=.1, study_supplied=.05/13)
        else:
            cmd = ["r049"]
            tests = dict(genome_wide=5e-8, suggestive=1e-6, study_reported=5e-8/18, study_printed=2.8e-9)
        dest = run(key, [*cmd,"--hits",inp], warning="supplied" if key=="pgs" else "38-trait")
        data = read(dest/"hits.tsv")
        assert len(data) == study[key]["rows"]
        for r, src in zip(data,read(tmp/inp),strict=True):
            assert all(r[k]==v for k,v in src.items())
            for name, threshold in tests.items():
                assert int(r[name]) == (Decimal(r["p"]) < Decimal(str(threshold)))
            if r["source"]=="T3":
                assert r["study_reported"] == r["marker_a"]
            if key=="pgs":
                assert int(r["study_supplied"]) == (float(r["bonferroni"]) < .05)
        counts = read(dest/"hit-counts.tsv")
        assert [r["flag"] for r in counts]==list(tests)
        for row in counts:
            assert int(row["tested"]) == int(row["rows"]) == len(data)
            assert int(row["significant"]) == sum(int(r[row["flag"]]) for r in data)
        study[key]["classified"] = {r["flag"]:int(r["significant"]) for r in counts}
    assert [study[k]["rows"] for k in ("discovery","sensitivity","pgs")] == [319,60,273]
    assert study["discovery"]["classified"]["study_reported"] == 6
    assert study["sensitivity"]["classified"]["study_reported"] == 16
    assert study["pgs"]["classified"]["study_supplied"] == 6
    run("missing",["meff","--matrix","absent.tsv","--method","nyholt"],3)
    run("invalid",["meff","--matrix","grid.tsv","--release","1.1-1","--method","chen"],2)
    run("incomplete",["meff","--traits","traits.tsv","--method","gao"],2)
    return dict(status="PASS", jar_sha256=sha(jar), oracle_sha256=sha(oracle),
                cases=results, effective_counts=sum(len(x["counts"]) for x in results.values()),
                max_abs_error=limits, study=study, exit_codes=exits, checked_diagnostics=expected_warnings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("jar","libs","refs","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    opts = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    with tempfile.TemporaryDirectory(prefix="poolr-") as scratch:
        report = verify(opts,Path(scratch))
    with opts.out.open("x", encoding="utf-8") as handle:
        json.dump(report,handle,indent=2)
        handle.write("\n")
