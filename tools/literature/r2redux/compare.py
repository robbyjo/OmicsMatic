# SPDX-License-Identifier: GPL-3.0-or-later
"""Local differential test of r2redux against three preinstalled versions and R048."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def named(path):
    data = read(path)
    result = {r["statistic"]: float(r["value"]) for r in data}
    assert len(result) == len(data) > 0
    return result


def verify(opts, temp):
    jar = opts.jar.resolve(strict=True)
    oracle = Path(__file__).resolve().with_name("oracle.R")
    median = opts.medianator.resolve(strict=True)
    assert sha(median) == "722cb740a68712ead538c4313497468d078e566ba3e174284c6b9c984f4b638a"
    results = {}
    exits = {}

    def match(label, actual, expected, exact=True):
        if exact:
            assert set(actual) == set(expected), (label, set(actual) ^ set(expected))
        errors = []
        for key, ref in expected.items():
            value = float(actual[key])
            assert math.isfinite(value) and math.isclose(value, float(ref), rel_tol=2e-8, abs_tol=2e-11), (
                label, key, value, ref)
            errors.append(abs(value - float(ref)))
        results[label] = {"values": len(errors), "max_abs_error": max(errors)}

    def run(label, command, code=0):
        dest = temp / label
        args = [opts.java, "-jar", jar, "r2redux", *command, "--out", dest, "--no-log", "--no-config"]
        job = subprocess.run(args, cwd=temp, capture_output=True, text=True, timeout=150)
        assert job.returncode == code, (label, job.stdout, job.stderr)
        exits[label] = job.returncode
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code
        if code:
            marker = "SKIP3" if code == 3 else "FAIL2"
            assert marker in job.stderr and marker in (dest/"WARNINGS.md").read_text()
            assert not list(dest.glob("*.tsv"))
        return dest

    def table(dest, name, ref, exact=True):
        data = read(dest/(name+".tsv"))
        assert len(data) == 1
        match(dest.name+"/"+name, data[0], named(temp/(ref+".ref")), exact)

    libs = opts.libs.resolve(strict=True)
    pair = "--input paired.tsv --outcome y --first a --second b".split()
    for version in ("1.0.18", "1.0.17", "1.0.15"):
        lib = libs / ("rlib-" + version)
        subprocess.run([opts.rscript, "--vanilla", oracle, lib, version], cwd=temp, check=True, timeout=150)
        for func in ("r2_var", "r2_diff", "r_diff", "r2_beta_var", "r2_enrich_beta"):
            cmd = ["original", "--function", func, "--version", version,
                   "--library", lib, "--rscript", opts.rscript]
            cmd += pair[:-2] if func == "r2_var" else pair
            if func == "r2_enrich_beta":
                cmd += ["--expected", ".5"]
            key = version + "-" + func
            actual = named(run(key, cmd)/"original.tsv")
            match(key, actual, named(temp/(func+".ref")))
        if version != "1.0.18":
            continue
        single = run("single", "var --input paired.tsv --outcome y --scores a".split())
        table(single, "r2_var", "r2_var", False)
        multi = run("multi", "var --input multi.tsv --outcome y --scores a,b,c --nv".split()
                    + [str(len(read(temp/"multi.tsv"))+53)])
        table(multi, "r2_var", "multi", False)
        diff = run("diff", ["diff", *pair])
        table(diff, "r_diff", "r_diff")
        table(diff, "r2_diff", "r2_diff")
        rev = run("reverse", ["diff", *pair[:4], "--first", "b", "--second", "a",
                              "--nv", str(len(read(temp/"paired.tsv"))+53)])
        table(rev, "r_diff", "reverse_signed")
        table(rev, "r2_diff", "reversed")
        nested = run("nested", ["diff", *pair[:4], "--first", "a,b", "--second", "b"])
        table(nested, "r2_diff", "nested")
    base = "--input study.tsv --id id --first a --second b --outcome".split()
    for key, tail in (("binary", ["binary", "--family", "binary12"]), ("quantitative", ["y"])):
        dest = run(key, ["compare", *base, *tail])
        table(dest, "comparison", key)
    comb = run("combination", ["combine", *base, "y", "--split", "split"])
    table(comb, "coefficients", "coefficients")
    table(comb, "r2_var", "combined", False)
    table(comb, "correlation", "correlation", False)
    pred = {r["id"]: float(r["prediction"]) for r in read(comb/"predictions.tsv")}
    match("predictions", pred, named(temp/"predictions.ref"))
    sets = ["0.3\tNA\t0.2\n0.1\t0.8\t0.4\nNA\t0.2\t0.1\n", "0.6\t0.8\t0.1\n0.2\t0.9\t0.4\n"]
    headed = "comparison\tr2redux_p\tLRT_p_PRS1\tLRT_p_PRS2\n"
    for key, content in zip("AB", sets):
        (temp/key).write_text(content)
        headed += "".join(key+"\t"+line+"\n" for line in content.splitlines())
    (temp/"reps.tsv").write_text(headed)
    subprocess.run([opts.rscript, "--vanilla", median, ".", "A", "B"], cwd=temp, check=True, timeout=60)
    med = read(run("replicates", ["replicates","--input","reps.tsv"])/"medians.tsv")
    for column, result in (("neglog10_median_p","r2diffs"), ("lrt_difference","lrts")):
        match(column, {r["comparison"]: r[column] for r in med},
              dict(zip("AB", (temp/result).read_text().strip().split(","), strict=True)))
    heights = {}
    for i, (rsq, lo, hi) in enumerate(((.121579575077633, .119190069286422, .123986577115622),
                                        (.12179149440545, .119400474248912, .12420000236731)), start=1):
        key = "height"+str(i)
        cmd = ["summary","--rsq",str(rsq),"--n"]
        dest = run(key, [*cmd,"250629"])
        table(dest,"r2_var",key,False)
        row = read(dest/"r2_var.tsv")[0]
        total = read(run(key+"-total", [*cmd,"251262"])/"r2_var.tsv")[0]
        assert abs(float(total["lower_r2"])-lo) > 1e-6
        assert max(abs(float(row["lower_r2"])-lo), abs(float(row["upper_r2"])-hi)) < 2e-11
        heights[key] = dict(rsq=rsq, inferred_n=250629, printed=[lo,hi],
                            calculated=[float(row["lower_r2"]),float(row["upper_r2"])],
                            total_n_251262=[float(total["lower_r2"]),float(total["upper_r2"])])
    common = ["original", *pair, "--function", "r2_diff", "--version", "1.0.18", "--rscript", opts.rscript]
    run("missing", [*common,"--library", temp/"missing-library"], 3)
    run("mismatch", [*common,"--library", libs/"rlib-1.0.17"], 2)
    cmd = common.copy()
    cmd[2], cmd[6], cmd[8] = "multi.tsv", "a,b", "c"
    run("upstream-p2", [*cmd, "--library", libs/"rlib-1.0.18"], 3)
    return dict(status="PASS", jar_sha256=sha(jar), oracle_sha256=sha(oracle), cases=results,
                total_values=sum(v["values"] for v in results.values()), heights=heights, exit_codes=exits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("jar", "libs", "medianator", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    opts = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable assertions")
    with tempfile.TemporaryDirectory(prefix="redux-") as scratch:
        report = verify(opts, Path(scratch))
    with opts.out.open("x") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
