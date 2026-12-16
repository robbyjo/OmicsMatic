"""R002 statistical comparison. Run against the named unmodified author scripts and two drc libraries."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

if not __debug__:
    raise SystemExit("Verification requires assertions. Remove -O.")
p = argparse.ArgumentParser(description=__doc__)
for option in ("java", "jar", "rscript", "historical", "current", "source", "work", "receipt"):
    p.add_argument("--" + option, required=True, type=lambda x: Path(x).resolve())
a = p.parse_args()
assert not a.receipt.exists()
a.work.mkdir(parents=True)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


scripts = {
    "FitSmallMoleculeModels.R": "7e7d058eeabb90dcf6e7d6140d1c1d9254079cb22b54aee243090631dd84d433",
    "SmallMolecule_fitDoseResponseSplicing_AsCassetteExons.R":
        "f087acd7352f8b389b29f2b74459a0198d4b5700bb6b650b8094c61ebf0bfbda"
}
for name, expected in scripts.items():
    assert digest(a.source / name) == expected, name
expression, inclusion = [(a.source / name).read_text(encoding="utf8").splitlines() for name in scripts]
# Only run the original drm, summary and predict calls on the synthetic table below.
# The final pipes in the source format the output and require unrelated packages.
reference = """suppressPackageStartupMessages(library(drc))
version <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(packageDescription("drc")$Version == version)
data <- read.delim("fixture.tsv")
"""
for code, rows, doses, summary, pred, target in [
        (expression, (339, 343), 261, 346, 350, "log2cpm"),
        (inclusion, (69, 75), 59, 78, 82, "psi")]:
    reference += code[doses-1] + "\n" + "\n".join(code[rows[0]-1:rows[1]]) + "\n"
    reference += "co <- " + code[summary-1].split("%>%")[0].strip() + "\n"
    reference += "pred <- " + code[pred-1].split("%>%")[0].strip() + "\n"
    reference += 'm <- rbind(unname(co[,1:2]),unname(pred[,1:2]))\n'
    reference += 'writeLines(sprintf("%.17g",c(t(m))), "' + target + '.txt")\n'
(a.work / "expected.R").write_text(reference, encoding="utf8")

doses = [0, 3.16, 10, 31.6, 100, 316, 1000, 3160]
psi = [.039, .041, .052, .118, .366, .693, .773, .805]
cpm = [7.4, 7.2, 7.15, 6.7, 6.4, 5.75, 5.56, 5.42]
input_file = a.work / "numeric input.tsv"
with (a.work / "fixture.tsv").open("x", encoding="utf8") as r, input_file.open("x", encoding="utf8") as src:
    r.write("dose.nM\tPSI\tLog2CPM\n")
    src.write("feature\tresponse\tdose\tvalue\n")
    for d, x, y in zip(doses, psi, cpm):
        r.write(f"{d}\t{x}\t{y}\n")
        src.write(f"specimen\tpsi\t{d}\t{x}\nspecimen\tlog2cpm\t{d}\t{y}\nflat\tpsi\t{d}\t0.2\n")
    src.write("too-few\tlog2cpm\t10\t3\n")


def table(folder, name):
    with (folder / name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(folder, version, env, expected=0, path=input_file):
    cmd = [a.java, "-jar", a.jar, "drc", "fit", "--input", path, "--provider-version", version,
           "--rscript", a.rscript, "--out", folder, "--no-log", "--no-config"]
    proc = subprocess.run(cmd, cwd=a.work, env=env, capture_output=True, text=True, timeout=140)
    assert proc.returncode == expected, (proc.returncode, proc.stderr)
    assert json.loads((folder / "analysis-status.json").read_text())["exit_code"] == expected
    assert (folder / "WARNINGS.md").is_file()
    if expected:
        assert not list(folder.glob("*.tsv"))
        assert ("SKIP3" if expected == 3 else "FAIL2") in proc.stderr


def check(version, env):
    subprocess.run([a.rscript, "--vanilla", "expected.R", version], cwd=a.work, env=env, check=True, timeout=100)
    folder = a.work / ("package-" + version)
    run(folder, version, env)
    curves = table(folder, "curves.tsv")
    assert [r["status"] for r in curves] == ["fitted", "fitted", "rejected", "rejected"]
    assert all(r["diagnostic"] for r in curves[2:])
    co = table(folder, "coefficients.tsv")
    predictions = table(folder, "predictions.tsv")
    assert len(co) == 8 and len(predictions) == 6
    assert all(x["feature"] == "specimen" for x in co + predictions)
    assert all(x["extrapolated"] == "false" for x in predictions)
    max_error = 0.
    for response in ("psi", "log2cpm"):
        exp = [float(v) for v in (a.work / (response + ".txt")).read_text().splitlines()]
        obs = []
        par = [r for r in co if r["response"] == response]
        pred = [r for r in predictions if r["response"] == response]
        assert [r["parameter"] for r in par] == ["Steepness", "LowerLimit", "UpperLimit", "ED50"]
        assert [int(r["dose"]) for r in pred] == [0, 100, 3160]
        for row in par + pred:
            obs.extend((float(row.get("estimate", row.get("prediction"))), float(row["se"])))
        assert len(obs) == len(exp) == 14
        for x, y in zip(obs, exp):
            assert math.isfinite(x) and math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-10), (response, x, y)
            max_error = max(max_error, abs(x-y))
    return dict(drc=version, compared=28, successful=2, rejected=2, max_absolute_error=max_error)


jar_hash = digest(a.jar)
historical = dict(os.environ, R_LIBS="", R_LIBS_USER=os.pathsep.join(map(str, (a.historical, a.current))), R_LIBS_SITE="")
current = dict(historical, R_LIBS_USER=str(a.current))
checks = [check("3.0-1", historical), check("4.0-0", current)]
run(a.work / "skip", "3.0-1", current, 3)
invalid = a.work / "invalid.tsv"
invalid.write_text("feature\tresponse\tdose\tvalue\nX\tpsi\t0\t15\n", encoding="utf8")
run(a.work / "invalid", "4.0-0", current, 2, invalid)
constant = a.work / "constant.tsv"
constant.write_text("feature\tresponse\tdose\tvalue\n" + "".join(
    f"flat\tpsi\t{d}\t0.2\n" for d in doses), encoding="utf8")
run(a.work / "no-fits", "3.0-1", historical, 2, constant)
assert digest(a.jar) == jar_hash
result = dict(jar_sha256=jar_hash, verifier_sha256=digest(Path(__file__)),
              study_commit="8ccd94865dd673c15b2d4b32e335a57fc038abd9", script_sha256=scripts, synthetic=True,
              runs=checks, version_unavailable=3, invalid_psi=2, no_fits=2)
with a.receipt.open("x", encoding="utf8") as out:
    print(json.dumps(result, indent=2), file=out)
print(checks)
