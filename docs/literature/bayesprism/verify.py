"""Compare BayesPrism final and initial posterior fractions with original R."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def comparison(actual, expected):
    ref, test = read(expected), read(actual)
    assert len(ref) == len(test) == 3
    delta = 0
    n = 0
    for left, right in zip(ref, test):
        assert set(left) == set(right)
        assert left["sample_id"] == right["sample_id"]
        for key in set(left)-{"sample_id"}:
            err = abs(float(left[key])-float(right[key]))
            assert math.isfinite(err) and err <= 1e-12, (key, left[key], right[key])
            delta = max(delta, err)
            n += 1
    return dict(values=n, maximum_absolute_difference=delta)


def main(opt):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if opt.rlib:
        env["R_LIBS_USER"] = str(opt.rlib.resolve())
    folder = opt.work.resolve()
    folder.mkdir(parents=True)
    source = Path(__file__).resolve().parent / "reference.R"
    if opt.reuse:
        fixture = opt.reuse.resolve()
        lock = json.loads((source.parent / "comparison.json").read_text(encoding="utf8"))[opt.markers]["reference_tables"]
        assert all(sha(fixture/f)==h for f,h in lock.items())
    else:
        fixture = folder
        subprocess.run([opt.rscript, "--vanilla", source, opt.markers], cwd=fixture, env=env, check=True)
    cmd = [opt.java, "-jar", opt.jar.resolve(), "bayesprism", "deconvolve"]
    def run(dest, reference, executable, status):
        args = cmd + ["--reference", reference, "--mixture", fixture / "bulk.tsv",
                      "--rscript", executable, "--markers", opt.markers, "--out", folder / dest, "--no-log", "--no-config"]
        result = subprocess.run(args, cwd=folder, env=env, capture_output=True, timeout=600)
        assert result.returncode == status, (args, result.returncode, result.stderr[-800:])
        if status:
            assert not (folder/dest/"fractions.tsv").exists()
            marker = "SKIP3" if status == 3 else "FAIL2"
            assert marker.encode() in result.stderr
            assert marker in (folder/dest/"WARNINGS.md").read_text(encoding="utf8")
    run("valid", fixture/"cells.tsv", opt.rscript, 0)
    run("skip", fixture/"cells.tsv", folder/"absent-Rscript", 3)
    bad = folder/"bad.tsv"
    bad.write_text("cell_id\tcell_type\tcell_state\tg1\tg2\nr1\tA\ta\t2\t1\nr2\tB\ta\t1\t2\n",encoding="utf8")
    run("invalid", bad, opt.rscript, 2)
    valid = folder/"valid"
    retained = read(valid/"genes.tsv")
    if not opt.reuse:
        assert retained == read(fixture/"retained.tsv")
        assert read(valid/"markers.tsv") == read(fixture/"selected.tsv")
    if opt.markers == "prepared":
        assert len(retained)==538 and retained[0]["gene"]=="G0003" and retained[-1]["gene"]=="G0540"
    else:
        assert len(retained)==534 and len(read(valid/"markers.tsv"))==536
    report = dict(mode=opt.markers,jar_sha256=sha(opt.jar), reference_sha256=sha(source), verifier_sha256=sha(Path(__file__)),
                  runtime=read(valid/"runtime.tsv")[0], retained_genes=len(retained),
                  final_types=comparison(valid/"fractions.tsv",fixture/"expected.tsv"),
                  first_states=comparison(valid/"initial-states.tsv",fixture/"states.tsv"),
                  reference_tables={k:sha(fixture/k) for k in ["cells.tsv","bulk.tsv","expected.tsv","states.tsv"]},
                  unavailable_provider=3, invalid_reference=2)
    print(json.dumps(report, indent=2))
    opt.receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    for arg in ("java","jar","rscript","rlib","work","receipt","reuse"):
        parser.add_argument("--"+arg,type=Path,required=arg not in ("rlib","reuse"))
    parser.add_argument("--markers", choices=["r046","prepared"], default="r046")
    main(parser.parse_args())
