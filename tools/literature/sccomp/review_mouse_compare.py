"""Compare native Tabula Muris predictions to direct sccomp 2.0.0 generated quantities."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess


def read(path, keys, fields):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        out = {}
        for row in csv.DictReader(f, delimiter="\t"):
            key = tuple(row[k] for k in keys)
            values = tuple(float(row[k]) for k in fields)
            if key in out or not all(map(math.isfinite, values)):
                raise ValueError(f"Invalid or duplicate values in {path}: {key}")
            out[key] = values
        return out


def compare(x, y, tolerance):
    assert x.keys() == y.keys() and x
    delta = max(abs(v-w) for key, vs in x.items() for v,w in zip(vs, y[key], strict=True))
    assert delta < tolerance, (delta, tolerance)
    return dict(rows=len(x), values=sum(map(len, x.values())), maximum_absolute_error=delta)


def qualify(root, jar, digest, cohorts):
    with jar.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest() == digest
    records = {}
    pair = ["sample","cell_group"]
    for cohort in cohorts:
        d = root/cohort
        obs = read(d/"observed.tsv", pair, ["count"])
        assert len(obs) == 18
        for mode in ["full","intercept"]:
            source = d/mode
            destination = d/("java-" + mode)
            subprocess.run(["java","-jar",str(jar),"sccomp","predict","--coefficients",str(source/"coefficients.tsv.gz"),
                            "--design",str(source/"design.tsv"),"--observed",str(d/"observed.tsv"),
                            "--draw-output","true","--out",str(destination)], check=True)
            key = pair + ["draw"]
            true_draws = read(source/"generated.tsv.gz", key, ["proportion"])
            drawn = read(destination/"prediction-draws.tsv", key, ["proportion"])
            source_summary = read(source/"predictions.tsv", pair, ["mean","lower","upper"])
            summary = read(destination/"predictions.tsv", pair, ["proportion_mean","proportion_lower","proportion_upper"])
            observed = read(destination/"residuals.tsv", pair, ["residuals","exposure"])
            totals = {s:sum(o[0] for (t,g),o in obs.items() if t == s) for s,g in obs}
            expected={(s,g):(obs[s,g][0]/totals[s] - summary[s,g][0], totals[s]) for s,g in obs}
            record = dict(same_stan_draws=compare(drawn,true_draws,7e-6),
                          original_predict_summary=compare(summary,source_summary,7e-6),
                          independently_calculated_residuals=compare(observed,expected,3e-13))
            if mode=="full":
                record["original_residual_and_exposure"] = compare(observed,read(d/"residuals.tsv",pair,["residual","exposure"]),7e-6)
            records[cohort+"-"+mode]=record
    receipt=dict(status="PASS",taxon="Mus musculus",source="Tabula Muris FACS spleen",sccomp="2.0.0",
                 samples=6,cell_groups=3,jar_sha256=digest,profiles=records,
                 scope="Original same-draw coefficients and expected proportions, original public means and type-7 intervals, and observed-minus-predicted residuals under fitted and intercept-only designs. Stan GQ values have their source CSV precision.")
    (root/"REVIEW-MOUSE.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("sha256")
    p.add_argument("cohort",nargs="+")
    a=p.parse_args()
    qualify(a.root.resolve(),a.jar.resolve(),a.sha256,a.cohort)
