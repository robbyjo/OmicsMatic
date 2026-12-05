"""Compare and retain the two historical human melanoma HMM fits before the Bayesian filter."""
import argparse
import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path

COHORTS = ("SCP2171", "SCP2176")
STEM = "17_HMM_predHMMi6.hmm_mode-samples."
TABLES = ("pred_cnv_regions.dat", "pred_cnv_genes.dat", "genes_used.dat", "cell_groupings")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def package_source(work, cohort):
    # Match the packaged job using its own recorded input path, independently of its HMM predictions.
    candidates = [work / (cohort + "-r40-delivery"), *work.glob(".jlinalg-followup-*")]
    found = []
    expected = "Parsing cell annotations file: " + str(work / (cohort + "-inputs/annotations.tsv"))
    for path in candidates:
        log = path / "infercnv.log"
        if not log.is_file():
            continue
        with log.open() as f:
            header = [f.readline() for _ in range(12)]
        if any(expected in line for line in header):
            upstream = path / "results/upstream" if path == candidates[0] else path / "work/results/upstream"
            if (upstream / (STEM + TABLES[0])).is_file():
                found.append(upstream)
    if len(found) != 1:
        raise ValueError("Expected one historical packaged run for " + cohort)
    return found[0]


def assay(work, store, cohort):
    execution = json.loads((work / (cohort + "-r40-delivery.execution.json")).read_bytes())
    if execution["cohort"] != cohort or execution["phase"] != "packaged" or "1.3.3-r40" not in str(execution["command"]):
        raise ValueError("Wrong source/version for " + cohort)
    roots = {"direct": work / (cohort + "-r40-direct"), "packaged": package_source(work,cohort)}
    tables = {}
    region_calls = {}
    for name in TABLES:
        source_name = STEM + name
        values = {}
        for role, folder in roots.items():
            path = folder / source_name
            before = path.stat()
            data = path.read_bytes()
            target = store / cohort / role / source_name
            target.parent.mkdir(parents=True,exist_ok=True)
            with target.open("xb") as out:
                out.write(data)
            after = path.stat()
            if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns) or target.read_bytes()!=data:
                raise RuntimeError("A scientific table changed: " + str(path))
            values[role] = {"bytes":len(data),"sha256":digest(data),"data_rows":len(data.splitlines())-1}
            if name=="pred_cnv_regions.dat":
                with target.open() as f:
                    region_calls[role] = [
                        {"group":row["cell_group_name"],"state":int(row["state"]),"start":int(row["start"]),"end":int(row["end"])}
                        for row in csv.DictReader(f,delimiter="\t") if row["chr"]=="chr6"
                    ]
        values["identical_bytes"] = values["direct"] == values["packaged"]
        tables[source_name] = values
    return {"jar_sha256":execution["jar_sha256"],"runtime_wrapper_sha256":execution["rscript_wrapper_sha256"],
            "prepared_inputs_sha256":execution["inputs_summary_sha256"],"seed":execution["seed"],"threads":execution["threads"],
            "tables":tables,"chr6_candidate_regions":region_calls}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--private",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    os.umask(0o077)
    work=args.work.resolve(strict=True)
    destination=args.private
    if not destination.is_absolute() or destination.exists() or args.out.exists():
        raise ValueError("Choose new private and aggregate output paths.")
    destination.parent.mkdir(parents=True,exist_ok=True)
    if destination.parent.resolve()!=destination.parent:
        raise ValueError("Private output parent must be an absolute resolved path.")
    stage=Path(tempfile.mkdtemp(prefix=".prebayes-",dir=destination.parent))
    study={cohort:assay(work,stage,cohort) for cohort in COHORTS}
    report={"paper":"P039","operation":"infercnv","upstream":"Broad inferCNV 1.3.3 under R 4.0.5",
            "stage":"Native step 17 sample-mode i6 hidden Markov predictions before Bayesian filtering",
            "conditional_interpretation":"The original six-state model assigns state 2 to one-copy loss and state 4 to one-copy gain. These are expression-inferred candidate states; the Bayesian filter can change their support.",
            "assays":study,"private_table_archive":str(destination),"retention":"All sixteen original and packaged step-17 files were copied into the private archive and read back in full. Compare each file to the size and SHA-256 under its assay and role."}
    payload=(json.dumps(report,indent=2)+"\n").encode()
    (stage / "P039-PRE-BAYES.json").write_bytes(payload)
    os.rename(stage,destination)
    if (destination / "P039-PRE-BAYES.json").read_bytes()!=payload:
        raise RuntimeError("Private aggregate readback failed.")
    with args.out.open("xb") as f:
        f.write(payload)


if __name__=="__main__":
    main()
