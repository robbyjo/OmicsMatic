"""Exercise missing-model, incompatible runtime and finite cohort-selection recovery routes."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","runtime","work","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.work.mkdir(exist_ok=False)
    altered=a.work/"bad-model-runtime"
    (altered/"models").mkdir(parents=True)
    (altered/"python").symlink_to(a.runtime/"python",target_is_directory=True)
    (altered/"models/model_RBPslow.h5").write_bytes(b"incomplete")
    denied=a.work/"denied.tsv";denied.write_text("id\nnot-a-published-source-identifier\n")
    duplicate=a.work/"double.tsv";duplicate.write_text("id\nCOSN20570016\nCOSN20570016\n")
    missing=a.work/"not-installed"
    cases={
      "missing-runtime":(3,"original-mbnl1",missing,[]),
      "runtime-without-python":(3,"original-mbnl1",a.work,[]),
      "unverified-hdf5":(3,"original-mbnl1",altered,[]),
      "missing-selection":(3,"original-mbnl1",a.runtime,["--ids",str(missing/"ids.tsv")]),
      "unknown-observation":(2,"original-mbnl1",a.runtime,["--ids",str(denied)]),
      "repeated-observation":(2,"original-mbnl1",a.runtime,["--ids",str(duplicate)]),
      "unqualified-panel":(2,"unqualified",a.runtime,[])
    }
    done={}
    for name,(exit_code,panel,r,extra) in cases.items():
        out=a.work/name
        cp=subprocess.run(["java","-jar",str(a.jar),"deepripe","predict-original","--runtime-dir",str(r),
                           "--panel",panel,"--out",str(out),*extra],capture_output=True,text=True)
        if cp.returncode!=exit_code or (out/"predictions.tsv").exists():raise ValueError("{}: unexpected exit {}: {}".format(name,cp.returncode,cp.stderr[-450:]))
        status_file=out/"analysis-status.json"
        done[name]={"expected_exit":exit_code,"observed_exit":cp.returncode,
                    "has_synthetic_prediction_output":False,"analysis_status":json.loads(status_file.read_text())["status"] if status_file.exists() else None}
    with a.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    a.out.write_text(json.dumps({"status":"PASS","jar_sha256":sha,"cases":done},indent=2)+"\n")


if __name__=="__main__":main()
