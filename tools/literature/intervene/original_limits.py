#!/usr/bin/env python3
"""Check original and native failure handling on two unsupported BED inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def run(argv, log, result):
    with log.open("wb") as data:
        p = subprocess.run(argv, stdout=data, stderr=subprocess.STDOUT, timeout=180)
    return {"exit": p.returncode, "output_directory_present": result.exists(),
            "complete_figure_present": (result / "Intervene_venn.pdf").is_file(),
            "diagnostic_sha256": hashlib.sha256(log.read_bytes()).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("work", "out", "runtime", "java", "jar"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    inputs = {"ordinary":"chr1\t0\t1\tstart\n", "zero":"chr1\t0\t0\tzero\n", "spaces":"chr1  1  2  a\n"}
    for k,v in inputs.items():
        (args.work/(k+".bed")).write_text(v)
    results = []
    for id,a,b in [("zero-origin-first","zero","ordinary"),("zero-origin-second","ordinary","zero"),("non-tab","spaces","ordinary")]:
        row={"case":id}
        for kind, command in [("original", [args.runtime/"bin/intervene-tag"]),
                              ("native", [args.java,"-jar",args.jar,"intervene"])]:
            result=args.work/(id+"-"+kind)
            row[kind]=run([*command,"venn","-i",args.work/(a+".bed"),args.work/(b+".bed"),"--names","A,B",
                           "--save-overlaps","--overlap-thresh","0","-o",result],args.work/(id+"-"+kind+".log"),result)
        row["passed"]=all(row[k]["exit"]!=0 and not row[k]["complete_figure_present"] for k in ["native","original"])
        results.append(row)
    out={"version":"0.6.5", "cases":results, "passed":all(row["passed"] for row in results),
         "jar_sha256":hashlib.sha256(args.jar.read_bytes()).hexdigest()}
    with args.out.open("x") as f: json.dump(out,f,indent=2);f.write("\n")
    sys.exit(0 if out["passed"] else 2)
