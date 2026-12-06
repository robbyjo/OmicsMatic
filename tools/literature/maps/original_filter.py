"""Verify the six-argument MAPS filter behavior and packaged warning on the complete example."""
import argparse
from pathlib import Path
import json
import shutil
from original_compare import SET, PEAK, BED, SUM, compare, digest, run
from original_control import run as direct


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ["refs","direct","work","jar","out"]:
        p.add_argument("--"+x,type=Path,required=True)
    p.add_argument("--rscript",default="/usr/bin/Rscript")
    a=p.parse_args()
    w=a.work.resolve(); w.mkdir()
    o=w/"original";o.mkdir()
    p0=a.direct/"pospoisson"
    raw=[f for f in p0.glob("reg_raw.*") if f.suffix in (".and",".xor")]
    for f in raw:shutil.copyfile(f,o/f.name)
    filterfile=(a.direct/"filtered-autosomes/filter.tsv").resolve()
    cmd=[a.rscript,(a.refs/"source/MAPS_regression_and_peak_caller.r").resolve(),str(o)+"/",SET,10000,"19X",filterfile,"pospoisson"]
    if direct(cmd,o/"fit.log"):raise ValueError("Original explicit-model run failed")
    cmd=[a.rscript,(a.refs/"source/MAPS_peak_formatting.r").resolve(),str(o)+"/",SET,2,10000]
    if direct(cmd,o/"format.log"):raise ValueError("Original formatting failed")
    d=run(a.jar.resolve(),w,"adapter","fit-call-original",["--rscript",a.rscript,"--reg-dir",a.refs.resolve()/"published","--dataset",SET,
           "--bin-size",10000,"--autosomes",19,"--sex-chroms","X","--filter",filterfile,"--model","pospoisson"])
    fits=[f.name for f in o.glob("*.MAPS2_pospoisson")]
    if len(fits)!=40:raise ValueError("Missing original fit")
    for file in [*fits,PEAK,BED,SUM]:
        if not digest(p0/file)==digest(o/file)==digest(d/file):raise ValueError("Explicit six-argument result differs: "+file)
    warning=(d/"WARNINGS.md").read_text()
    if "ignores the supplied filter" not in warning:raise ValueError("Expected explicit warning")
    with a.out.open("x") as f:json.dump(dict(status="PASS",jar_sha256=digest(a.jar),fitted_tables=len(fits),checked_files=len(fits)+3,
        byte_identical_filtered_six_arg_and_unfiltered=True,adapter_identical=True,warning_present=True,bedpe_rows=compare(o/BED,d/BED)["rows"]),f,indent=2)


if __name__=="__main__":
    main()
