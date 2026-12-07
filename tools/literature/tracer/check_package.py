"""Verify the packaged Tracer commands on the published 5,001-row, 25-parameter primate trace."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def run(a):
    a.out.mkdir()
    def cli(*args, code=0):
        result=subprocess.run([a.java,"-Djava.awt.headless=true","-jar",a.jar,"tracer",*map(str,args)],capture_output=True,text=True)
        if result.returncode != code:
            raise ValueError((result.returncode,result.stderr[-900:]))
        return result
    help_text=cli("--help").stdout
    if not all(op in help_text for op in ("tracer summarize","tracer plot")):raise ValueError("Missing commands")
    summary=a.out/"summary";plot=a.out/"plot"
    cli("summarize","--log",a.trace,"--ess-threshold","200","--out",summary)
    expected={r["parameter"]:r for r in table(a.original_summary)}
    observed={r["parameter"]:r for r in table(summary/"summary.tsv")}
    if expected.keys()!=observed.keys() or len(expected)!=25:raise ValueError("Parameter labels differ")
    differences=[]
    for key,row in expected.items():
        for col in row:
            if col in {"chain","parameter","type","mode"}:continue
            try:
                x=float(row[col])
            except ValueError:
                continue
            if math.isfinite(x):
                y=float(observed[key][col])
                if not math.isfinite(y):raise ValueError("Missing finite native value")
                differences.append(abs(x-y))
    if len(differences)<400 or max(differences)>1e-10:raise ValueError("Original diagnostics differ")
    checks=table(summary/"ess-check.tsv")
    passing=sum(row["strictly_greater"].lower()=="true" for row in checks)
    if len(checks)!=25 or passing!=11:raise ValueError("Strict acceptance changed")
    cli("plot","--log",a.trace,"--parameter","TreeHeight","--out",plot)
    trace=table(plot/"trace.tsv");dens=table(plot/"marginal.tsv")
    if len(trace)!=4501 or len(dens)!=512:raise ValueError("Plot data length differs")
    for name in ("trace.png","marginal.png"):
        data=(plot/name).read_bytes()
        if data[:8]!=b"\x89PNG\r\n\x1a\n" or struct.unpack(">II",data[16:24])!=(1200,520):raise ValueError("Invalid PNG")
    final=sha(plot/"trace.png")
    cli("plot","--log",a.trace,"--parameter","TreeHeight","--out",plot,code=2)
    if sha(plot/"trace.png")!=final:raise ValueError("Existing result changed")
    skip=a.out/"missing";failed=a.out/"unknown-parameter"
    cli("plot","--log",a.out/"absent.log","--parameter","TreeHeight","--out",skip,code=3)
    cli("plot","--log",a.trace,"--parameter","missing-column","--out",failed,code=2)
    for destination,word in [(skip,"SKIP3"),(failed,"FAIL2")]:
        if word not in (destination/"WARNINGS.md").read_text() or (destination/"trace.png").exists():
            raise ValueError("Plot diagnostics differ")
    return dict(status="PASS",jar_sha256=sha(a.jar),input_sha256=sha(a.trace),
                original_Tracerv172_summary_sha256=sha(a.original_summary),original_numeric_fields_compared=len(differences),
                maximum_absolute_error=max(differences),complete_parameters=25,ess_above_200=passing,
                retained_rows=4501,density_points=512,plot_dimensions=[1200,520],trace_png_sha256=final,
                marginal_png_sha256=sha(plot/"marginal.png"),guarded_failure_cases=3)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","trace","original-summary","out","report"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args();result=run(a)
    a.report.write_bytes((json.dumps(result,indent=2)+"\n").encode());print(result)
