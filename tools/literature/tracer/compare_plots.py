"""Check native Tracer trace and marginal outputs against the original plotting classes on published primate traces."""
import argparse
import bisect
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

PARAMETERS = ["posterior", "TreeHeight", "mrcatime(human-chimp)"]


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def digest(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def interpolate(x, y, point):
    if point < x[0] or point > x[-1]: return 0.0
    i=bisect.bisect_left(x,point)
    if i==0 or x[i]==point: return y[i]
    return y[i-1]+(y[i]-y[i-1])*(point-x[i-1])/(x[i]-x[i-1])


def run(args):
    args.work.mkdir()
    files=[args.short.resolve(),args.long.resolve()]
    manifest=args.work/"logs.txt"
    manifest.write_text("\n".join(map(str,files))+"\n")
    record={}
    for pi,parameter in enumerate(PARAMETERS):
        result=args.work/("parameter-"+str(pi+1))
        subprocess.run([args.java,"-Djava.awt.headless=true","-jar",args.jar,"tracer","plot","--logs",manifest,
                        "--parameter",parameter,"--out",result],check=True,capture_output=True)
        curves=read(result/"marginal.tsv")
        all_rows=read(result/"trace.tsv")
        chain_checks={}
        for i,source in enumerate(files,1):
            rows=[v for v in all_rows if v["chain"]==str(i)]
            curve=[v for v in curves if v["chain"]==str(i)]
            if len(curve)!=512: raise ValueError(f"Continuous curve has {len(curve)} points")
            x=[float(v["value"]) for v in curve]
            y=[float(v["ordinate"]) for v in curve]
            coords=args.work/f"grid-{pi}-{i}.txt";coords.write_text("\n".join(map(str,x))+"\n")
            oracle_dir=args.work/f"original-{pi}-{i}"
            call=subprocess.run([args.java,"-Djava.awt.headless=true","-cp",args.original,args.oracle_source,
                                 source,parameter,coords,oracle_dir],text=True,capture_output=True)
            if call.returncode:raise ValueError(call.stderr[-1200:])
            raw=read(oracle_dir/"raw.tsv")
            if [(int(v["state"]),float(v["value"])) for v in rows]!=[(int(v["state"]),float(v["value"])) for v in raw]:
                raise ValueError(f"Original raw plot differs for {parameter}, input {i}")
            original=read(oracle_dir/"at-native-grid.tsv")
            if [float(p["x"]) for p in original]!=x: raise ValueError("Vendor evaluation grid differs")
            err=max(abs(a-float(b["y"])) for a,b in zip(y,original))
            gui=read(oracle_dir/"displayed.tsv")
            # The original GUI closes the drawn polygon at y=0 on either side.
            interior=gui[1:-1]
            gui_error=max(abs(interpolate(x,y,float(p["x"]))-float(p["y"])) for p in interior)
            peak=max(y)
            if not math.isfinite(err+gui_error) or max(err,gui_error)>1e-9*max(peak,1):
                raise ValueError(f"Original density differs for {parameter}, input {i}: {err} / {gui_error} / {peak}")
            chain_checks[source.name]=dict(input_sha256=digest(source),original_state_value_pairs_compared=len(rows),
                original_density_ordinates_compared=len(original),max_density_error=err,
                original_display_interior_points_compared=len(interior),max_display_interpolation_error=gui_error,
                original_GUI_polygon_closure_points_excluded=2,first_state=int(rows[0]["state"]),
                last_state=int(rows[-1]["state"]),peak_density=peak)
        record[parameter]=chain_checks
    return dict(status="PASS",jar_sha256=digest(args.jar),original_tracer_jar_sha256=digest(args.original),
                original_classes=["tracer.traces.JTraceChart","dr.app.gui.chart.KDENumericalDensityPlot",
                                  "dr.math.distributions.NormalKDEDistribution"],cases=record)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","original","short","long","work","report"):
        p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--oracle-source",type=Path,default=Path(__file__).with_name("PlotOracle.java"))
    a=p.parse_args()
    out=run(a)
    a.report.write_bytes((json.dumps(out,indent=2)+"\n").encode())
    print({k:[(v["original_state_value_pairs_compared"],v["max_density_error"]) for v in cases.values()] for k,cases in out["cases"].items()})
