"""Compare original cytomapperShiny brush membership with the packaged command on all P040 reference cells."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compare(args):
    args.out.mkdir()
    tests=[(args.reference,r) for r in table(args.reference/"gate-bounds.tsv")]+[(args.boundary,r) for r in table(args.boundary/"gate-bounds.tsv")]
    counts={}
    for source,item in tests:
        roi=item["roi"]
        case=item.get("case",roi)
        new=args.out/case
        cmd=[str(args.java),"-Xmx512m","-jar",str(args.jar),"cytomapper","brush-gate","--cells",str(args.object),
             "--cells-key","ID","--roi",roi,"--assay","exprs","--x-marker",item["x_marker"],"--y-marker",item["y_marker"]]
        for k in ("xmin","xmax","ymin","ymax"):
            cmd.extend(["--"+k,item[k]])
        cmd.extend(["--rscript",str(args.rscript),"--out",str(new),"--no-config","--no-log"])
        with (args.out/(case+".log")).open("x") as f:
            subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
        original=source/("gate-"+case+".tsv")
        baseline=table(original)
        result=table(new/"gate.tsv")
        assert len(result)==len(baseline)==int(item["cells"])
        selected=[]
        for expected,actual in zip(baseline,result,strict=True):
            assert [expected[k] for k in ("cell_id","selected")]==[actual[k] for k in ("cell_id","selected")]
            assert all(math.isclose(float(expected[k]),float(actual[k]),abs_tol=1e-14,rel_tol=1e-13) for k in ("x","y"))
            if expected["selected"]=="TRUE":
                selected.append(expected["cell_id"])
        assert len(selected)==int(item["selected"]) and selected==[r["cell_id"] for r in table(new/"selected.tsv")]
        counts[case]=dict(roi=roi,evaluated=len(result),selected=len(selected),reference_sha256=sha(original),packaged_sha256=sha(new/"gate.tsv"),
                         bounds={k:item[k] for k in ("xmin","xmax","ymin","ymax")},upstream_metadata=table(new/"gate-metadata.tsv"))
    assert set(counts)=={"P007_9","P016_8","equality","empty"}
    assert counts["equality"]["selected"]==1 and counts["empty"]["selected"]==0
    return dict(status="PASS",jar_sha256=sha(args.jar),study_object_sha256=sha(args.object),bounds_reference_sha256=sha(args.reference/"gate-bounds.tsv"),
                controls=counts,cell_membership_checks=sum(v["evaluated"] for v in counts.values()),
                distinct_region_cells=counts["P007_9"]["evaluated"]+counts["P016_8"]["evaluated"],selected_by_primary_controls=counts["P007_9"]["selected"]+counts["P016_8"]["selected"],threshold_source="Explicit qualification rectangles supplied for these ROIs; original study gate bounds were unreported.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("java","jar","rscript","object","reference","boundary","out","receipt"):
        p.add_argument("--"+k,required=True,type=Path)
    args=p.parse_args()
    if args.receipt.exists():
        p.error("Choose a new receipt")
    data=compare(args)
    with args.receipt.open("x",encoding="utf8") as f:
        json.dump(data,f,indent=2);f.write("\n")
