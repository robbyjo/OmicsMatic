"""Compare independent original ggtree, packaged R and packaged Java on both public P235 controls."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle,delimiter="\t"))


def run(args,cwd):
    with (cwd/"run.log").open("wb") as stream:
        subprocess.run([str(v) for v in args],stdout=stream,stderr=subprocess.STDOUT,check=True)


def compare(folder,jar,rscript,oracle,sha,off,ladder):
    control=folder/"direct"
    if not (control/"tree.pdf").exists():
        control.mkdir(exist_ok=True)
        run([rscript,"--vanilla",oracle,folder,control,off,str(ladder).upper()],control)
    flags=["--tree",folder/"tree.nwk","--metadata",folder/"metadata.tsv","--tip-colour","group",
           "--tip-label","display","--heatmap",folder/"heatmap.tsv","--offset",off,"--width","0.65",
           "--ladderize",str(ladder).lower()]
    for op,extra in (("layout",[]),("render-original",["--rscript",rscript,"--format","pdf"])):
        destination=folder/(op+"-"+sha[:12])
        if not destination.exists():
            run(["java","-jar",jar,"ggtree",op,*flags,*extra,"--out",destination],folder)
    native=folder/("layout-"+sha[:12]); adapter=folder/("render-original-"+sha[:12])
    orig=read(control/"nodes.tsv")
    errors=[]
    def number(a,b):
        error=abs(float(a)-float(b))
        if not math.isfinite(error) or error>=1e-10:
            raise ValueError(f"Coordinate/value mismatch: {a}, {b}")
        errors.append(error)
    def nodes(dest):
        actual=read(dest/"nodes.tsv")
        for a,b in zip(actual,orig,strict=True):
            for col in ("node","parent","isTip","label","display","group"):
                assert a[col]==b[col],(col,a,b)
            for col in ("branch.length","x","y","branch","angle"):
                if b.get(col) not in ("NA",None):
                    number(a[col],b[col])
    nodes(native);nodes(adapter)
    native_segments=read(native/"segments.tsv")
    original_layers=read(adapter/"tree-layers.tsv")
    for i,layer in enumerate(("horizontal","vertical"),1):
        expected=read(control/f"segments-{i}.tsv")
        for a,b,c in zip(expected,[x for x in native_segments if x["layer"]==layer],
                         [x for x in original_layers if x["layer"]==str(i)],strict=True):
            for k in ("node","parent"):
                assert a[k]==b[k]==c[k]
            for k in ("x","y","xend","yend"):
                number(a[k],b[k]);number(a[k],c[k])
    expected=read(control/"heatmap.tsv")
    actual=read(native/"heatmap.tsv")
    raw=read(adapter/"heatmap.tsv")
    for a,b,c in zip(expected,actual,raw,strict=True):
        assert (a["lab"],a["variable"])==(b["label"],b["variable"])==(c["lab"],c["variable"])
        assert a["fill"]==b["fill"]
        if a["value"] in ("protective","risk"):
            assert a["value"]==b["value"]==c["value"]
        else:
            number(a["value"],b["value"]);number(a["value"],c["value"])
        for k in ("x","y","width"):
            number(a[k],b[k]);number(a[k],c[k])
    assert (native/"figure.svg").stat().st_size>500 and (adapter/"tree.pdf").stat().st_size>500
    return {"status":"PASS","tips":sum(a["isTip"]=="TRUE" for a in orig),"nodes":len(orig),
            "branch_segments":len(native_segments),"heatmap_cells":len(expected),
            "all_node_and_tip_identities_equal":True,"all_tile_labels_values_coordinates_and_native_fills_equal":True,
            "numeric_comparisons":len(errors),"maximum_absolute_difference":max(errors)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("work","jar","rscript","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    with args.jar.open("rb") as f:
        sha=hashlib.file_digest(f,"sha256").hexdigest()
    work=args.work.resolve()
    result=json.loads((work/"figures.json").read_text())
    result["P235"]["independent_HPRC_tree"]=json.loads((work/"hprc.json").read_text())
    clustering=work/"hprc-clustering.json"
    subprocess.run([str(args.rscript),"--vanilla",str(Path(__file__).with_name("study_clustering.R").resolve()),
                    str(work/"hprc"),str(clustering)],check=True)
    result["P235"]["independent_HPRC_tree"]["independent_R_clustering"]=json.loads(clustering.read_text())
    oracle=Path(__file__).with_name("study_render.R").resolve()
    result["P235"]["render_comparisons"]={key:compare(work/key,args.jar.resolve(),args.rscript,oracle,sha,off,ladder)
                                         for key,off,ladder in (("figure5d","0.15",True),("figure5d-colours","0.15",False),("hprc","0.006",True))}
    args.out.write_text(json.dumps({"status":"PASS","jar_sha256":sha,**result},indent=2)+"\n")
