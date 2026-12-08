"""Run the packaged CLI, compare numerical artists with each independently executed historical release."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import subprocess
from pathlib import Path
import numpy as np
from PIL import Image

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def cases():
    xy = ["--x","flipper_length_mm","--y","body_mass_g"]
    hue = ["--hue","species"]
    return {
        "regression": ("regplot","penguins",xy),
        "regression-hue": ("regplot","penguins",xy+hue+["--ci","90","--n-boot","160","--seed","17","--truncate","false"]),
        "density": ("kde","penguins",["--x","bill_length_mm"]+hue),
        "weighted-density": ("kde","penguins",["--x","bill_length_mm"]+hue+["--weights","body_mass_g","--bw-adjust","0.8","--gridsize","128","--cut","2","--common-norm","false","--common-grid","true"]),
        "facet-density": ("displot","penguins",["--x","bill_length_mm","--hue","species","--facet","island","--col-wrap","2","--facet-height","2.6","--aspect","1.1","--line-width","2","--common-norm","false","--hue-order","Adelie,Chinstrap,Gentoo","--palette","#4c72b0,#dd8452,#55a868"]),
        "scatter": ("scatter","penguins",xy+hue), "relplot": ("relplot","penguins",xy+hue),
        "qq": ("qq","pasilla-quantiles",["--x","untreated","--y","treated"]),
        "heatmap": ("heatmap","pasilla-matrix",[]), "average": ("clustermap","pasilla-matrix",[]),
        "row-z": ("clustermap","pasilla-matrix",["--z-score","0","--method","complete"]),
        "col-range": ("clustermap","pasilla-matrix",["--standard-scale","1","--metric","cityblock"]),
        "rows-only": ("clustermap","pasilla-matrix",["--col-cluster","false"]),
    }

def run(root, jar, release, case):
    kind, data, flags = cases()[case]
    out = root / "packaged" / jar.name / release / case
    direct = root / "direct" / release / case
    cmd = ["java","-jar",str(jar),"seaborn","original","--kind",kind,"--release",release,"--input",str(root/"data"/(data+".tsv")),"--out",str(out),*flags]
    if not (out/"artists.json").is_file():
        proc = subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert proc.returncode == 0, (case,release,proc.returncode,proc.stdout)
    art = json.loads((out/"artists.json").read_text())
    assert art["seaborn"] == release and art["kind"] == kind
    expected = np.load(str(direct / "artists.npz"))
    sums = dict()
    max_error = 0.0
    for key in expected:
        rows = read(out / (key + ".tsv"))
        if key == "matrix":
            field = list(rows[0])[1:]
            observed = np.array([[float(r[k]) for k in field] for r in rows])
            original = read(root/"data/pasilla-matrix.tsv")
            assert field == [list(original[0])[i+1] for i in expected["column-order"]]
            assert [r["id"] for r in rows] == [original[i]["gene"] for i in expected["row-order"]]
        elif key == "facet-limits":
            observed = np.array([[float(r[k]) for k in ("xmin","xmax","ymin","ymax")] for r in rows])
            assert len(set(observed[:,0])) > 1 and len(set(observed[:,3])) > 1
        elif key.endswith("-order"):
            observed = np.array([int(r["index"]) for r in rows])
        elif key.endswith("-linkage"):
            observed = np.array([[float(r[k]) for k in ("left","right","distance","count")] for r in rows])
        else:
            observed = np.array([[float(r["x"]),float(r["y"])] for r in rows]).reshape(-1,2)
        np.testing.assert_allclose(observed, expected[key], rtol=2e-15, atol=1e-13)
        sums[key] = int(observed.size)
        if observed.size:
            max_error = max(max_error, float(np.max(np.abs(observed - expected[key]))))
    legend = json.loads((direct/"curve-groups.json").read_text())
    if kind == "displot":
        assert [[r["facet"],r["group"]] for r in read(out/"curve.tsv")] == json.loads((direct/"facet-groups.json").read_text())
    if legend:
        assert list(dict.fromkeys(r["group"] for r in read(out/"curve.tsv"))) == legend
    if kind in ("scatter","relplot"):
        measured = read(root/"data/penguins.tsv")
        assert [r["group"] for r in read(out/"points.tsv")] == [r["species"] for r in measured if r["flipper_length_mm"] != "NA" and r["body_mass_g"] != "NA"]
    image, actual = direct / "figure.png", out / "figure.png"
    a,b = np.asarray(Image.open(str(image))),np.asarray(Image.open(str(actual)))
    assert np.array_equal(a,b), ("different pixels",release,case,a.shape,b.shape)
    assert sha(image) == sha(actual)
    report={"release":release,"case":case,"artist_scalars":sums,"max_abs_error":max_error,
            "identical_pixels":int(a.shape[0]*a.shape[1]),"identical_png_sha256":sha(actual),
            "warnings":(out/"WARNINGS.md").read_text().splitlines() if (out/"WARNINGS.md").exists() else []}
    print("PASS",release,case,flush=True)
    return report

def controls(root, jar):
    bas = root / "controls" / jar.name
    bas.mkdir(parents=True, exist_ok=True)
    t = bas / "controls.tsv"
    t.write_text("id\tx\ty\tw\nA\t1\t2\t-1\nB\t1\t4\t2\n")
    out = []
    for name,kind,flags,code,why in [
        ("missing-python","scatter",["--x","x","--y","y","--python",str(bas/"missing")],3,"--python"),
        ("other-release","scatter",["--x","x","--y","y","--python",str(Path.home()/".local/opt/omicsmatic/seaborn/0.11.2/bin/python")],3,"found 0.11.2"),
        ("absent-column","qq",["--x","absent","--y","y"],2,"Missing input columns"),
        ("empty-density","kde",["--x","x"],2,"No KDE line"),
        ("negative-weights","kde",["--x","y","--weights","w"],2,"nonnegative weights"),
        ("singleton-axis","clustermap",["--row-label","id","--columns","y"],2,"singleton axis"),
        ("unidentifiable-slope","regplot",["--x","x","--y","y","--ci","none"],0,"constant"),
        ("parameter-conflict","clustermap",["--z-score","0","--standard-scale","1"],2,"either --z-score"),
    ]:
        dest = bas / name
        proc = subprocess.run(["java","-jar",str(jar),"seaborn","original","--kind",kind,"--input",str(t),"--out",str(dest),*flags],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert proc.returncode == code and why in proc.stdout,(name,proc.stdout,proc.returncode)
        assert (dest/"figure.png").is_file() == (code == 0)
        if name != "parameter-conflict":
            assert why in (dest/"WARNINGS.md").read_text()
        out.append({"case":name,"exit_code":code,"visible_message":why,"figure_present":code==0})
    return out

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("jar",type=Path)
    args=parser.parse_args()
    root, jar = args.root.resolve(), args.jar.resolve()
    todo=[(root,jar,v,c) for v in ("0.11.1","0.11.2","0.12.2") for c in cases()]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        jobs=[pool.submit(run,*t) for t in todo]
        rows=[j.result() for j in jobs]
    data={"status":"PASS","jar_sha256":sha(jar),"comparisons":rows,"diagnostics":controls(root,jar),
          "numeric_values":sum(sum(r["artist_scalars"].values()) for r in rows),
          "identical_pngs":len(rows),"max_absolute_error":max(r["max_abs_error"] for r in rows)}
    (root/"ORIGINAL-COMPARISON.json").write_text(json.dumps(data,indent=2)+"\n")
if __name__=="__main__":
    main()
