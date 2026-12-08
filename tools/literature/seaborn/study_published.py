"""Bind printed KDE paths, reconstructed full-table PCA, and all six paper-level qualifications."""
import argparse,collections,json,subprocess,sys
from pathlib import Path
import numpy as np
import pandas as pd
from study_associations import digest
COLORS={(.986,.685,.091):"old",(.575,.374,.147):"middle",(.492,.348,.647):"young"}
NAMES=["Neuron-excitatory","Neuron-MSN","Astrocyte","Microglia","Oligodendrocyte","OPC","Endothelial","Pericyte","VSMC","Ependymal","Neuroblast","NSC","Macrophage","T cell"]
def curves(file):
    import pymupdf
    draw=pymupdf.open(file)[3].get_drawings()
    results={}
    for lab,lo,hi,expected in [("2d",290,382,42),("2e",400,490,28)]:
        groups=collections.defaultdict(list)
        for d in draw:
            r=d["rect"];col=d["color"]
            if not (d["type"]=="s" and col and lo<r.y0<hi and len(d["items"])>=5 and r.width>6 and r.height>2):continue
            rgb=tuple(round(x,3) for x in col)
            if rgb not in COLORS:continue
            assert all(seg[0]=="l" for seg in d["items"])
            xy=[d["items"][0][1]]+[seg[2] for seg in d["items"]]
            pt=min(xy,key=lambda p:p.y)
            groups[COLORS[rgb]].append((r.x0,r.y1,float(pt.x),len(xy)))
        assert sum(map(len,groups.values()))==expected
        modes={}
        for cohort,entries in groups.items():
            assert len(entries)==14
            rows=[sorted(entries[:7]),sorted(entries[7:])]
            assert max(x[1] for x in rows[0])<min(x[1] for x in rows[1])
            for name,entry in zip(NAMES,rows[0]+rows[1]):modes.setdefault(name,{})[cohort]={"peak_page_x":entry[2],"vertices":entry[3]}
        results[lab]=dict(curves=expected,cell_types=len(modes),old_mode_right_of_young=sum(x["old"]["peak_page_x"]>x["young"]["peak_page_x"] for x in modes.values()),modes=modes)
    return results
def main(root,jar,pm):
    sys.path.insert(0,str(pm))
    package_file=root/"STUDY-PACKAGE.json";pts=json.loads(package_file.read_bytes())
    assert digest(jar)==pts["jar_sha256"]
    source=root/"P014/P014-pca-all.tsv";base=root/"qualified"
    args=["--input",source,"--x","PC1","--y","PC2","--hue","group"]
    results={}
    for tag,cmd in [("native",["scatterplot"]),("original",["original","--kind","scatter","--release","0.12.2"])]:
        out=base/("P014-full-"+tag)
        subprocess.run(["java","-jar",str(jar),"seaborn",*cmd,*map(str,args),"--out",str(out)],check=True)
        ref=pd.read_csv(source,sep="\t");v=pd.read_csv(next(out.rglob("points.tsv")),sep="\t")
        err=max(np.max(np.abs(ref.loc[ref.group==g,["PC1","PC2"]].values-v.loc[v.group==g,["x","y"]].values)) for g in set(ref.group))
        assert len(ref)==len(v)==24 and err<1e-12
        results[tag]=dict(points=24,max_abs_error=float(err))
    pts["P014"]=dict(full_metabolites=5818,scope="calibrated Fig S8 positions",source_sha256=digest(source),profiles=results)
    package_file.write_text(json.dumps(pts,indent=2)+"\n")
    def read(p):return json.loads((root/p).read_bytes())
    p009=read("P009/mouse-figure.json");p009["composition_source"]=read("P009/P009-metadata.json");p009["printed_density"]=curves(next((root/"P009").glob("*.pdf")))
    out=dict(status="PASS",P009=p009,P014=read("P014/fossil-figure.json"),P072=read("P072/gwas-figure.json"),P157=read("P157/human-heatmap.json"),
        P174=dict(regions=598,groups=2,variant_carriers=13,control_samples=16,loss_of_function_samples=4,missense_samples=9,dendrogram_branch_leaf_counts=[8,21],study_matrix_scope="Public case/control group means. Original individual-level complete clustering matrix was unavailable.",see="HEATMAP-COMPARISON.json and BWA-meth P174 archive"),
        P250=read("P250/milton-figures.json"))
    (root/"STUDY-FIGURES.json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("--pymupdf",type=Path,required=True);a=p.parse_args()
    main(a.root.resolve(),a.jar.resolve(),a.pymupdf.resolve())
