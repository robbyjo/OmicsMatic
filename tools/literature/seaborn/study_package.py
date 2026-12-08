"""Check final packaged figures against published-study coordinates and original Seaborn artists."""
import argparse,json,subprocess,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import seaborn as sns

def run(root,jar):
    sha=hashlib.sha256(jar.read_bytes()).hexdigest()
    assert sha=="37651b8c8a10113381214e52fc6fcbf2ba3b8491e5477d7023595ce84e91c20b"
    assert sns.__version__=="0.11.1"
    out=root/"qualified";out.mkdir()
    def java(name,args):
        dst=out/name
        subprocess.run(["java","-Xmx2g","-jar",str(jar),"seaborn",*map(str,args),"--out",str(dst)],check=True)
        return dst
    inp=root/"P072/P072-genomewide-qq.tsv"
    opts=["--input",inp,"--x","expected","--y","observed","--hue","method"]
    na=java("P072-native",["qqplot",*opts])
    orig=java("P072-original",["original","--kind","qq","--release","0.11.2",*opts])
    src=pd.read_csv(inp,sep="\t");n=pd.read_csv(na/"points.tsv",sep="\t")
    origfile=next(orig.rglob("points.tsv"));o=pd.read_csv(origfile,sep="\t")
    assert set(src.method)==set(n.group)==set(o.group)
    delta=0.;series={}
    for g,grp in src.groupby("method",sort=False):
        ref=grp[["expected","observed"]].to_numpy()
        for fam,cols in [(n,["x","y"]),(o,["x","y"])]:
            vals=fam[fam.group==g][cols].to_numpy();assert vals.shape==ref.shape
            delta=max(delta,float(np.max(np.abs(ref-vals))))
        series[g]=len(grp)
    assert delta<1e-12
    p157={}
    for label,origdata in [("count","color"),("percent","printed")]:
        ref=pd.read_csv(root/("P157/P157-S13-"+origdata+".tsv"),sep="\t",index_col=0)
        annotations=pd.read_csv(root/("P157/P157-S13-"+("counts" if label=="count" else "printed")+".tsv"),sep="\t",index_col=0)
        data=np.log10(ref) if label=="count" else ref
        source=out/("P157-"+label+".tsv");data.to_csv(source,sep="\t")
        dst=java("P157-"+label,["heatmap","--input",source,"--cmap","viridis"])
        numeric=pd.read_csv(dst/"matrix.tsv",sep="\t",index_col=0)
        assert np.array_equal(ref.columns,numeric.columns) and np.array_equal(ref.index,numeric.index)
        error=float(np.max(np.abs(data.values-numeric.values)));assert error<1e-12
        fig,ax=plt.subplots(figsize=(6,6));k=dict(norm=LogNorm()) if label=="count" else {}
        sns.heatmap(ref,annot=annotations,fmt="d" if label=="count" else ".1f",square=True,linewidths=.5,cmap="viridis",ax=ax,**k)
        fig.canvas.draw();rgba=np.rint(ax.collections[0].get_facecolors()[:,:3]*255).astype(int).reshape(5,5,3)
        exact=[x.get_text() for x in ax.texts];assert len(exact)==25
        fig.savefig(out/("P157-original-"+label+".png"));plt.close(fig)
        im=np.array(Image.open(dst/"heatmap.png").convert("RGB"));h,w=im.shape[:2]
        x=np.rint(28+(np.arange(5)+.5)*(w-min(180,w//4)-28)/5).astype(int)
        y=np.rint(14+(np.arange(5)+.5)*(h-min(150,h//5)-14)/5).astype(int)
        diff=int(np.max(np.abs(im[y[:,None],x].astype(int)-rgba)));assert diff<=1
        p157[label]=dict(matrix_cells=25,matrix_max_abs_error=error,original_annotations=len(exact),max_color_channel_error=diff,
            raw_text_overlay_native=False,source_transform="log10(count+1) before native linear colour normalization" if label=="count" else "one-decimal percentages from source column normalization")
    result=dict(status="PASS",jar_sha256=sha,P072=dict(source_GWAS="GCST90275127",rendered_coordinates=series,max_abs_error=delta,
        native_and_original_0_11_2=True,scope="Complete public summary statistics; thinned QQ display using independently specified positions."),
        P157=p157)
    (root/"STUDY-PACKAGE.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);a=p.parse_args();run(a.root.resolve(),a.jar.resolve())
