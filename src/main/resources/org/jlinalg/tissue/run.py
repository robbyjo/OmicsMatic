"""Run a verified original TISSUE conformal calibration and optional multiple-imputation test."""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
from pathlib import Path
import random
import sys
import traceback
import warnings

PINS={"p009":("2f19c70397c61db5f971613fd0cb70af6c3b14bfd0fc40e605fd20d777c19be8","c21aab6326bb4cd4c1d510625448bd83b714d05fffcd5e53883a75cbc69a5d6c"),
      "1.0.1":("6ef87e6c7da45be13317839deb6e7565046b8a406c480d66118e10d5fb121322","d8be79ddf2b41682adb9a74c172c8745469ccaa1a03b3061f7b731a4c339d539")}
class Invalid(Exception):pass
class Unavailable(Exception):pass

def check(ok,msg):
    if not ok:raise Invalid(msg)

def open_text(path):
    return gzip.open(path,"rt",encoding="utf-8-sig",newline="") if str(path).endswith(".gz") else open(path,encoding="utf-8-sig",newline="")

def read_table(path):
    import pandas as pd
    with open_text(path) as f:
        header=next(csv.reader(f,delimiter="\t"),[])
    check(len(header)>=2 and header[0]=="cell_id" and all(h.strip() for h in header) and len(header)==len(set(header)),"Use a cell_id column and unique, nonempty headers")
    with warnings.catch_warnings():
        warnings.simplefilter("error",pd.errors.ParserWarning)
        return pd.read_csv(path,sep="\t",dtype=str,keep_default_na=False,index_col=False,encoding="utf-8-sig")

def keyed(path,index=None,numeric=True):
    import numpy as np
    df=read_table(path).set_index("cell_id")
    check(len(df)>0 and df.index.is_unique and all(x.strip() for x in df.index),"Every cell ID must be nonempty and unique in each matrix")
    if index is not None:
        check(set(df.index)==set(index),"Cell IDs disagree across inputs. Supply exactly the same cells and distinct keys")
        df=df.loc[index]
    if numeric:
        try:df=df.astype(float)
        except ValueError as e:raise Invalid("Provide finite numeric expression, coordinates and group IDs") from e
        check(np.isfinite(df.to_numpy()).all(),"Supply complete finite inputs. Inspect missing or infinite expression, coordinates or group IDs")
    return df

def boolarg(value):
    if value.lower() not in ("true","false"):raise argparse.ArgumentTypeError("use true or false")
    return value.lower()=="true"

def integer(x):
    if x=="auto":return x
    v=int(x)
    if v<=0:raise argparse.ArgumentTypeError("use auto or a positive group count")
    return v

def main(a):
    for name,digest in zip(["main.py","downstream.py"],PINS[a.release]):
        p=Path(a.source)/"tissue"/name
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:raise Unavailable("Restore original TISSUE --release "+a.release+" sources and select the matching --source root")
    sys.path.insert(0,str(Path(a.source).resolve()))
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scipy.sparse as sparse
    from tissue import main as tm,downstream as down
    check(0<a.alpha<1,"Set --alpha strictly between zero and one")
    check(0<=a.seed<=4294967295,"Set --seed to an unsigned 32-bit integer")
    check(all(n is None or n>=0 for n in [a.n_pc,a.n_pc2,a.weight_n_pc]),"PCA dimensions must be nonnegative; zero disables projection")
    check(a.neighbors>0 and (a.radius is None or np.isfinite(a.radius) and a.radius>0),"Use positive --neighbors and a finite positive --radius")
    check(a.conditions is None or a.n_imputations>=2,"Multiple-imputation testing requires at least two imputations")
    with open_text(a.calibration_genes) as f:cal=[line.rstrip("\r\n") for line in f if line.strip()]
    obs=keyed(a.observed);pred=keyed(a.predicted,obs.index)
    check(bool(cal) and len(cal)==len(set(cal)) and set(cal)<=set(pred.columns)&set(obs.columns),"Supply distinct calibration genes found in both observed and predicted matrices")
    adata=ad.AnnData(obs.to_numpy(),obs=pd.DataFrame(index=obs.index),var=pd.DataFrame(index=obs.columns),dtype=np.float64)
    key="input_predicted_expression";adata.obsm[key]=pred
    np.random.seed(a.seed);random.seed(a.seed);notes=[]
    if a.coordinates:
        xy=keyed(a.coordinates,obs.index);check(list(xy.columns)==["x","y"],"Coordinates require cell_id,x,y")
        check(a.graph_method not in ("fixed","fixed_radius") or a.neighbors<len(xy),"Set --neighbors smaller than the number of spatial cells")
        adata.obsm["spatial"]=xy.to_numpy()
        tm.build_spatial_graph(adata,method=a.graph_method,radius=a.radius,n_neighbors=a.neighbors,set_diag=True)
    else:
        edges=read_table(a.graph);check(list(edges.columns)==["cell_id","neighbor","weight"] and not edges.duplicated(["cell_id","neighbor"]).any(),"Directed edges require unique cell_id,neighbor pairs and a positive weight")
        ri=obs.index.get_indexer(edges.cell_id);ci=obs.index.get_indexer(edges.neighbor)
        check((ri>=0).all() and (ci>=0).all(),"Every edge vertex must match an observed cell ID")
        try:w=edges.weight.to_numpy(dtype=float)
        except ValueError as e:raise Invalid("Graph weights must be positive and finite") from e
        check(np.isfinite(w).all() and (w>0).all(),"Graph weights must be positive and finite")
        adata.obsp["spatial_connectivities"]=sparse.csr_matrix((w,(ri,ci)),shape=(len(obs),len(obs)))
    graph=adata.obsp["spatial_connectivities"].tocsr();graph.eliminate_zeros();graph.sort_indices();adata.obsp["spatial_connectivities"]=graph
    check((graph.diagonal()>0).all(),"Each spatial cell requires a positive self-edge in the directed graph")
    isolated=int(np.count_nonzero(np.diff(graph.indptr)==1))
    if isolated:notes.append(f"{isolated} cells have only a self-edge. Inspect neighborhood support before interpreting uncertainty.")
    edge=graph.tocoo()
    pd.DataFrame(dict(cell_id=obs.index[edge.row],neighbor=obs.index[edge.col],weight=edge.data)).to_csv("graph.tsv",sep="\t",index=False)
    weight=a.weight or ("uniform" if a.release=="p009" else "exp_cos")
    common=dict(weight=weight,add_one=a.add_one,grouping_method="kmeans_gene_cell",k=a.k,k2=a.k2,n_pc=a.n_pc or None,n_pc2=a.n_pc2 or None)
    if a.groups or a.grouping=="none":common.update(k=1,k2=1,n_pc=None,n_pc2=None)
    if a.release=="p009":common["mean_normalized"]=a.mean_normalized
    else:common["weight_n_pc"]=a.weight_n_pc or None
    with warnings.catch_warnings(record=True) as events:
        warnings.simplefilter("always",RuntimeWarning)
        tm.conformalize_spatial_uncertainty(adata,key,calib_genes=cal,**common)
        if a.groups:
            groups=keyed(a.groups,obs.index)
            check(set(groups.columns)==set(pred.columns),"Precomputed groups must cover every predicted gene")
            g=groups[pred.columns].to_numpy()
            check((g==np.floor(g)).all() and (g>=0).all(),"Precomputed groups must be nonnegative integer labels")
            adata.obsm[key+"_groups"]=g
        score_sets=tm.conformalize_prediction_interval(adata,key,calib_genes=cal,alpha_level=a.alpha,symmetric=a.symmetric,return_scores_dict=True)
        fallback=0
        for label,v in score_sets.items():
            if label=="nan":continue
            if a.symmetric:fallback+=int(len(v)<100)
            else:fallback+=int(any(np.count_nonzero(~np.isnan(s))<100 for s in v))
        if fallback:notes.append(f"Original TISSUE used pooled calibration scores for {fallback} group(s) below its 100-observation threshold. Review group sizes.")
        for out,suffix in [("variability","_uncertainty"),("scores","_score"),("residuals","_error"),("groups","_groups"),("lower","_lo"),("upper","_hi")]:
            cols=cal if out in ("scores","residuals") else pred.columns
            arr=np.asarray(adata.obsm[key+suffix])
            check(arr.shape==(len(obs),len(cols)),"Original TISSUE returned an unexpected result shape. Inspect caller.log")
            invalid=int(np.count_nonzero(~np.isfinite(arr)))
            if invalid:notes.append(f"{out}.tsv contains {invalid} nonfinite source values. Inspect calibration coverage, tail counts and variability before using these results.")
            pd.DataFrame(arr,index=obs.index,columns=cols).to_csv(out+".tsv",sep="\t",index_label="cell_id",na_rep="NA")
        if a.conditions:
            c=keyed(a.conditions,obs.index,numeric=False);check(list(c.columns)==["condition"],"Conditions require cell_id,condition")
            check(a.group1!=a.group2 and all((c.condition==g).sum()>=2 for g in [a.group1,a.group2]),"Provide two distinct conditions with at least two cells each")
            adata.obs["condition"]=c.condition
            keys=down.multiple_imputation_testing(adata,key,cal,"condition",test="ttest",n_imputations=a.n_imputations,group1=a.group1,group2=a.group2,symmetric=a.mi_symmetric,return_keys=True)
            check(bool(keys),"The original multiple-imputation test returned no statistics. Check condition groups")
            result=pd.DataFrame({k:np.asarray(adata.uns[k]).reshape(-1) for k in keys},index=pred.columns)
            missing=int(np.count_nonzero(~np.isfinite(result.to_numpy())))
            if missing:notes.append(f"mi.tsv contains {missing} nonfinite source values. Check group replication and the calibration score distribution.")
            result.to_csv("mi.tsv",sep="\t",index_label="gene",na_rep="NA")
        num=sum(issubclass(w.category,RuntimeWarning) for w in events)
        for w in events:sys.stderr.write(warnings.formatwarning(w.message,w.category,w.filename,w.lineno))
        if num:notes.append(f"Original TISSUE emitted {num} numerical runtime warning(s). Inspect the private caller.log and interval coverage.")
    from tissue import __version__
    with open("runtime.tsv","w") as f:
        f.write("component\tversion\ntissue-sc\t"+__version__+"\nrelease\t"+a.release+"\n")
        for pkg in ["numpy","pandas","scipy","scikit-learn","squidpy","scanpy","anndata"]:f.write(pkg+"\t"+importlib.metadata.version(pkg)+"\n")
    Path("warnings.txt").write_text("\n".join(notes))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ["observed","predicted","coordinates","graph","groups","calibration-genes","source","release","conditions","group1","group2"]:p.add_argument("--"+key)
    p.add_argument("--weight",choices=["uniform","exp_cos","spatial_connectivities"]);p.add_argument("--grouping",default="kmeans_gene_cell",choices=["none","kmeans_gene_cell"])
    p.add_argument("--graph-method",default="fixed_radius",choices=["fixed_radius","fixed","radius","delaunay","delaunay_radius"])
    for key in ["k","k2"]:p.add_argument("--"+key,type=integer,default=4 if key=="k" else 2)
    for key,default in [("neighbors",15),("n-pc",None),("n-pc2",None),("weight-n-pc",10),("seed",0),("n-imputations",100)]:p.add_argument("--"+key,type=int,default=default)
    for key,default in [("symmetric",True),("mi-symmetric",False),("add-one",True),("mean-normalized",False)]:p.add_argument("--"+key,type=boolarg,default=default)
    p.add_argument("--alpha",type=float,default=.33);p.add_argument("--radius",type=float)
    try:main(p.parse_args())
    except (Unavailable,ImportError) as e:
        traceback.print_exc();Path("diagnosis.txt").write_text(str(e) if isinstance(e,Unavailable) else "Install the pinned TISSUE CPU dependencies, verify imports of tissue.main and tissue.downstream and set --python");sys.exit(3)
    except Exception as e:
        traceback.print_exc();Path("diagnosis.txt").write_text(str(e) if isinstance(e,Invalid) else "Original TISSUE failed. Inspect caller.log. Check graph support, PCA dimensions, normalized predictions, the calibration score tails and requested group sizes");sys.exit(2)
