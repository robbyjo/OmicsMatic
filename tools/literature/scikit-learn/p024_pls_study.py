"""Recheck the published PsychAD immune-cell PLS comparison and run independent donor-expression refits.

Input files come from the PsychADxD 7_trajectory release and the Nature supplementary files.
Only aggregate results are intended for publication. Work directories retain row-level scientific output.
"""
import argparse
import csv
from contextlib import contextmanager
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile

import h5py
import numpy as np
from scipy.stats import pearsonr
from sklearn.cross_decomposition import PLSRegression
from threadpoolctl import threadpool_limits


TARGETS = ("BRAAK_AD", "Dementia")
VERS = "1.3.0"
PDF_ARCHIVE = "41586_2025_9573_MOESM1_ESM.zip"
CSV_ARCHIVE = "41586_2025_9573_MOESM4_ESM.zip"


def read(ds):
    if isinstance(ds, h5py.Group):
        categories = ds["categories"].asstr()[:]
        codes = ds["codes"][:]
        if (codes < 0).any():
            raise ValueError("Unexpected missing category")
        return categories[codes]
    return ds.asstr()[:] if ds.dtype.kind in ("O", "S") else ds[:]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def save(path, obj):
    content = json.dumps(obj, indent=2, allow_nan=False) + "\n"
    with path.open("x", encoding="utf8") as writer:
        writer.write(content)


def balanced(y, pred):
    return float(((pred[y == 0] < .5).mean() + (pred[y == 1] >= .5).mean()) / 2)


def correlation(a, b):
    return float(pearsonr(a, b).statistic)


def data(src):
    with h5py.File(src / "Immune.h5ad") as nn, h5py.File(src / "ImmunePLS.h5ad") as pls:
        du, nu = pls["uns"], nn["uns"]
        for key in ["donor_gene_means", "donors", "donor_cell_count", *["donor_" + k for k in TARGETS]]:
            if not np.array_equal(read(du[key]), read(nu[key])):
                raise ValueError("Model input difference in " + key)
        donors = read(du["donors"])
        if len(set(donors)) != len(donors):
            raise ValueError("Repeated donor label")
        genes = read(nu["gene_name"])
        x = read(du["donor_gene_means"])
        if x.shape != (len(donors), len(genes)) or not np.isfinite(x).all():
            raise ValueError("Invalid released donor means")
        y = np.column_stack([read(du["donor_"+k]) for k in TARGETS])
        counts = read(du["donor_cell_count"])
    return donors, genes, x, y, counts


@contextmanager
def public_member(src, archive, suffix, filename):
    """Accept the byte-identical extracted public member or read it from its original publisher ZIP."""
    extracted = src / filename
    if extracted.exists():
        with extracted.open("rb") as stream:
            yield stream
        return
    with zipfile.ZipFile(src / archive) as z:
        name, = [n for n in z.namelist() if n.endswith(suffix) and "__MACOSX" not in n]
        with z.open(name) as stream:
            yield stream


def read_bars(src):
    import fitz
    with public_member(src,PDF_ARCHIVE,"/PsychAD_Supplementary_F15_v1.pdf","published-S15.pdf") as stream:
        pdf = stream.read()
    with fitz.open(stream=pdf,filetype="pdf") as doc:
        page = doc[0]
        rectangles = []
        for shape in page.get_drawings():
            r = shape["rect"]
            if shape.get("fill") and len(shape["items"]) == 1 and shape["items"][0][0] == "re" and 11.3 < r.width < 11.5 and 250 < r.y1 < 255:
                rectangles.append((r.x0,r.y0,r.y1))
        if len(rectangles) != 4:
            raise ValueError("Supplementary Figure 15 vector bars changed")
        rectangles.sort()
        # Left axis is accuracy .5-.72; the right is Pearson r 0-.6. Cross-check both tick spacings.
        words=page.get_text("words")
        def tick_scale(xmin,xmax,v1,v2):
            def y(v):
                tick, = [item for item in words if xmin < item[0] < xmax and item[4] == v and item[1] < 260]
                return tick[1]
            return (float(v2)-float(v1))/(y(v1)-y(v2))
        left=tick_scale(185,190,"0.5","0.7")
        right=tick_scale(265,270,"0.0","0.6")
        heights=[(.5+left*(bottom-top) if i%2==0 else right*(bottom-top)) for i,(_,top,bottom) in enumerate(rectangles)]
        labels=[w[4] for w in words if w[4].startswith("R=")]
        return dict(pdf_sha256=hashlib.sha256(pdf).hexdigest(), printed_correlations=labels,
                    neural_network=dict(balanced_accuracy=heights[0],braak_r=heights[1]),
                    pls=dict(balanced_accuracy=heights[2],braak_r=heights[3]))



def pathways(src):
    """Recalculate the four Supplementary Figure 15c paired contrasts and the top pathway ranking."""
    from scipy.stats import wilcoxon
    names=[model+"_"+outcome+"_early.csv" for model in ["Immune","ImmunePLS"] for outcome in ["braak","resilience"]]
    with zipfile.ZipFile(src/"zenith_output_early_late.zip") as z:
        tables=[]
        for name in names:
            with z.open("zenith_output_early_late/"+name) as member:
                t={}
                for row in csv.DictReader(io.TextIOWrapper(member,encoding="utf8")):
                    key=row[""]
                    if key in t:raise ValueError("Non-unique pathway in "+name)
                    t[key]=(float(row["delta"])/float(row["se"]),float(row["FDR"]))
                tables.append(t)
    allkeys=set.union(*(set(t) for t in tables))
    good=sorted(k for k in allkeys if any(k in t and t[k][1]<.05 for t in tables))
    if any(k not in t for k in good for t in tables):raise ValueError("Missing matched significant pathway")
    z=np.array([[t[k][0] for t in tables] for k in good])
    output={}
    for a,b in [(1,1),(-1,-1),(1,-1),(-1,1)]:
        mask=(a*z[:,0]>0)&(b*z[:,1]>0)
        diff=z[mask,0]-z[mask,2]
        output[f"braak_{a}_resilience_{b}"]=dict(pathways=int(mask.sum()),mean_network_minus_pls=float(diff.mean()),
                                                    paired_wilcoxon_p=float(wilcoxon(diff).pvalue))
    indices=np.argsort(z[:,0]-z[:,2])[::-1][:10]
    return dict(reference_sha256=sha(src/"zenith_output_early_late.zip"), union_of_tables=len(allkeys),
                any_fdr_below_0_05=len(good), sign_groups=output,
                largest_signed_network_minus_pls=[dict(pathway=good[i],network_braak_z=float(z[i,0]),pls_braak_z=float(z[i,2])) for i in indices])

def released(src, dest):
    donors, genes, x, y, counts = data(src)
    refs = read_bars(src)
    rng = np.random.RandomState(42)
    summary = dict(donors=len(donors), expression_gene_columns=len(genes), distinct_gene_names=len(set(genes)),
                   published_figure_geometry=refs, bootstrap_repeats=500, verification_seed=42, models={})
    for name, filename in [("neural_network","Immune.h5ad"),("pls","ImmunePLS.h5ad")]:
        with h5py.File(src / filename) as h:
            ph = np.column_stack([read(h["uns/donor_pred_"+k]) for k in TARGETS])
            obs_ids = read(h["obs/SubID"])
            uq, codes = np.unique(obs_ids,return_inverse=True)
            if not np.array_equal(uq, donors):
                raise ValueError("Cell and summary donor identifiers differ")
            nc = np.bincount(codes)
            if not np.allclose(nc, counts,rtol=0,atol=2e-6):
                raise ValueError("Released cell totals differ")
            cell_mean = np.column_stack([np.bincount(codes,weights=read(h["obs/pred_"+k]).ravel())/nc for k in TARGETS])
            ib = np.flatnonzero((counts>=5) & (y[:,0]>=0))
            idm = np.flatnonzero((counts>=5) & (y[:,1]>=0))
            bs = []
            for _ in range(500):
                b = rng.choice(ib,len(ib),replace=True)
                d = rng.choice(idm,len(idm),replace=True)
                bs.append([correlation(ph[b,0],y[b,0]),balanced(y[d,1],ph[d,1])])
            boot = np.asarray(bs)
            m = dict(file=filename,sha256=sha(src/filename),cells=len(codes),cell_count_at_least_five=int((counts>=5).sum()),
                     eligible_braak=len(ib),eligible_dementia=len(idm),
                     braak_r=correlation(ph[ib,0],y[ib,0]),balanced_accuracy=balanced(y[idm,1],ph[idm,1]),
                     correlation_of_predictions=correlation(ph[:,0],ph[:,1]),cell_averages_vs_archived_donor_max_abs=np.max(abs(ph-cell_mean),axis=0).tolist(),
                     bootstrap_mean_braak_r_and_balanced_accuracy=boot.mean(axis=0).tolist(),
                     bootstrap_sd_braak_r_and_balanced_accuracy=boot.std(axis=0).tolist())
            m["printed_bar_minus_point_estimate"]={k:refs[name][k]-m[k] for k in ["braak_r","balanced_accuracy"]}
            summary["models"][name]=m
            if name=="neural_network":
                predicted_nn=ph.copy()
    with public_member(src,CSV_ARCHIVE,"Immune_model_predictions.csv","Immune_model_predictions.csv") as raw:
        rows = csv.DictReader(io.TextIOWrapper(raw,encoding="utf8"))
        ix={v:i for i,v in enumerate(donors)}
        n=np.zeros(len(donors),dtype=int); preds=np.zeros((len(donors),2)); agree=0
        for row in rows:
            i=ix[row["SubID"]];n[i]+=1
            preds[i]+=[float(row["pred_"+k]) for k in TARGETS]
            actual=np.array([float(row[k]) if row[k] else np.nan for k in TARGETS])
            agree+=int(np.all(np.where(y[i]>=0,actual==y[i],np.isnan(actual))))
        if not np.array_equal(n,nc) or agree!=int(n.sum()):raise ValueError("Supplementary outcomes or group sizes differ")
    means=preds/n[:,None]
    summary["supplementary_data_1_vs_nn"]=dict(cells=int(n.sum()),exact_outcome_rows=agree,
        matched_donor_counts=len(n),donor_prediction_pearson=[correlation(means[:,k],predicted_nn[:,k]) for k in (0,1)],
        max_abs_donor_prediction=np.max(abs(means-predicted_nn),axis=0).tolist())
    summary["early_stage_pathways"]=pathways(src)
    for name in ("neural_network","pls"):
        m=summary["models"][name]
        m["printed_correlation_at_three_decimals_agrees"] = f"R={m['correlation_of_predictions']:.3f}" in refs["printed_correlations"]
    groups=summary["early_stage_pathways"]["sign_groups"]
    expected=[(-.18,.015),(.27,.039),(.65,2.6e-12),(-.56,2.4e-10)]
    for rec,(effect,p_value) in zip(groups.values(),expected):
        rec["printed_mean_difference"]=effect
        rec["printed_p"]=p_value
        rec["agrees_at_display_precision"]=(round(rec["mean_network_minus_pls"],2)==effect and
            (round(rec["paired_wilcoxon_p"],3) if p_value>=.001 else float(f'{rec["paired_wilcoxon_p"]:.1e}'))==p_value)
    if not all(r["agrees_at_display_precision"] for r in groups.values()):
        raise ValueError("Recomputed pathway contrasts differ from Supplementary Figure 15c")
    refs["rendering"]="Original vector rectangle heights calibrated against each axis tick spacing. The figure plots bootstrap means, and the original resampling seed is unspecified."
    summary["source_method"]="The released cell-level predictions were evaluated before the independent donor-level refits."
    save(dest/"published.json",summary)


def write_table(path, header, labels, rows):
    if path.suffix == ".gz":
        stream = gzip.open(path,"wt",encoding="utf8",newline="",compresslevel=1)
    else:
        stream = path.open("w",encoding="utf8",newline="")
    with stream:
        w=csv.writer(stream,delimiter="\t",lineterminator="\n")
        w.writerow(["sample",*header])
        for label,row in zip(labels,rows):
            w.writerow([label,*row.tolist()])


def refit(args):
    import sklearn
    if sklearn.__version__ != VERS:
        raise ValueError(f"Install scikit-learn {VERS} for this comparison")
    donors, genes, x, y, count=data(args.source)
    good=(count>=5) & np.min(y>=0,axis=1)
    x=np.asarray(x[good],dtype=np.float64)
    y=np.asarray(y[good],dtype=np.float64)
    labels=np.array([f"row-{i+1:03d}" for i in np.flatnonzero(good)])
    # Include the source column index because the archived 17,265 gene names have three duplicate occurrences.
    cols=np.array([f"{i+1}|{g}" for i,g in enumerate(genes)])
    if len(set(cols))!=x.shape[1]:raise ValueError("Duplicate generated feature identifier")
    testfolds=np.array_split(np.random.RandomState(42).permutation(len(y)),20)
    indices=np.arange(len(y))
    predictions=np.full_like(y,np.nan);packaged=np.full_like(y,np.nan)
    records=[]
    if args.jar and args.features == "all":
        # Each source row is encoded once, preserving exact float64 round trips of the archived float32 values.
        # Independent gzip members concatenate into a standard gzip stream in each fold's requested order.
        header = gzip.compress(("sample\t"+"\t".join(cols)+"\n").encode(),compresslevel=1,mtime=0)
        encoded = [gzip.compress((label+"\t"+"\t".join(map(str,row.tolist()))+"\n").encode(),compresslevel=1,mtime=0)
                   for label,row in zip(labels,x)]
    for fold,held in enumerate(testfolds,1):
        held=np.sort(held);train=np.setdiff1d(indices,held,assume_unique=True)
        col=np.arange(x.shape[1])
        if args.features == "top10000":
            # The release provides donor means, not cell prevalence. Rank training-donor means only.
            abundance=x[train].mean(axis=0)
            col=np.sort(np.lexsort((col,-abundance))[:10000])
        a=x[np.ix_(train,col)];b=x[np.ix_(held,col)]
        model=PLSRegression(n_components=10,scale=True,max_iter=500,tol=1e-6)
        model.fit(a,y[train]);expected=model.predict(b)
        predictions[held]=expected
        rec=dict(fold=fold,training=len(train),held_out=len(held),features=len(col),iterations=model.n_iter_,
                 held_indices_sha256=hashlib.sha256(held.astype("<i4").tobytes()).hexdigest())
        if args.jar:
            tmp=args.out/"inputs";tmp.mkdir(exist_ok=True)
            glob=args.out/f"java-fold-{fold:02d}"
            if args.features == "all":
                for filename,subset in [("x.tsv.gz",train),("new.tsv.gz",held)]:
                    with (tmp/filename).open("wb") as stream:
                        stream.write(header)
                        for idx in subset:stream.write(encoded[idx])
            else:
                write_table(tmp/"x.tsv.gz",cols[col],labels[train],a)
                write_table(tmp/"new.tsv.gz",cols[col],labels[held],b)
            write_table(tmp/"y.tsv",TARGETS,labels[train],y[train])
            java=["java","-XX:ActiveProcessorCount=2","-Xmx6g","-jar",str(args.jar.resolve()),"sklearn","pls",
                  "--matrix",str(tmp/"x.tsv.gz"),"--response",str(tmp/"y.tsv"),"--predict",str(tmp/"new.tsv.gz"),
                  "--components","10","--scale","true","--reference-version",VERS,"--out",str(glob),"--no-config","--no-log"]
            result=subprocess.run(java,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            (args.out/f"java-fold-{fold:02d}.log").write_text(result.stdout,encoding="utf8")
            if result.returncode:raise RuntimeError(f"Java failed at fold {fold}; inspect its analysis log")
            with (glob/"predictions.tsv").open(encoding="utf8",newline="") as f:
                rows=csv.DictReader(f,delimiter="\t")
                if rows.fieldnames!=["sample",*TARGETS]:raise ValueError("Changed prediction columns")
                read_rows=list(rows)
                if [r["sample"] for r in read_rows]!=list(labels[held]):raise ValueError("Changed held-out row order")
                got=np.array([[float(r[k]) for k in TARGETS] for r in read_rows])
            packaged[held]=got
            rec["max_abs_prediction_difference"]=np.max(abs(got-expected),axis=0).tolist()
        records.append(rec)
    def metrics(pred):
        if not np.isfinite(pred).all():raise ValueError("Missing held-out prediction")
        return dict(braak_r=correlation(y[:,0],pred[:,0]),dementia_balanced_accuracy=balanced(y[:,1],pred[:,1]),
                    prediction_correlation=correlation(pred[:,0],pred[:,1]))
    write_table(args.out/"observed-predictions.tsv",[*TARGETS,*["sklearn_"+n for n in TARGETS]],labels,np.column_stack([y,predictions]))
    summary=dict(input_sha256=sha(args.source/"ImmunePLS.h5ad"), scikit_learn=sklearn.__version__, numpy=np.__version__,
                 fold_seed=42, donor_count=len(y), clinical_labels_complete=True, minimum_immune_cells=5,
                 features=args.features, upstream_metrics=metrics(predictions),folds=records)
    if args.jar:
        write_table(args.out/"native-predictions.tsv",TARGETS,labels,packaged)
        summary.update(jar_sha256=sha(args.jar),java_metrics=metrics(packaged),max_abs_prediction_difference=np.max(abs(packaged-predictions),axis=0).tolist())
    save(args.out/"refit.json",summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["published","refit"])
    parser.add_argument("--source",type=Path,required=True,help="Directory containing both immune H5AD files and publisher ZIP archives")
    parser.add_argument("--out",type=Path,required=True,help="New scientific result directory")
    parser.add_argument("--features",choices=["all","top10000"],default="all")
    parser.add_argument("--jar",type=Path,help="Also run the packaged Java CLI on the same held-out donors")
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=False)
    with threadpool_limits(limits=1):
        if args.mode=="published":released(args.source,args.out)
        else:refit(args)
