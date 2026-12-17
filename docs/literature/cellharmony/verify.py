"""Compare prepared-profile matching with AltAnalyze 2.1.4.4 cellHarmony numerical code."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import tempfile
import textwrap
import warnings
from pathlib import Path

import numpy as np
import scipy
from scipy import sparse, stats

COMMIT = "64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498"
HASHES = {
    "cluster_corr.py": "c3e97903865343a4a874b414199842976a64db94dd4736308d2df206fc7697b6",
    "cell_collection.py": "7e53e534b21152c8ffae04bceadaa255c05227ace390ce9199255999b2c6c8ae",
    "LineageProfilerIterate.py": "a6a46ab8f400298454c7746d8d899ea76ab612a215f3454ec743b75c00bbd949",
    "statistics.py": "7710dc9fccd47091944f2d80f922c07737ed572108d5948d7055f7e667a041a5",
}

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def upstream(source):
    for name, expected in HASHES.items():
        if sha(source / name) != expected:
            raise ValueError("Check the pinned AltAnalyze source for " + name)

    def block(name, first, last):
        lines = (source / name).read_bytes().decode("latin1").splitlines()
        return "\n".join(lines[first-1:last]) + "\n"

    # Use original sparse CellCollection methods. Exclude file import and graph construction.
    env = dict(np=np, sparse=sparse, stats=stats, math=math, time=__import__("time"))
    cell = "cell_collection.py"
    # Modern scipy.stats.pearsonr needs an ndarray to support keepdims. Preserve the (genes, 1) shape.
    exec("class CellCollection:\n" + block(cell,276,314).replace(".todense()", ".toarray()") + block(cell,330,345),env)
    # Python 2 keys() returns an indexable list.
    exec(block("cluster_corr.py",218,245).replace("collection_dict.keys()", "list(collection_dict.keys())"),env)
    exec("def align(ref_partition, query_partition, min_cluster_correlation=-1):\n    startT=time.time()\n"
         + block("cluster_corr.py",70,95),env)
    # Recover original mean, Pearson, pooled top-two z scaling and single-model winner ranking.
    lineage = "LineageProfilerIterate.py"
    env.update(correlate_to_tissue_specific="no", pearson_list={}, tissue_comparison_scores={},
               scipy=np, warnings=warnings)
    exec(block("statistics.py",393,396),env)
    expr = block(lineage,1607,1661) + block(lineage,1688,1690) + block(lineage,1718,1789)
    # Only the legacy diagnostic print expressions need Python 3 syntax.
    expr = expr.replace("print len(tissue_expression_list), len(sample_expression_list)",
                        "print(len(tissue_expression_list), len(sample_expression_list))")
    expr = expr.replace("print 'Error1:',tissue, sample, r, p;", "print('Error1:',tissue, sample, r, p);")
    expr = expr.replace('print "Program Error!!!', 'print("Program Error!!!').replace('sample names)"', 'sample names)")')
    expr = expr.replace("print tissue, sample, r, p;", "print(tissue, sample, r, p);")
    exec(expr,env)
    exec("def classify(class_scores_refs):\n"+textwrap.indent(textwrap.dedent(block(lineage,616,617)),"    ")
         +"    return call\n",env)
    return env

def partition(rows, env):
    groups = {}
    for name,key,label,x in rows:
        groups.setdefault(key,[]).append((name,x))
    result = {}
    for key, subset in groups.items():
        c = env["CellCollection"]()
        c._barcodes = [name for name,_ in subset]
        c._matrix = sparse.csc_matrix(np.asarray([x for _,x in subset]).T)
        result[key] = c
    return result

def fixture():
    rng = np.random.default_rng(11549055)
    reference, query = [], []
    # Same population count as R006, synthetic independent profiles throughout.
    levels = rng.lognormal(0,0.8,(89,48))
    for i, center in enumerate(levels):
        for j in range(3):
            reference.append((f"ref{i}_{j}",f"refP{i//3}",f"group{i}",center*rng.uniform(.85,1.15,48)))
        for j in range(11 if i%7==0 else 2):
            value = center*rng.uniform(.7,1.3,48)
            if i%9==0 and j==1:
                value = rng.lognormal(0,1,48)
            query.append((f"q{i}_{j}",f"qP{i//3}",f"patient{i%13}",value))
    return reference, query

def write(path, rows, reference):
    order = list(range(48))
    if not reference:
        order.reverse()
    with path.open("w",encoding="utf-8",newline="") as f:
        wr=csv.writer(f,delimiter="\t",lineterminator="\n")
        wr.writerow(["cell","partition","group" if reference else "sample"]+[f"g{i}" for i in order])
        for cell,part,label,values in rows:
            wr.writerow([cell,part,label]+[str(values[i]) for i in order])

def read(file):
    with file.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def centroid_scores(ref, query, env):
    by_group={}
    for _,_,group,x in ref:
        by_group.setdefault(group,[]).append(x)
    vectors={group:[env["avg"](x) for x in zip(*rows)] for group,rows in by_group.items()}
    env["PearsonCorrelationAnalysis"]({k:x for k,_,_,x in query},vectors)
    assert len(env["tissue_comparison_scores"]) == 89
    env["replacePearsonPvalueWithZscore"]()
    scores={}
    for key, values in env["tissue_comparison_scores"].items():
        assert len(values) == len(query)
        for raw,_,z,name in values:
            scores.setdefault(name,{})[key]=(raw,z)
    return scores

def verify(args, root):
    env=upstream(args.source)
    ref, query = fixture()
    write(root/"reference.tsv",ref,True)
    write(root/"query.tsv",query,False)
    labels={k:g for k,_,g,_ in ref}
    expected,_=env["align"](partition(ref,env),partition(query,env))
    assert len(expected)==len(query)
    scores=centroid_scores(ref,query,env)
    result=dict(jar_sha256=sha(args.jar),source_commit=COMMIT,source_sha256=HASHES,
                versions={"numpy":np.__version__,"scipy":scipy.__version__},
                synthetic=dict(reference_cells=len(ref),query_cells=len(query),populations=89,samples=13,markers=48))
    def run(mode,dest,query_file="query.tsv",code=0):
        cmd=[args.java,"-jar",args.jar,"cellharmony","match","--reference","reference.tsv","--query",query_file,
             "--mode",mode,"--cutoff","0.4","--out",dest,"--no-config","--no-log"]
        p=subprocess.run(cmd,cwd=root,capture_output=True,timeout=120)
        if p.returncode != code:
            raise RuntimeError((p.returncode,p.stderr[-800:]))
        assert json.loads((root/dest/"analysis-status.json").read_text())["exit_code"]==code
        if code:
            assert ("SKIP3" if code==3 else "FAIL2") in (root/dest/"WARNINGS.md").read_text()
            assert not list((root/dest).glob("*.tsv"))
    for mode in ["community","centroid"]:
        run(mode,mode)
        rows=read(root/mode/"matches.tsv")
        assert len(rows)==len(query)
        errors=[]
        strata={}
        labels_out=[]
        for (name,partition_id,sample,x),row in zip(query,rows):
            assert row["cell"]==name and row["sample"]==sample and row["query_partition"]==partition_id
            if mode=="community":
                match=expected[name]
                assert row["reference"]==match["barcode"] and row["ref_partition"]==match["ref_partition"]
                group=labels[match["barcode"]]
                r=match["correlation"]
            else:
                best=max(z for _,z in scores[name].values())
                group=env["classify"]([(int(z==best),g) for g,(_,z) in scores[name].items()])
                r=scores[name][group][0]
            assert row["group"]==group
            assert row["accepted"]==str(r>=0.4).lower()
            errors.append(abs(float(row["correlation"])-r))
            if r>=0.4:
                labels_out.append(dict(cell=name,group=group))
                strata.setdefault((sample,group),[]).append(x)
        assert read(root/mode/"assigned.tsv")==labels_out
        means=read(root/mode/"means.tsv")
        assert len(means)==sum(len(values)>=10 for values in strata.values())>0
        for row in means:
            vals=strata[row["sample"],row["group"]]
            assert len(vals)==int(row["cells"])>=10
            np.testing.assert_allclose([float(row[f"g{i}"]) for i in range(48)],np.mean(vals,axis=0),atol=1e-12,rtol=0)
        if mode=="centroid":
            comparisons=read(root/mode/"centroid-scores.tsv")
            assert len(comparisons)==len(query)*89
            for row in comparisons:
                errors.append(abs(float(row["correlation"])-scores[row["cell"]][row["group"]][0]))
        assert all(e < 1e-12 for e in errors)
        result[mode] = dict(matched_cells=len(rows),accepted=len(labels_out),eligible_groups=len(means),
                            compared_correlations=len(errors),max_error=float(max(errors)))
    run("community","missing","absent.tsv",3)
    run("community","invalid","reference.tsv",2)
    result["exit_checks"]=dict(missing=3,invalid=2)
    return result

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java",default="java")
    for option in ("jar","source","out"):
        p.add_argument("--"+option,type=lambda path: Path(path).resolve(),required=True)
    args=p.parse_args()
    with tempfile.TemporaryDirectory(prefix="cellharmony-") as d:
        report=verify(args,Path(d))
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2,sort_keys=True)
        f.write("\n")
    print(report)
