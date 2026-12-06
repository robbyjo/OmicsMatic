"""Compare SnapATAC and the published P153 pair models to packaged interfaces on real and boundary inputs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

import h5py
import numpy as np
from scipy import io, sparse


FIELDS = ("beta", "stde", "zvalue", "Pval", "logPval")
SOURCE = "5fbff5a4d85e0df345f6502e966ec787a8a4c429fd6b88a8772c43fd915cf3ff"


def tsv(path, header, rows):
    with path.open("x", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def exchange(root, name, matrix, cells, features, gene, expression, window, pairs):
    d = root/name
    d.mkdir()
    io.mmwrite(d/"matrix.mtx", sparse.coo_matrix(matrix), symmetry="general")
    tsv(d/"cells.tsv", ["cell"], ((s,) for s in cells))
    tsv(d/"features.tsv", ["feature","chromosome","start","end","strand"], features)
    tsv(d/"expression.tsv", ["cell",gene], reversed(list(zip(cells, expression))))
    tsv(d/"windows.tsv", ["gene","chromosome","start","end","strand"], [(gene,*window)])
    tsv(d/"pairs.tsv", ["gene","feature"], ((gene, f) for f in pairs))


def prepare(root, h5):
    assert hashlib.sha256(h5.read_bytes()).hexdigest() == SOURCE
    root.mkdir()
    with h5py.File(h5) as f:
        h = f["matrix"]
        m = sparse.csc_matrix((h["data"][:],h["indices"][:],h["indptr"][:]),shape=tuple(h["shape"][:])).tocsr()
        meta = h["features"]
        typ, names, intervals = (meta[k].asstr()[:] for k in ("feature_type","name","interval"))
        cells = h["barcodes"].asstr()[:]
        gene_i, = np.where((typ=="Gene Expression") & (names=="MS4A1"))[0]
        chrom, start, end = re.fullmatch(r"([^:]+):(\d+)-(\d+)",intervals[gene_i]).groups()
        center = (int(start)+int(end))//2
        left, right = center-249999, center+250000
        rows, features = [], []
        for i in np.flatnonzero(typ=="Peaks"):
            item = re.fullmatch(r"([^:]+):(\d+)-(\d+)",intervals[i])
            if not item or item[1]!=chrom: continue
            lo, hi = int(item[2])+1, int(item[3])  # 10x BED start to a GRanges closed interval
            if hi>=left and lo<=right:
                rows.append(i)
                features.append((names[i],chrom,lo,hi,"*"))
        counts = m[rows,:].copy()
        counts.data = np.ones_like(counts.data)
        lib = m[typ=="Gene Expression",:].sum(axis=0).A1
        val = np.log1p(m[gene_i,:].toarray()[0]*10000.0/lib)
        assert len(cells)==2711 and len(rows)>5 and np.isfinite(val).all()
        exchange(root,"MS4A1",counts,cells,features,"MS4A1",val,(chrom,left,right,"*"),[v[0] for v in features])
    cells = ["c"+str(i) for i in range(40)]
    x = np.tile(np.arange(10,dtype=float),4)
    data = np.asarray([((np.arange(40)*7)%17)<(3+x), ((np.arange(40)*3)%17)<(12-x),
                       ((np.arange(40)*5)%17)<8, np.zeros(40), np.ones(40)],dtype=float)
    ranges=[("a","chr1",10,12,"+"),("b","chr1",20,30,"*"),("c","chr1",12,19,"-"),
            ("zero","chr1",31,31,"*"),("one","chr2",1,10,"*")]
    def test(name,mat=data,expr=x,window=("chr1",1,30,"+")):
        exchange(root,name,mat,cells,ranges,"G",expr,window,[r[0] for r in ranges])
    test("strand")
    test("singleton-overlap",window=("chr1",10,10,"+"))
    test("singleton-retained",window=("chr1",30,31,"+"))
    test("empty",window=("chrX",1,2,"*"))
    test("constant-expression",expr=np.ones(40))
    test("signed-window",window=("chr1",-200,30,"+"))
    test("fractional",mat=data*.75)
    separated=data.copy();separated[0]=x>=5;separated[1]=x<5;test("separation",mat=separated)
    constant=data.copy();constant[:2]=1;test("all-accessible",mat=constant)
    missing=x.astype(object);missing[3]="NA";test("missing-expression",expr=missing)


def run(cmd, directory):
    directory.mkdir()
    with (directory/"console.log").open("xb") as log:
        code = subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT).returncode
    return code


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compare(reference, observed, case):
    a, b = rows(reference), rows(observed)
    assert [(r["gene"],r["feature"]) for r in a]==[(r["gene"],r["feature"]) for r in b],case
    abs_errors={k:0.0 for k in FIELDS}
    for x,y in zip(a,b):
        for k in FIELDS:
            v,w=float(x[k]),float(y[k])
            if v==w: continue
            error=abs(v-w)
            abs_errors[k]=max(abs_errors[k],error)
            # Ill-conditioned separated regressions retain their large coefficient and standard error.
            assert math.isclose(v,w,rel_tol=2e-5,abs_tol=1e-6),(case,k,v,w,error)
    return dict(rows=len(a),values=len(FIELDS)*len(a),maximum_absolute_error=abs_errors)


def verify(args):
    dest=args.results
    dest.mkdir()
    report={}
    failures = {"singleton-overlap-links": ("colSums","two dimensions", "two-dimensional"),
                "singleton-retained-links": ("incorrect number of subscripts on matrix",),
                "constant-expression-links": ("subscript out of bounds",),
                "constant-expression-links-pairs": ("subscript out of bounds",),
                "empty-links": ("no peaks are found",)}
    for d in sorted(args.work.iterdir()):
        if not d.is_dir():continue
        for op in ["links","links-pairs"] if d.name in ("MS4A1","constant-expression","separation") else ["links"]:
            key=d.name+"-"+op
            oracle=dest/(key+"-original")
            direct=run([args.rscript,"--vanilla",args.oracle,d,oracle,op],oracle)
            message = (oracle/"console.log").read_text()
            if key in failures:
                assert direct != 0 and any(s.lower() in message.lower() for s in failures[key]), (key, message[-1200:])
            else:
                assert direct == 0, (key, message[-1200:])
            inputs={"matrix":d/"matrix.mtx",**{k:d/(k+".tsv") for k in ("features","cells","expression")}}
            inputs["windows" if op=="links" else "pairs"]=d/("windows.tsv" if op=="links" else "pairs.tsv")
            stages={}
            for implementation in (["links-r",op] if op=="links" else [op]):
                if not args.jar and implementation!="links-r":continue
                output=dest/(key+"-"+implementation)
                flat=[str(p) for pair in inputs.items() for p in pair]
                if args.jar:
                    cli=[str(p) for k,v in inputs.items() for p in ("--"+k,v)]
                    cmd=["java","-jar",args.jar,"snapatac",implementation,*cli,"--out",output]
                    if implementation=="links-r":cmd += ["--rscript",args.rscript]
                    with (dest/(key+"-"+implementation+".log")).open("xb") as log:
                        code=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT).returncode
                else:
                    code=run([args.rscript,"--vanilla",args.driver,implementation,output,*flat],output)
                assert (code==0)==(direct==0),(key,implementation,code,direct)
                record={"exit":code}
                if code!=0:
                    assert not (output/"links.tsv").exists(), (key, "failed result escaped")
                    if args.jar: assert (output/"WARNINGS.md").is_file() and code==2
                if code==0:record.update(compare(oracle/"links.tsv",output/"links.tsv",key+"/"+implementation))
                stages[implementation]=record
            report[key]={"direct_exit":direct,"implementations":stages}
            if direct:
                report[key]["expected_failure"] = next(s for s in failures[key] if s.lower() in message.lower())
            else:
                report[key]["original_warnings"]=(oracle/"warnings.txt").read_text().splitlines()
                report[key]["original_rows"]=len(rows(oracle/"links.tsv"))
    data={"status":"PASS","paired_reference_sha256":SOURCE,"cases":report,
          "scope":"Original package and direct R uniform-model controls, with one independent native window on all 2,711 cells of the public healthy PBMC example."}
    if args.jar: data["jar_sha256"]=hashlib.sha256(args.jar.read_bytes()).hexdigest()
    data["real_cells"]=2711
    data["absolute_tolerance"]=1e-6
    data["relative_tolerance"]=2e-5
    data["scripts_sha256"]={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),args.oracle)}
    (dest/"LINKS-CONTROLS.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True);p.add_argument("--prepare",type=Path)
    p.add_argument("--rscript",type=Path);p.add_argument("--oracle",type=Path);p.add_argument("--driver",type=Path)
    p.add_argument("--results",type=Path);p.add_argument("--jar",type=Path)
    a=p.parse_args()
    if a.prepare: prepare(a.work,a.prepare)
    else: verify(a)
