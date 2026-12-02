"""Compare the packaged Visium CLI to original GEO MEX, HDF5 and gene summary outputs."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

PRIMARY="GSM9779857_SITSC11."


def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def table(path, tab=False):
    op=gzip.open if path.name.endswith(".gz") else open
    with op(path,"rt",encoding="utf8",newline="") as f:return list(csv.reader(f,delimiter="\t" if tab else ","))


def entries(path):
    import numpy as np
    from itertools import islice
    with gzip.open(path,"rt",encoding="ascii") as f:
        assert f.readline().strip()=="%%MatrixMarket matrix coordinate integer general"
        dims=next(s for s in f if not s.startswith("%"))
        yield tuple(map(int,dims.split()))
        while batch:=list(islice(f,65536)):
            block=np.fromstring("".join(batch),sep=" ",dtype=np.int64).reshape(-1,3)
            assert len(block)==len(batch)
            yield block


def xyz_arrays(path):
    import numpy as np
    reader=entries(path)
    nr,nc,nnz=next(reader)
    ri=np.empty(nnz,np.int32);counts=np.empty(nnz,np.int64);per=np.zeros(nc,dtype=np.int64)
    start=0;lastcol=0
    for chunk in reader:
        r,c,v=chunk.T
        assert int(c[0])>=lastcol and np.all(c[1:]>=c[:-1]) and int(c[-1])<=nc
        end=start+len(r);ri[start:end]=r-1;counts[start:end]=v
        per+=np.bincount(c-1,minlength=nc);lastcol=int(c[-1]);start=end
    assert start==nnz
    return (nr,nc),np.r_[0,np.cumsum(per)],ri,counts


def verify_counts(out,shape,ptr,indices,data,keep):
    import numpy as np
    actual=xyz_arrays(out/"matrix.mtx.gz")
    assert actual[0]==(shape[0],len(keep))
    ip,ri,vals=actual[1:]
    assert np.array_equal(np.diff(ip),np.diff(ptr)[keep])
    for i,j in enumerate(keep):
        a,b=ip[i:i+2];c,d=ptr[j:j+2]
        o=np.argsort(ri[a:b]);q=np.argsort(indices[c:d])
        assert np.array_equal(ri[a:b][o],indices[c:d][q]) and np.array_equal(vals[a:b][o],data[c:d][q]),(i,j)
    return len(vals)


def extract(archives,dest):
    for file in archives:
        with tarfile.open(file,"r:gz") as t:
            for m in t:
                parts=Path(m.name).parts
                if not m.isfile() or len(parts)!=2:continue
                parent,name=parts
                allowed={"raw_feature_bc_matrix":{"features.tsv.gz","barcodes.tsv.gz","matrix.mtx.gz"},
                         "filtered_feature_bc_matrix":{"features.tsv.gz","barcodes.tsv.gz","matrix.mtx.gz"},
                         "spatial":{"tissue_positions_list.csv","scalefactors_json.json"}}
                if name not in allowed.get(parent,set()):continue
                folder=dest/parent;folder.mkdir(exist_ok=True)
                with t.extractfile(m) as src,(folder/name).open("xb") as dst:shutil.copyfileobj(src,dst)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("java","jar","reference","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--h5-lib",type=Path)
    args=p.parse_args()
    if args.h5_lib:sys.path.insert(0,str(args.h5_lib.resolve()))
    import h5py
    import numpy as np
    ref=args.reference.resolve();out=args.out.resolve();out.mkdir()
    cli=[str(args.java.resolve()),"-Xmx2g","-jar",str(args.jar.resolve()),"visium-matrix"]
    def run(name,arguments,code=0):
        folder=out/name
        with (out/(name+".log")).open("w") as log:
            r=subprocess.run(cli+list(map(str,arguments))+["--out",str(folder)],cwd=out,stdout=log,stderr=subprocess.STDOUT)
        assert r.returncode==code,(name,r.returncode)
        assert json.loads((folder/"analysis-status.json").read_bytes())["exit"]==code
        assert (folder/"WARNINGS.md").is_file()
        assert (folder/"results").exists()==(code==0)
        return folder/"results"
    studio=out/"reference-1.3";studio.mkdir()
    extract(sorted(ref.glob("GSM9066294*.tar.gz")),studio)
    target=studio/"filtered_feature_bc_matrix";raw=studio/"raw_feature_bc_matrix"
    panel=out/"independent-panel.txt"
    with h5py.File(next(ref.glob("GSM9066289*.h5"))) as h:
        g=h["matrix/features/id"].asstr()[:]
        assert len(g)==len(set(g))==17943
        panel.write_text("\n".join(g)+"\n",encoding="utf8")
    raw_args=["--matrix",raw/"matrix.mtx.gz","--features",raw/"features.tsv.gz","--barcodes",raw/"barcodes.tsv.gz",
              "--positions",studio/"spatial/tissue_positions_list.csv","--scalefactors",studio/"spatial/scalefactors_json.json","--input-state","raw","--assay","probe"]
    res=run("raw-rebuilt",[*raw_args,"--feature-list",panel])
    dest=res/"filtered_feature_bc_matrix"
    for n in ("features.tsv.gz","barcodes.tsv.gz"):assert table(dest/n,True)==table(target/n,True),n
    shape,ip,idx,v=xyz_arrays(target/"matrix.mtx.gz")
    nnz=verify_counts(dest,shape,ip,idx,v,np.arange(shape[1]))
    raw_case=dict(expected_shape=shape,all_nonzero_counts_compared=nnz,summary=json.loads((res/"summary.json").read_bytes()),
                  panel_source="GSM9066289",matrix_source="GSM9066294")
    del ip,idx,v
    primary_args=["--matrix",ref/(PRIMARY+"matrix.mtx.gz"),"--features",ref/(PRIMARY+"features.tsv.gz"),"--barcodes",ref/(PRIMARY+"barcodes.tsv.gz"),
                  "--positions",ref/(PRIMARY+"tissue_positions.csv.gz"),"--scalefactors",ref/(PRIMARY+"scalefactors_json.json.gz"),
                  "--assay","probe","--input-state","filtered","--reported-version","3.0.1"]
    samples={}
    scales=json.loads(gzip.decompress((ref/(PRIMARY+"scalefactors_json.json.gz")).read_bytes()))
    pos={row[0]:row[1:] for row in table(ref/(PRIMARY+"tissue_positions.csv.gz"))[1:]}
    with h5py.File(ref/(PRIMARY+"filtered_feature_bc_matrix.h5")) as h:
        m=h["matrix"];ids=m["barcodes"].asstr()[:];g=m["features/id"].asstr()[:]
        shape=m["shape"][:];ip=m["indptr"][:];idx=m["indices"][:];v=m["data"][:]
        sums=np.diff(np.r_[0,np.cumsum(v,dtype=np.int64)][ip]);ng=np.diff(ip)
        for name,lo,k in [("published",0,0),("paper-qc",500,200)]:
            result=run(name,[*primary_args,"--min-counts",lo,"--min-features",k])
            assert "VERSION CHECK" in (result.parent/"WARNINGS.md").read_text()
            summary=json.loads((result/"summary.json").read_bytes())
            assert summary["input_version"]==str(h.attrs["software_version"])=="spaceranger-2.1.0"
            keep=np.flatnonzero((sums>=lo)&(ng>=k));mex=result/"filtered_feature_bc_matrix"
            assert [r[0] for r in table(mex/"barcodes.tsv.gz",True)]==ids[keep].tolist()
            features=table(mex/"features.tsv.gz",True)
            for j,attr in enumerate(["id","name","feature_type"]):assert [r[j] for r in features]==m["features/"+attr].asstr()[:].tolist()
            compared=verify_counts(mex,shape,ip,idx,v,keep)
            spots=table(result/"spots.tsv",True)[1:]
            assert [s[0] for s in spots]==ids.tolist()
            for i,s in enumerate(spots):
                tissue,ar,ac,py,px=pos[s[0]]
                assert s[1:4]==[tissue,ar,ac] and s[1]=="1"
                for value,expected in zip(map(float,s[4:10]),[float(py),float(px),float(py)*scales["tissue_hires_scalef"],float(px)*scales["tissue_hires_scalef"],float(py)*scales["tissue_lowres_scalef"],float(px)*scales["tissue_lowres_scalef"]]):
                    assert np.isclose(value,expected,rtol=1e-12,atol=1e-12)
                assert (int(s[10]),int(s[11]),s[12])==(sums[i],ng[i],str(sums[i]>=lo and ng[i]>=k).lower())
            feature_rows=table(result/"feature-summary.tsv",True)[1:]
            fdict={r[0]:r for r in feature_rows}
            genes=np.zeros(len(g),dtype=np.int64);det=genes.copy();fraction=np.zeros(len(g))
            for c in keep:
                start,end=ip[c:c+2];index=idx[start:end];values=v[start:end]
                assert len(index)==len(set(index.tolist()))
                genes[index]+=values;det[index]+=1
                if sums[c]:fraction[index]+=values/sums[c]
            avg=np.median(sums[keep])*fraction/len(keep)
            assert np.array_equal([int(r[2]) for r in feature_rows],genes) and np.array_equal([int(r[3]) for r in feature_rows],det)
            assert np.allclose([float(r[4]) for r in feature_rows],avg,rtol=2e-12,atol=2e-12)
            item=dict(summary=summary,all_nonzero_counts_compared=compared,spot_qc_and_coordinates_compared=len(spots),gene_summaries_compared=len(g))
            if name=="published":
                sr=table(ref/(PRIMARY+"spatial_enrichment.csv.gz"))[1:];deltas=[]
                for r in sr:
                    gene=fdict[r[0]];assert int(gene[2])==int(r[6]) and int(gene[3])==int(r[8])
                    assert np.isclose(float(gene[4]),float(r[7]),rtol=1e-11,atol=1e-11),(gene,r)
                    deltas.append(abs(float(gene[4])-float(r[7])))
                item.update(vendor_feature_rows=len(sr),max_absolute_normalized_difference=max(deltas))
            samples[name]=item
    result=dict(jar_sha256=digest(args.jar),reference_h5py=h5py.__version__,raw_probe_matrix=raw_case,study_GSM9779857=samples)
    (out/"QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":main()
