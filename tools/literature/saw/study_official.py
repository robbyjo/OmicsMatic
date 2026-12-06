"""Compare every original SAW GEF entry with independently grouped public GEM molecule/exon counts."""
import argparse
import json
from pathlib import Path
import duckdb
import h5py
import numpy as np
import pandas as pd


def compare(con, before, after, keys, values):
    first=keys[0]
    common=f"a.{first} is not null and b.{first} is not null"
    _, duplicates=con.execute(f"select count(*),count(*)-count(distinct ({','.join(keys)})) from {after}").fetchone()
    result=con.execute(f"""select count(*) filter(where a.{first} is null),count(*) filter(where b.{first} is null),
        {','.join(f'count(*) filter(where {common} and a.{k} is distinct from b.{k})' for k in values)}
        from {before} a full join {after} b using ({','.join(keys)})""").fetchone()
    return dict(original_only=result[0],independent_only=result[1],duplicate_keys=duplicates,
                different_cells=dict(zip(values,result[2:])),passed=not (duplicates or any(result)))


def run(a):
    con=duckdb.connect(str(a.database));con.execute("set threads=5");con.execute("set memory_limit='24GB'")
    con.execute("set preserve_insertion_order=false")
    with h5py.File(a.gef) as f:
        group=f["geneExp/bin"+str(a.bin_size)]
        genes=group["gene"][:];col="gene" if "gene" in genes.dtype.names else "geneID"
        names=np.char.decode(genes[col],"utf-8")
        assert len(set(names))==len(names)
        offsets=genes["offset"].astype(np.int64);assert offsets[0]==0 and not np.any(np.diff(offsets)<0)
        expr=group["expression"]; n=expr.shape[0]
        assert np.array_equal(np.diff(np.r_[offsets,n]),genes["count"])
        exon=group.get("exon");con.execute("create temp table original_idx (g integer,x integer,y integer,umi bigint,exon bigint)")
        for i in range(0,n,1000000):
            j=min(n,i+1000000);v=expr[i:j]
            codes=np.searchsorted(offsets,np.arange(i,j),side="right")-1
            batch=pd.DataFrame(dict(g=codes,x=v["x"],y=v["y"],umi=v["count"],exon=exon[i:j] if exon is not None else None))
            con.register("batchv",batch);con.execute("insert into original_idx select * from batchv");con.unregister("batchv")
        gm=pd.DataFrame(dict(g=np.arange(len(names)),gene=names));con.register("gm",gm)
        con.execute("create temp view original as select gene,x,y,umi,exon from original_idx join gm using (g)")
        gene_comparison=compare(con,"expected","original",["gene","x","y"],["umi","exon"])
        w=f["wholeExp/bin"+str(a.bin_size)];z=w[:]
        present=z["genecount"]>0; ix,iy=np.where(present)
        wx=f.get("wholeExpExon/bin"+str(a.bin_size)); raw=wx[:][present] if wx is not None else None
        x0=int(w.attrs["minX"][0]);y0=int(w.attrs["minY"][0])
        whole=pd.DataFrame(dict(x=ix*a.bin_size+x0,y=iy*a.bin_size+y0,umi=z["MIDcount"][present],
                                genes=z["genecount"][present],exon=raw))
        con.register("original_whole",whole)
        whole_comparison=compare(con,"whole","original_whole",["x","y"],["umi","genes","exon"])
        result=dict(input=a.gef.name,check="Direct production-distribution GEF versus SQL aggregation of the released expression rows",
                    bin_size=a.bin_size,genes=len(names),occupied_gene_bins=n,occupied_bins=len(ix),raw_grid_shape=list(z.shape),
                    gene_expression=gene_comparison,whole_expression=whole_comparison,passed=gene_comparison["passed"] and whole_comparison["passed"])
    with a.out.open("x") as file:json.dump(result,file,indent=2);file.write("\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("gef","database","out"):ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--bin-size",type=int,required=True);run(ap.parse_args())
