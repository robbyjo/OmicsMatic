"""Check the original PredictDB trainer, exported model database, genotypes and held-out summaries."""
import csv
import hashlib
import json
import math
import sqlite3
import sys
from pathlib import Path

def rows(path, delimiter="\t"):
    with Path(path).open() as f:
        return list(csv.DictReader(f,delimiter=delimiter))

def validate(root, run_directory="packaged-training"):
    results=root/run_directory/"results"
    direct=root/"direct"
    names={"models.tsv":"summary/reference_chr18_model_summaries.txt",
           "weights.tsv":"weights/reference_chr18_weights.txt",
           "covariances.txt":"covariances/reference_chr18_covariances.txt",
           "training.tsv":"summary/reference_chr18_tiss_chr_summary.txt"}
    byte_checks={}
    for f,upstream in names.items():
        original=(direct/upstream).read_bytes()
        if original!=(results/f).read_bytes():raise ValueError(f+" differs from the independent original run")
        byte_checks[f]=hashlib.sha256(original).hexdigest()
    model=rows(results/"models.tsv");w=rows(results/"weights.tsv")
    decisions=rows(results/"decisions.tsv")
    run=rows(results/"training.tsv")[0]
    assert int(run["n_samples"])==445 and len(model)==len(decisions)==2
    expected={(r["gene_id"],r["rsid"]):(r["varID"],r["ref"],r["alt"],float(r["beta"])) for r in w}
    with sqlite3.connect("file:"+str(results/"model.db")+"?mode=ro",uri=True) as db:
        assert db.execute("pragma integrity_check").fetchall()==[("ok",)]
        d={(g,rs):(v,ref,alt,b) for g,rs,v,ref,alt,b in db.execute("select gene,rsid,varID,ref_allele,eff_allele,weight from weights")}
        assert set(d)==set(expected) and all(d[k][:3]==v[:3] and math.isclose(d[k][3],v[3],rel_tol=1e-13) for k,v in expected.items())
        stored={g:(snps,r2,p) for g,snps,r2,p in db.execute("select gene,[n.snps.in.model],[pred.perf.R2],[pred.perf.pval] from extra")}
    with (root/"genotypes.tsv").open() as f:
        tab=csv.reader(f,delimiter="\t");subjects=next(tab)[1:];genos={r[0]:list(map(float,r[1:])) for r in tab}
    alleles={(r["gene_id"],r["rsid"]):r["varID"] for r in w}
    cov=rows(results/"covariances.txt"," ")
    max_diff=0
    for c in cov:
        x=genos[alleles[c["GENE"],c["RSID1"]]];y=genos[alleles[c["GENE"],c["RSID2"]]]
        mx=sum(x)/len(x);my=sum(y)/len(y)
        value=sum((a-mx)*(b-my) for a,b in zip(x,y))/(len(x)-1)
        max_diff=max(max_diff,abs(value-float(c["VALUE"])))
    assert max_diff<1e-12
    detail={}
    for m,dec in zip(model,decisions):
        g=m["gene_id"]
        assert dec["gene_id"]==g and (dec["decision"]=="selected")==(float(m["rho_avg"])>.1 and float(m["zscore_pval"])<.05)
        assert stored[g][0]==int(m["n_snps_in_model"])
        assert math.isclose(stored[g][1],float(m["rho_avg"])**2,rel_tol=1e-12)
        assert math.isclose(stored[g][2],float(m["zscore_pval"]),rel_tol=1e-12)
        detail[m["gene_name"]]={"gene":g,"retained_snp_weights":stored[g][0],"mean_held_out_correlation":float(m["rho_avg"]),"stouffer_p":float(m["zscore_pval"])}
    assert len(cov)==sum(int(n*(n+1)/2) for n,_,_ in stored.values())
    return {"public_panel":"GEUVADIS chr18","donors":len(subjects),"input_variants":len(genos),"cv_seed":int(run["cv_seed"]),
            "models":detail,"weight_rows":len(w),"covariance_cells":len(cov),"max_independent_covariance_difference":max_diff,
            "byte_identical_original_outputs":byte_checks,"runtime_versions":{r["package"]:r["version"] for r in rows(results/"runtime.tsv")}}

if __name__=="__main__":
    root=Path(sys.argv[1]).resolve()
    print(json.dumps(validate(root,sys.argv[2] if len(sys.argv)>2 else "packaged-training"),indent=2))
