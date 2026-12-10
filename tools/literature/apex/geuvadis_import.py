"""Compare native runs on encoded APEX stores against the original C++ outputs."""
import argparse
import gzip
import json
import math
import subprocess
from pathlib import Path
from geuvadis_upstream import digest, rows

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","studies","genes","source","direct","partitions","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    a.out.mkdir()
    def run(opts):
        args=["java","-Xmx2g","-jar",str(a.jar),"apex-qtl",*map(str,opts)]
        subprocess.run(args,check=True,stdout=subprocess.DEVNULL)
    imp=a.out/"import"
    run(["import-original","--studies",a.studies,"--genes",a.genes,"--source-dir",a.source,"--build","GRCh38","--out",imp])
    sc,cv=imp/"scores.tsv",imp/"covariance.tsv"
    gt={}
    for group in ("A","B"):
        with gzip.open(a.partitions/group/"geno.vcf.gz","rt") as f:
            for line in f:
                if line.startswith("#"):continue
                r=line.rstrip().split("\t")
                key=":".join(r[k] for k in (0,1,3,4))
                gt.setdefault(key,[]).extend(sum(map(int,v.split(":")[0].replace("/","|").split("|"))) for v in r[9:])
    checks={}
    for mode in ("ivw0","ivw1","step","step-back"):
        out=a.out/mode
        if mode.startswith("ivw"):
            run(["marginal","--scores",sc,"--weight",mode,"--out",out])
            raw=rows(a.direct/mode/"meta.cis_meta.svar.tsv")
            original={(r["gene"],":".join(r[k] for k in ("#chr","pos","ref","alt"))):r for r in raw}
            java={(r["gene"],r["variant"]):r for r in rows(out/"marginal.tsv")}
            extra=sorted(java.keys()-original.keys())
            for g,v in extra:
                if int(v.split(":")[1])!=max(int(k[1].split(":")[1]) for k in java if k[0]==g):
                    raise ValueError(f"Unexpected additional native marker {g} {v}")
            if len(extra)!=8 or len(original)!=789 or original.keys()-java.keys():raise ValueError("Wrong variant universe")
            pfield="pval"
            detail={"extra_terminal_markers":len(extra),"native_rows":len(java)}
        else:
            opts=["stepwise","--scores",sc,"--covariance",cv,"--pvalue","1e-5","--rsq","0.7","--out",out]
            if mode=="step-back":opts.append("--backward")
            run(opts)
            java={(r["gene"],int(r["signal"])):r for r in rows(out/"signals.tsv")}
            raw=rows(a.direct/mode/"meta.cis_meta.stepwise.tsv")
            original={(r["#gene"],int(r["signal"].split(":")[0])):r for r in raw}
            if java.keys()!=original.keys():raise ValueError("Different selected gene/rank keys")
            ties=[]
            for k,r in original.items():
                v,actual=r["variant"].replace("_",":"),java[k]["variant"]
                if actual!=v:
                    if gt[actual]!=gt[v] or len(gt[v])!=445:raise ValueError(f"Different non-equivalent SNP: {k}")
                    ties.append({"gene":k[0],"rank":k[1],"original":v,"native":actual,"identical_dosages":445})
            pfield="pval_joint"
            detail={"exact_variant_matches":len(raw)-len(ties),"alternate_tied_variants":ties}
        largest=[0.,0.,0.]
        for key,r in original.items():
            n=java[key]
            err=[abs(float(n[k])-float(r[k])) for k in ("beta","se")]
            err.append(abs(math.log10(float(n["pvalue"]))-math.log10(float(r[pfield]))))
            largest=[max(x,y) for x,y in zip(largest,err)]
        checks[mode]={**detail,"compared_rows":len(original),"max_abs_beta_se_log10p":largest,
                     "within_tolerance":all(x<=y for x,y in zip(largest,(2e-5,2e-5,.002)))}
    result={"jar_sha256":digest(a.jar),"script_sha256":digest(Path(__file__)),"score_sha256":digest(sc),
           "covariance_sha256":digest(cv),"imported_scores":len(rows(sc)),"imported_off_diagonals":len(rows(cv)),
           "tolerances":{"beta":2e-5,"se":2e-5,"abs_log10_p":.002},"comparisons":checks}
    print(json.dumps(result,indent=2))
    if not all(v["within_tolerance"] for v in checks.values()):
        raise SystemExit("Stored-input numerical discrepancy recorded")

if __name__=="__main__":
    main()
