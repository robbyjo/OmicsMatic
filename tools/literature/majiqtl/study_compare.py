"""Compare the normal MAJIQTL sGene CLI to every R BH value and row decision in P190's public example."""
import argparse
from decimal import Decimal
import collections
import csv
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def close(x,y):
    if x in ("NA","NaN") or y in ("NA","NaN"):
        if x!=y:
            raise ValueError("Inconsistent missing values")
        return 0.
    dx=abs(float(x)-float(y))
    if not math.isfinite(dx) or dx>2e-14:
        raise ValueError(f"Value mismatch: {x} versus {y}")
    return dx

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["jar","source","r-dir","work","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    a.work.mkdir(exist_ok=False,parents=True)
    with gzip.open(a.source,"rt") as f:
        data=[tuple(line.split()) for line in f]
    genes=collections.Counter(row[0] for row in data)
    assert sha(a.source)=="abd0ea0b06d50d9ddaa92a4973e743c03b96e24d35bf23df6343c552fb1902a0"
    original=read(a.r_dir/"R-adjusted.tsv")
    summary=read(a.r_dir/"R-policy-summary.tsv")
    observed={}
    cmd=[a.java,"-XX:ActiveProcessorCount=2","-jar",str(a.jar),"majiqtl","sgene-fdr","--input",str(a.source)]
    bad=a.work/"default"
    run=subprocess.run([*cmd,"--out",str(bad)],capture_output=True,text=True)
    diagnostic=run.stdout+run.stderr
    for f in bad.glob("WARNINGS.md"):
        diagnostic+=f.read_text()
    assert run.returncode==2 and "Repeated gene" in diagnostic and not (bad/"adjusted.tsv").exists()
    for alpha in [.01,.05,.10]:
        out=a.work/("alpha-"+str(alpha))
        subprocess.run([*cmd,"--duplicate-genes","rows","--fdr",str(alpha),"--out",str(out)],check=True)
        actual=read(out/"adjusted.tsv")
        reference={r["column"]:r for r in summary if r["policy"]=="all_rows" and float(r["alpha"])==alpha}
        assert len(actual)==len(original)==6160
        err_raw=err_q=err_lead=0.
        for x,y in zip(original,actual):
            for k in ["input_row","gene","chrom","start","end","strand","lead_junction","lead_variant","column"]:
                assert x[k]==y[k],k
            err_lead=max(err_lead,close(x["lead_p"],y["lead_p"]))
            err_raw=max(err_raw,close(x["raw_p"],y["raw_p"]))
            err_q=max(err_q,close(x["bh_q"],y["bh_q"]))
            assert (float(x["bh_q"])<=alpha)==(y["significant"]=="true")
        best=max(int(r["distinct_significant_genes"]) for k,r in reference.items() if k!="unweighted")
        values=[]
        for r in read(out/"summary.tsv"):
            s=reference[r["column"]]
            for key in ["significant_rows","distinct_significant_genes","tested_rows"]:
                assert int(s[key])==int(r[key])
            assert int(r["missing_rows"])==0
            optimal=r["column"]!="unweighted" and int(s["distinct_significant_genes"])==best
            assert (r["co_optimal"]=="true")==optimal
            values.append({"column":r["column"],"rows":int(s["significant_rows"]),"unique":int(s["distinct_significant_genes"]),
                           "raw_zeros":int(s["raw_zeros"]),"co_optimal":optimal})
        assert len(values)==16
        observed[str(alpha)]={"raw_values_compared":len(actual),"q_values_compared":len(actual),"decisions_compared":len(actual),
                              "maximum_absolute_raw_p_difference":err_raw,"maximum_absolute_bh_difference":err_q,
                              "maximum_absolute_lead_p_difference":err_lead,"mismatched_decisions":0,
                              "source_metadata_rows_matched":len(actual),"summary":values}
    assert len(data)==385 and len(set(data))==372 and len(genes)==353
    repeated=[tuple(r for r in data if r[0]==g) for g,n in genes.items() if n==2]
    differences=collections.Counter(sum(a!=b for a,b in zip(x[8:],y[8:])) for x,y in repeated)
    result={"repeated_labels_with_identical_eight_lead_fields":sum(x[:8]==y[:8] for x,y in repeated),
            "number_of_different_empirical_columns_per_duplicate_pair":dict(sorted(differences.items())),
            "rows_with_unweighted_identical_to_lambda_zero":sum(r[8]==r[9] for r in data),
            "all_empirical_p_on_0_001_grid":all((Decimal(v)*1000)%1==0 for r in data for v in r[8:]),
            "status":"PASS","jar_sha256":sha(a.jar),"released_input_sha256":sha(a.source),
            "source_rows":len(data),"distinct_full_rows":len(set(data)),"distinct_gene_ids":len(genes),
            "ids_repeated_twice":sum(n==2 for n in genes.values()),"additional_identical_full_rows":len(data)-len(set(data)),
            "same_gene_multiple_locus_or_strand":sum(len({r[1:5] for r in data if r[0]==g})>1 for g in genes),
            "reference":"R stats::p.adjust(method='BH'), each released column separately; raw zeros retained. Each label/variant preserved.",
            "default_duplicate_exit":run.returncode,"default_scientific_table_withheld":True,"by_fdr":observed,
            "sensitivity_policy_rows":len(summary),"policy_summary_sha256":sha(a.r_dir/"R-policy-summary.tsv"),
            "full_R_adjusted_sha256":sha(a.r_dir/"R-adjusted.tsv"),
            "published_comparison":"The packaged and R calculations use the released chromosome-22 hypotheses. Genome-wide cerebellum Fig 3A and the five tissue GTEx LeafCutter release are separately assessed."}
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    main()
