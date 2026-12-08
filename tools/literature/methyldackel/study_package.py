"""Compare all eight packaged regional summaries to direct arithmetic from the measured CpG counts."""
import argparse,csv,hashlib,json,math,subprocess
from pathlib import Path
KEYS=["chrom","start","end","region"]
COUNTS=["overlapping_calls","eligible_calls","methylated","unmethylated","depth"]
RATES=["pooled_fraction","mean_site_fraction","mean_reported_percent"]

def digest(p):
    with p.open("rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
def table(p):
    with p.open() as h:return list(csv.DictReader(h,delimiter="\t"))
def qualify(root,jar,sha,work_name="qualified",receipt="STUDY-PACKAGE.json"):
    assert digest(jar)==sha
    work=root/work_name;work.mkdir()
    profiles={};total=missing=checked=0
    for sample in ["GSM6810034","GSM6810035"]:
        for coord in ["literal","one-based-inclusive"]:
            for depth in [1,31]:
                name=f"{sample}-{coord}-d{depth}";dest=work/name;calls=root/sample/"regional-sites.bedGraph"
                cmd=["java","-jar",str(jar),"methyldackel","regions","--calls",str(calls),"--regions",str(root/"refs"/(coord+".bed")),"--out",str(dest),"--min-depth",str(depth)]
                subprocess.run(cmd,check=True)
                observed=table(dest/"regions.tsv");expected=table(root/"independent"/(name+".tsv"));assert len(expected)==len(observed)==598
                miss=finite=0;err={k:0.0 for k in RATES}
                for a,b in zip(expected,observed):
                    assert all(a[k]==b[k] for k in KEYS) and all(int(a[k])==int(b[k]) for k in COUNTS)
                    for k in RATES:
                        if a[k]=="NA":
                            assert b[k]=="NA";miss+=1
                        else:
                            d=abs(float(a[k])-float(b[k]));assert math.isfinite(d) and d<1e-10
                            err[k]=max(err[k],d);finite+=1
                profiles[name]=dict(rows=len(observed),observed_rate_cells=finite,matched_missing_rate_cells=miss,max_absolute_rate_errors=err,
                            source_calls_sha256=digest(calls),native_regions_sha256=digest(dest/"regions.tsv"))
                total+=len(observed);missing+=miss;checked+=finite
    report=dict(status="PASS",jar_sha256=sha,profiles=profiles,compared_region_rows=total,integer_count_cells=total*len(COUNTS),
          matched_missing_rate_cells=missing,finite_rate_cells=checked,paper_scope="Regional arithmetic on two independent measured WBC profiles over actual P174 S8 coordinates. The study's underlying strand calls, exact means construction and sample-level BAMs are unavailable.")
    (root/receipt).write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256");args=p.parse_args();qualify(args.root,args.jar,args.sha256)
