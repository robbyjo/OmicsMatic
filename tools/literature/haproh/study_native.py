"""Compare packaged Java summaries with upstream across true study-source segment files."""
import argparse,csv,json,subprocess
from pathlib import Path
from study_batch import selected
from study_published import sha,source_summaries

def validate(root,jar,target):
    stage=root/"native"/target;stage.mkdir(parents=True,exist_ok=False)
    if target=="primary":roster=selected(root)
    elif target=="C325":roster=[("P071","Shengedaliang_5")]
    else:
        md=json.loads((root/"targets/P025-AADR/participants.json").read_bytes())
        roster=[("P025-AADR",i) for i,v in md.items() if "constituent" not in v["label"]]
        assert len(roster)==11
    report=[]
    for paper in sorted({p for p,i in roster}):
        people=[i for p,i in roster if p==paper];md=json.loads((root/"targets"/paper/"participants.json").read_bytes())
        truth={i:source_summaries(root,paper,i) for i in people};cov=paper=="P071"
        m=stage/(paper+".tsv")
        with m.open("x",newline="") as f:
            w=csv.writer(f,delimiter="\t");w.writerow(["iid","pop","path"]+(["covered_snps"] if cov else []))
            for i in people:
                for ch in range(1,23):
                    case=root/"calls/standard"/paper/i/f"chr{ch}";rec=json.loads((case/"pass.json").read_bytes())
                    w.writerow([i,paper,case/rec["segment_path"]]+([md[i]["snps"]] if cov else []))
        for density in [0,50,100]:
            out=stage/(paper+"-"+str(density));cmd=["java","-jar",str(jar),"haproh","summarize","--manifest",str(m),"--out",str(out),"--min-snps-per-cm",str(density)]
            if density==50:cmd.extend(["--plot","true"])
            with (stage/(paper+"-"+str(density)+".log")).open("xb") as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
            data={r["iid"]:r for r in csv.DictReader((out/"summary.csv").open())};assert set(data)==set(people)
            num=0;counts=0;delta=0.
            for i,row in data.items():
                for k,v in truth[i][str(density)].items():
                    if k.startswith("n_roh"):assert int(row[k])==v;counts+=1
                    else:
                        d=abs(float(row[k])-v);assert d<5.1e-7,(k,d)
                        delta=max(delta,d);num+=1
            if cov:
                cover=list(csv.DictReader((out/"p071-coverage.tsv").open(),delimiter="\t"))
                assert {r["iid"] for r in cover}==set(people)
                for r in cover:assert int(r["covered_snps"])==md[r["iid"]]["snps"]
            report.append(dict(paper=paper,density_strictly_above=density,people=len(people),files=len(people)*22,counts_equal=counts,lengths_equal_within_rounding=num,maximum_absolute_cm_vs_6dp_source=delta,plotted_pdfs=len(list(out.glob("*.pdf")))))
    return dict(status="PASS",jar_sha256=sha(jar),selection=target,records=report)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("target",choices=["primary","C325","AADR"]);p.add_argument("out",type=Path)
    a=p.parse_args();r=validate(a.root,a.jar,a.target)
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
