"""Run the packaged Jar on genuine histograms and prepare independent source re-evaluation at its fitted parameters."""
import argparse,csv,hashlib,json,subprocess
from pathlib import Path


def run(jar, case, out):
    args=["java","-jar",str(jar),"hapne-ibd",case["op"],"--histograms",case["hist"],
          "--sample-size",str(case["samples"]),"--out",str(out),"--min-cm",str(case["min"]),
          "--max-cm",str(case["max"]),"--filter-regions",str(case["filter"]).lower()]
    if case["op"]!="fit-constant":
        args+=["--history",case["history"]]
    for key in ("sigma2","dispersion","regions","representation","trim"):
        if key in case:
            args+=["--"+("trim-cm" if key=="trim" else key),str(case[key])]
    return subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cases",type=Path,required=True);p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir()
    cases=json.loads(a.cases.read_text());fitted=[]
    for case in cases:
        dest=a.out/case["name"]
        process=run(a.jar,case,dest)
        print(case["name"],process.returncode,process.stdout[-255:].strip(), flush=True)
        if process.returncode!=0:
            continue
        if case["op"].startswith("fit"):
            with (dest/"history.tsv").open() as f: rows=list(csv.DictReader(f,delimiter="\t"))
            new=dict(case,op="predict",t=[float(row["generation"]) for row in rows],
                     ne=[float(row["ne_haploid"]) for row in rows])
            if case["op"]=="fit-history":
                new["representation"]="exponential"
            fitted.append(new)
    (a.out/"fitted-cases.json").write_text(json.dumps(fitted,indent=2)+"\n")
    (a.out/"jar.sha256").write_text(hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest()+"\n")


if __name__=="__main__":
    main()
