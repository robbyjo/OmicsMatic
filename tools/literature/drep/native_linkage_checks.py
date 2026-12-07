"""Compare native primary/secondary linkage to the original dRep 2.6.2 Python functions on controlled pairwise tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile
import zipfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def save(path, value):
    with path.open("x", encoding="utf8") as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write("\n")


def expected(rows, name):
    return [[str(g), str(c)] for g,c in zip(rows["genome"].tolist(), rows[name].tolist())]


def prepare(directory):
    import drep
    import drep.d_cluster as source
    import numpy as np
    import pandas as pd
    import scipy
    directory.mkdir(exist_ok=False)
    assert (Path(drep.__file__).parent / "VERSION").read_text().strip()=="2.6.2"
    rng=random.Random(48609)
    names=[f"assembly-{i:02}" for i in range(23)]
    mash=[]
    for i,ref in enumerate(names):
        for j in range(i+1):
            d=0 if i==j else rng.choice([0.01,0.04,0.05,0.07,0.09,0.1,0.14,0.21])
            mash.append((ref,names[j],d))
            if i!=j:
                mash.append((names[j],ref,d))
    rng.shuffle(mash)
    mdb=pd.DataFrame(mash,columns=["genome1","genome2","dist"])
    mdb["dist"]=mdb["dist"].astype(np.float32)
    mdb["similarity"]=1-mdb["dist"]
    mdb.to_csv(directory/"Mdb.csv",index=False)

    rows=[]
    for group in range(1,25):
        n=(group*5) % 11 + 1
        roster=[f"g{group}-{i:02}" for i in range(n)]
        for i,ref in enumerate(roster):
            for j,query in enumerate(roster):
                if i==j:
                    ani,cov=1.0,1.0
                else:
                    ani=rng.choice([0.94,0.95,0.98,0.985,0.99,0.99000001,0.995,1.0])
                    cov=rng.choice([0.399999,0.4,0.400001,0.5,0.7,1.0])
                rows.append([group,ref,query,ani,cov])
    rng.shuffle(rows)
    ndb=pd.DataFrame(rows,columns=["primary_cluster","reference","querry","ani","alignment_coverage"])
    specs=[]
    for method in ("average","complete","weighted"):
        for cut in (0.9,0.95):
            ref=source.cluster_mash_database(mdb.copy(),clusterAlg=method,P_ani=cut)[0]
            specs.append(dict(operation="primary-clusters",input="Mdb.csv",linkage=method,ani=cut,
                              output=expected(ref,"primary_cluster")))
    for alg in ("ANImf","fastANI"):
        pairs=ndb.copy()
        if alg=="ANImf":
            pairs["ani"]=pairs["ani"].astype(np.float32)
        filename=alg+"-Ndb.csv"
        pairs.to_csv(directory/filename,index=False)
        for method in ("average","complete","weighted"):
            for cut,coverage in ((0.95,0.1),(0.99,0.4),(0.975,0.4)):
                ref=source._cluster_Ndb(pairs, comp_method=alg,clusterAlg=method,S_ani=cut,cov_thresh=coverage)[0]
                specs.append(dict(operation="secondary-clusters",input=filename,linkage=method,ani=cut,
                                  minimum_coverage=coverage,algorithm=alg,output=expected(ref,"secondary_cluster")))
    save(directory/"expected.json",{"scipy":scipy.__version__,"numpy":np.__version__,"pandas":pd.__version__,"cases":specs})
    with zipfile.ZipFile(directory.with_suffix(".zip"),"x",compression=zipfile.ZIP_DEFLATED) as archive:
        for file in sorted(directory.iterdir()):
            archive.write(file,file.name)


def verify(directory,jar,receipt):
    cases=json.loads((directory/"expected.json").read_text())
    stats=[]
    jar=jar.resolve()
    with tempfile.TemporaryDirectory(prefix="drep-linkage-",dir=receipt.parent) as tmp:
        for i,case in enumerate(cases["cases"]):
            primary=case["operation"]=="primary-clusters"
            dest=Path(tmp)/str(i)
            args=["java","-jar",str(jar),"drep",case["operation"],"--pairs",str((directory/case["input"]).resolve()),
                  "--linkage",case["linkage"],"--primary-ani" if primary else "--secondary-ani",str(case["ani"]),"--out",str(dest)]
            if not primary:
                args.extend(["--algorithm",case["algorithm"],"--minimum-coverage",str(case["minimum_coverage"])])
            subprocess.run(args,check=True,stdout=subprocess.DEVNULL)
            with (dest/"Cdb.csv").open(newline="") as stream:
                rows=list(csv.DictReader(stream))
            label="primary_cluster" if primary else "secondary_cluster"
            got=[[r["genome"],r[label]] for r in rows]
            for row in ([] if primary else rows):
                if not math.isclose(float(row["threshold"]),1-case["ani"],abs_tol=1e-15) or row["cluster_method"]!=case["linkage"] or row["comparison_algorithm"]!=case["algorithm"]:
                    raise ValueError("Wrong secondary clustering metadata")
            if got!=case["output"]:
                misses=[(a,b) for a,b in zip(got,case["output"]) if a!=b]
                raise ValueError(f"Case {i} disagrees on {len(misses)} rows; {misses[:3]}")
            stats.append({**{k:v for k,v in case.items() if k not in ("output","input")},"genomes":len(got),
                          "clusters":len({r[1] for r in got}),"exact_label_and_order":True})
    save(receipt,{"status":"PASS","jar_sha256":sha(jar),"cases":stats,"original_versions":{k:v for k,v in cases.items() if k!="cases"},
                  "total_assignments":sum(s["genomes"] for s in stats),
                  "source_files":{p.name:sha(p) for p in sorted(directory.iterdir())}})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    p=commands.add_parser("prepare")
    p.add_argument("directory",type=Path)
    p=commands.add_parser("verify")
    p.add_argument("directory",type=Path)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.command=="prepare":
        prepare(args.directory)
    else:
        verify(args.directory,args.jar,args.out)
