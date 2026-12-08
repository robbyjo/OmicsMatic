"""Evaluate all ten unique, complementary three-versus-three partitions of the observed healthy samples."""
import argparse,csv,hashlib,itertools,json,subprocess,tempfile
from pathlib import Path
def run(root,binary):
    matrix=root/"chr21-depth5.tsv";positive=root/"direct/chr21-depth5.tsv"
    groups={};out=root/"partitions";out.mkdir(mode=0o700,exist_ok=False)
    def summary(p):
        rows=[r.split("\t") for r in p.read_text().splitlines() if r]
        return dict(regions=len(rows),strict=sum(float(r[3])<.01 and abs(float(r[4]))>.1 and int(r[5])>=10 and int(r[2])>int(r[1]) for r in rows))
    with matrix.open("rb") as f:header=f.readline().decode().strip().split("\t");body=f.read()
    for k,other in enumerate(itertools.combinations(range(1,6),2)):
        a=(0,*other)
        if a==(0,1,2):
            groups["reported_cell_labels"]=summary(positive);continue
        tmp=out/"matrix.tmp";outname=out/f"partition-{k}.tsv"
        names=[("Bcell" if i in a else "Mono")+"_"+v.split("_",1)[1] for i,v in enumerate(header[2:])]
        try:
            with tmp.open("wb") as f:f.write(("\t".join([*header[:2],*names])+"\n").encode());f.write(body)
            cmd=[str(binary),"-a","Bcell","-b","Mono","-m","10","-d","0.1","-M","300","-t","1","-c","1","-s","26061981","-v","0.7","-f","1",str(tmp)]
            with outname.open("wb") as stdout,(out/f"partition-{k}.log").open("wb") as stderr:subprocess.run(cmd,stdout=stdout,stderr=stderr,check=True)
            groups["mixed_partition_"+str(k)]=summary(outname)
        finally:tmp.unlink(missing_ok=True)
    assert len(groups)==10
    original=groups["reported_cell_labels"]["strict"];others=[v["strict"] for k,v in groups.items() if k!="reported_cell_labels"]
    return dict(status="PASS",replicates_per_group=3,unique_unordered_partitions=10,observed_strict_count=original,
        mixed_strict_counts=sorted(others),partitions_reaching_or_exceeding_observed=1+sum(v>=original for v in others),
        scope="All ten unique groupings of six fixed profiles were scored with the original 0.2-8 de novo caller on chromosome 21 at complete coverage >=5. Identical sample columns and measurements were retained and only the group labels changed. The exact rank has limited resolution with three samples per group.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("binary",type=Path);a=p.parse_args()
    (a.root/"STUDY-PARTITIONS.json").write_text(json.dumps(run(a.root.resolve(),a.binary.resolve()),indent=2)+"\n")
