"""Compare IBDseq r1206 on real pedigrees, including quality and model sensitivities."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

from review_panel import sha, REGION

PROFILES = {
    "default": ("measured", {}),
    "gt-only": ("genotypes", {}),
    "mask-gq20": ("mask-gq20", {}),
    "ld-r2-05": ("measured", {"r2max":"0.5"}),
    "lod-1": ("measured", {"ibdlod":"1"}),
    "error-001": ("measured", {"errormax":"0.01"}),
}
OPTIONS={"r2max":"--r2-max","ibdlod":"--ibd-lod","errormax":"--error-max"}
FIELDS=("samples","markers",">= minalleles","LD-thinned","segments/sample","mean IBD length","mean IBD depth")
SUFFIX=("ibd","hbd","r2.filtered","log")
ORIGINAL_SHA="6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1"


def mask(root):
    out=root/"panel"/"mask-gq20.vcf.gz"
    if out.exists():return
    with gzip.open(root/"panel"/"measured.vcf.gz","rt") as src, out.open("xb") as file, gzip.GzipFile(fileobj=file,mode="wb",mtime=0) as dest:
        for line in src:
            if not line.startswith("#"):
                x=line.rstrip("\n").split("\t");fmt=x[8].split(":")
                gi,qi=fmt.index("GT"),fmt.index("GQ")
                for i in range(9,len(x)):
                    c=x[i].split(":")
                    if len(c)>qi and c[qi]!="." and int(c[qi])<20:
                        c[gi]="./.";x[i]=":".join(c)
                line="\t".join(x)+"\n"
            dest.write(line.encode())


def log_stats(path):
    text=path.read_text()
    assert text.count("Data Statistics")==1
    values=dict(s.split(":",1) for s in text.split("Data Statistics")[1].split("Wallclock")[0].strip().splitlines() if ":" in s)
    ans={k.strip():v.strip() for k,v in values.items()}
    assert set(ans)==set(FIELDS)
    return ans


def segments(prefix,trios):
    pairs={tuple(sorted((child,parent))) for child,father,mother in trios for parent in (father,mother)}
    spouses={tuple(sorted((father,mother))) for _,father,mother in trios}
    all_info={}
    for suffix in ("ibd","hbd"):
        path=prefix.with_suffix("."+suffix)
        rows=path.read_text().splitlines();by_pair=defaultdict(list);lod=[]
        for line in rows:
            a,h1,b,h2,chrom,start,end,s=line.split("\t")
            start,end=int(start),int(end);s=float(s)
            assert 20000001<=start<=end<=20250000 and chrom=="chr22"
            assert (h1,h2)==(("0","0") if suffix=="ibd" else ("1","2"))
            assert (a!=b) == (suffix=="ibd")
            by_pair[tuple(sorted((a,b)))].append((start,end));lod.append(s)
        report=dict(segments=len(rows),pairs=len(by_pair),lod_min=min(lod,default=None),lod_max=max(lod,default=None))
        if suffix=="ibd":
            report.update(expected_parent_child_pairs=len(pairs),parent_child_pairs_called=len(pairs&by_pair.keys()),
                          parent_child_segments=sum(len(by_pair.get(p,[])) for p in pairs),
                          parental_couples_with_calls=len(spouses&by_pair.keys()),
                          other_pairs_with_calls=len(by_pair.keys()-pairs-spouses))
        all_info[suffix]=report
    return all_info


def execute(root,jar,lane):
    trios=[s.split("\t") for s in (root/"panel"/"selected-pedigrees.tsv").read_text().splitlines()[1:]]
    if lane=="original":assert sha(jar)==ORIGINAL_SHA
    mask(root)
    report={}
    for name,(file,params) in PROFILES.items():
        vcf=root/"panel"/(file+".vcf.gz");target=root/lane/name;prefix=target/"segments"
        if not target.exists():
            cmd=["java","-jar",str(jar)]
            if lane=="original":
                target.mkdir(parents=True);cmd += ["gt="+str(vcf),"out="+str(prefix),"nthreads=1"]+[f"{k}={v}" for k,v in params.items()]
            else:
                target.parent.mkdir(exist_ok=True);cmd+=["ibdseq","detect","--vcf",str(vcf),"--out",str(target),"--threads","1"]
                for key,value in params.items():cmd.extend([OPTIONS[key],value])
            log=root/(lane+"-"+name+".console")
            with log.open("xb") as stream:subprocess.run(cmd,check=True,stdout=stream,stderr=subprocess.STDOUT)
        assert all(prefix.with_suffix("."+ext).is_file() for ext in SUFFIX)
        stats=log_stats(prefix.with_suffix(".log"))
        item=dict(source=sha(vcf),log_statistics=stats,**segments(prefix,trios),r2_lines=len(prefix.with_suffix(".r2.filtered").read_text().splitlines()))
        item["scientific_sha256"]={ext:sha(prefix.with_suffix("."+ext)) for ext in SUFFIX if ext!="log"}
        if lane!="original":
            source=root/"original"/name/"segments"
            assert stats==log_stats(source.with_suffix(".log"))
            for ext in SUFFIX[:-1]:
                a,b=[p.with_suffix("."+ext).read_bytes().splitlines() for p in (prefix,source)]
                assert Counter(a)==Counter(b),("mismatch",name,ext)
            item["equal_scientific_rows_and_log_metrics"]=True
            item["byte_identical"]={ext:item["scientific_sha256"][ext]==sha(source.with_suffix("."+ext)) for ext in SUFFIX[:-1]}
        report[name]=item
    a,b=report["default"],report["gt-only"]
    assert a["log_statistics"]==b["log_statistics"] and a["scientific_sha256"]==b["scientific_sha256"]
    assert a["ibd"]["parent_child_pairs_called"]>0 and a["r2_lines"]>0
    assert a["scientific_sha256"]["ibd"]!=report["mask-gq20"]["scientific_sha256"]["ibd"]
    result=dict(status="PASS",lane=lane,jar_sha256=sha(jar),panel=json.loads((root/"panel/metadata.json").read_bytes()),profiles=report)
    (root/(lane+"-comparison.json")).write_text(json.dumps(result,indent=2)+"\n")
    print([(k,v["ibd"]["segments"],v["ibd"]["parent_child_pairs_called"],v["hbd"]["segments"],v["r2_lines"]) for k,v in report.items()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("lane",choices=("original","package"))
    a=p.parse_args();execute(a.root.resolve(),a.jar.resolve(),a.lane)
