"""Restore immutable sources and mirror reusable public COAST-SS input tables to GCS."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import requests
from original_install import SOURCE, AUTHOR, SCRIPTS, sha

GCS="gs://fhs-data/joehanes/omicsmatic/references/allelicseries/dual-release-v1/"
QTL="2eebe0e3a1a8d86cc2e45f956e136e0a92c4a673"
HEAD="f7c182fc2ef25d78476ab97022db1160c7631e8c"
URL="https://cloud.r-project.org/src/contrib/"
qtl="https://raw.githubusercontent.com/kbroman/qtl/"+QTL+"/"
urls={
 "AllelicSeries_0.1.1.2.tar.gz":URL+"Archive/AllelicSeries/AllelicSeries_0.1.1.2.tar.gz",
 "AllelicSeries_0.1.1.5.tar.gz":URL+"AllelicSeries_0.1.1.5.tar.gz",
 "RNOmni_1.0.1.2.tar.gz":URL+"RNOmni_1.0.1.2.tar.gz",
 "hyper.RData":qtl+"data/hyper.RData","hyper.Rd":qtl+"man/hyper.Rd","qtl-DESCRIPTION":qtl+"DESCRIPTION"}
expected=dict(SOURCE,**{"hyper.RData":"881cebf7cc1b66886f2873099b6d0b87cb4c996f3552de2f97e9da24542609dc",
                        "hyper.Rd":"8c47420142e0878735bd67e345991a41397c6f8c5197859dfee400bff48ed09e",
                        "qtl-DESCRIPTION":"0198e34e6f8eb006af63198b865ca3f25dd7761a2fb4fef28b78f29acc745fd2"})

def source(root,name):
    url=urls[name];r=requests.get(url,timeout=90)
    if r.status_code==404 and name in SOURCE:
        url=URL+"Archive/"+name.split("_")[0]+"/"+name
        r=requests.get(url,timeout=90)
    r.raise_for_status();known=expected[name]
    if hashlib.sha256(r.content).hexdigest()!=known:raise ValueError("Upstream source mismatch: "+name)
    path=root/"refs"/name
    if path.exists() and sha(path)!=known:raise ValueError("Existing source differs")
    if not path.exists():path.write_bytes(r.content)
    return dict(path="refs/"+name,source=url,sha256=known,bytes=len(r.content))


def compare_code(root,version):
    package=root/"src"/version/"AllelicSeries"
    pins=AUTHOR[version]
    files=[p for sub in ("R","src") for p in sorted((package/sub).glob("*")) if p.is_file()]
    def match(f):
        rel=f.relative_to(package).as_posix()
        url="https://raw.githubusercontent.com/insitro/AllelicSeries/"+pins+"/"+rel
        resp=requests.get(url,timeout=90);resp.raise_for_status()
        if hashlib.sha256(resp.content).hexdigest()!=sha(f):raise ValueError("Scientific source body mismatch in "+rel)
        return rel
    with ThreadPoolExecutor(max_workers=6) as executor:verified=list(executor.map(match,files))
    return dict(version=version,author_commit=pins,cran_mirror_commit=SCRIPTS[version],scientific_sources_verified=verified)

def mirror(root,record):
    name=record["path"];target=root/name;expected=record["sha256"];uri=GCS+name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(target),uri],capture_output=True,text=True)
    if cp.returncode and not any(s in cp.stderr for s in ("412","conditionNotMet","precondition")):
        raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    gen=str(meta["generation"])
    crc=meta.get("crc32c_hash",meta.get("crc32c"))
    if int(meta["size"])!=target.stat().st_size or not crc:
        raise ValueError("Incorrect GCS file metadata: "+name)
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as verify:
        got=hashlib.file_digest(verify.stdout,"sha256").hexdigest()
        if verify.wait() or got!=expected:
            raise ValueError("GCS generation checksum mismatch: "+name)
    record.update(uri=uri,generation=gen,crc32c=crc,full_generation_readback_verified=True,
                  restore=["gcloud","storage","cp",uri+"#"+gen,name])
    return record


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--include-benchmarks",action="store_true");p.add_argument("--mirror",action="store_true")
    a=p.parse_args();root=a.root.resolve();(root/"refs").mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=4) as executor:
        rows=list(executor.map(lambda f:source(root,f),urls))
        checked=[]
        if a.include_benchmarks:
            for version in AUTHOR:
                checked.append(compare_code(root,version))
                for case in ("mouse","vignette-three","vignette-four","vignette-genotype"):
                    if version=="0.1.1.5" and case=="mouse":
                        for filename in ("input.tsv","ld.tsv"):
                            if sha(root/"bench"/version/case/filename)!=sha(root/"bench"/"0.1.1.2"/case/filename):
                                raise ValueError("Expected identical measured benchmark between releases")
                        continue
                    for filename in ("input.tsv","ld.tsv"):
                        f=root/"bench"/version/case/filename
                        rows.append(dict(path=f.relative_to(root).as_posix(),source="original_benchmarks.R",
                                         version=version,sha256=sha(f),bytes=f.stat().st_size))
        if a.mirror:rows=list(executor.map(lambda r:mirror(root,r),rows))
    a.out.write_text(json.dumps(dict(status="PASS",releases=list(AUTHOR),observed_reference_revision=QTL,
                                    version_source_comparisons=checked,files=rows,bytes=sum(r["bytes"] for r in rows)),indent=2)+"\n")
