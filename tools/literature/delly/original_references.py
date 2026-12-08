"""Install the published serial executable, recover the tagged source and certify their GCS generations."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import tarfile
import urllib.request

BIN="delly_v0.7.6_linux_x86_64bit"
TAG="6ef8c8b78d61b9a931586504bcd48d190c5d4e98"
RECORDS=[
 ("source",BIN,"https://github.com/dellytools/delly/releases/download/v0.7.6/"+BIN,"5648c442354b3274e0c8af330409d90d1e6d1b0cce5fed46b321169e9aa6157b"),
 ("source","delly-6ef8c8b.tar.gz","https://codeload.github.com/dellytools/delly/tar.gz/"+TAG,"0ef990309e55206de3d6a697f0b35c908e779859a930a368d786e5d1c1930ac3"),
 ("references","hg19.chr21.fa.gz","https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr21.fa.gz","1953ac4ea94b65885bb619bea88a9a0c5c3ad7a98302b3de71be319995c6f8e7")]
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    args=argparse.ArgumentParser();args.add_argument("root",type=Path);args.add_argument("--archive-references",action="store_true");o=args.parse_args();r=o.root.resolve()
    os.umask(0o077)
    results=[]
    for folder,name,source,digest in RECORDS:
        p=r/folder/name;p.parent.mkdir(parents=True,exist_ok=True)
        if not p.exists():urllib.request.urlretrieve(source,p)
        assert sha(p)==digest,name
        if o.archive_references:
            uri="gs://fhs-data/joehanes/omicsmatic/references/delly/0.7.6/"+name
            probe=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True)
            if probe.returncode:sp.run(["gcloud","storage","cp","--if-generation-match=0",p,uri],check=True)
            md=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]));obj=uri+"#"+str(md["generation"])
            raw=sp.check_output(["gcloud","storage","cat",obj]);assert hashlib.sha256(raw).hexdigest()==digest and len(raw)==int(md["size"])==p.stat().st_size
            results.append(dict(object=uri,generation=str(md["generation"]),bytes=len(raw),sha256=digest,crc32c=md.get("crc32c_hash") or md.get("crc32c"),source=source,full_generation_verified=True,restore=["gcloud","storage","cp",obj,name]))
    rt=Path.home()/".local/opt/omicsmatic/delly/0.7.6/bin/delly";rt.parent.mkdir(parents=True,exist_ok=True)
    if not rt.exists():shutil.copyfile(r/"source"/BIN,rt);rt.chmod(0o755)
    assert sha(rt)==RECORDS[0][-1]
    version=sp.check_output([rt,"--version"],stderr=sp.STDOUT,text=True).strip()
    assert version=="Delly version: v0.7.6"
    with tarfile.open(r/"source"/RECORDS[1][1]) as tar:
        lic=tar.extractfile(next(n for n in tar.getnames() if n.endswith("/LICENSE"))).read()
    assert hashlib.sha256(lic).hexdigest()=="c61f12da7cdad526bdcbed47a4c0a603e60dbbfdaf8b66933cd088e9132c303f"
    runtime=dict(status="PASS",upstream_tag="v0.7.6",upstream_commit=TAG,source_sha256=RECORDS[1][-1],license="GNU General Public License, version 3",license_sha256=hashlib.sha256(lic).hexdigest(),binary="Upstream serial Linux x86_64 release",binary_sha256=sha(rt),version=version,installed_path="$HOME/.local/opt/omicsmatic/delly/0.7.6/bin/delly",bcftools=sp.check_output(["bcftools","--version"],text=True).splitlines()[0],samtools=sp.check_output(["samtools","--version"],text=True,errors="replace").splitlines()[0])
    (r/"ORIGINAL-RUNTIME.json").write_text(json.dumps(runtime,indent=2)+"\n")
    if o.archive_references:(r/"ORIGINAL-REFERENCES.json").write_text(json.dumps(dict(status="PASS",reusable_references=results),indent=2)+"\n")
if __name__=="__main__":main()
