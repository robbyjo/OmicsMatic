"""Verify that the warning-qualified package reproduces the original native result tables."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

root=Path(sys.argv[1]).resolve()
jar=Path(sys.argv[2]).resolve()
evidence=root/"evidence"
inp=evidence/"inputs"
out=root/sys.argv[3] if len(sys.argv)>3 else root/"warning-build-replay"
if out.parent!=root or out.name not in ("warning-build-replay","release-build-replay"):raise ValueError("Unexpected output directory")
out.mkdir(mode=0o700)
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def call(case,operation,arguments):
    dest=out/case
    cmd=["java","-jar",str(jar),"numbat",operation,"--out",str(dest)]
    for k,v in arguments.items():cmd.extend(["--"+k,str(v)])
    with (out/(case+".log")).open("w") as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    before=evidence/"java"/case
    names=sorted(p.name for p in before.glob("*.tsv"))
    assert names and names==sorted(p.name for p in dest.glob("*.tsv"))
    for name in names:assert sha(before/name)==sha(dest/name),case+"/"+name
    return {name:{"sha256":sha(dest/name),"bytes":(dest/name).stat().st_size} for name in names}
cases={}
for mode,extra in [("default",{}),("depth",{"nu":0,"min-depth":12})]:
    cases["bulk-"+mode]=call("bulk-"+mode,"allele-bulk",{"input":inp/"alleles.tsv",**extra})
for mode,name in [("fixed","sites-fixed.tsv"),("variable","sites.tsv")]:
    cases["phase-"+mode]=call("phase-"+mode,"allele-hmm",{"input":inp/name})
cases["segment"]=call("segment","allele-segment",{"input":inp/"sites.tsv"})
for mode in ("combined","paired"):
    cases["joint-"+mode]=call("joint-"+mode,"joint-posterior",{"input":inp/(mode+".tsv")})
cases["clone"]=call("clone","clone-posterior",{"clones":inp/"clones.tsv","expression":inp/"expression.tsv","alleles":inp/"allele-post.tsv"})
result={"status":"PASS","earlier_jar_sha256":json.loads((evidence/"NATIVE-COMPARISON.json").read_bytes())["jar_sha256"],
        "final_jar_sha256":sha(jar),"byte_identical_tsv_count":sum(map(len,cases.values())),"cases":cases}
(out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
print(result["byte_identical_tsv_count"],"matching native tables")
