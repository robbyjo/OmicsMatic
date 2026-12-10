"""Verify exact immutable generations for the FAME public study/reference inputs; no objects are written."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import zipfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"biobambam2"))
from capture_references import readback

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True);p.add_argument("--inherited",type=Path,required=True)
    p.add_argument("--clock-deb",type=Path,required=True);p.add_argument("--clock-library",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if sha(a.inherited)!="518c252edb807a13ca62a79b93da4b3f75b765967e334ef8192e153e4b444201":raise ValueError("Inherited SME reuse receipt differs")
    inputs={"supplement-v0.0.2.zip":"archive.zip","supplement.pdf":"supplement.pdf","PMC12461027.xml":"paper.xml","HSmice-QTL-v1.zip":"mouse.zip"}
    refs=[]
    for r in json.loads(a.inherited.read_bytes())["references"]:
        src=a.stage/inputs[r["file"]]
        if (src.stat().st_size,sha(src))!=(r["bytes"],r["sha256"]):raise ValueError("Restored source differs: "+str(src))
        if readback(r["uri"]+"#"+r["generation"])!=(r["bytes"],r["sha256"]):raise ValueError("Generation readback failed")
        refs.append({**r,"study_local_name":src.name})
    if len(refs)!=4:raise ValueError("Incorrect reference inventory")
    clock=sha(a.clock_deb)
    if clock!="25fc8987f1f700c58603f68edd93ac03a1b7dea35da1e84509f29f444d5b11e9":raise ValueError("Unexpected clock artifact")
    with zipfile.ZipFile(a.stage/"archive.zip") as z:
        named,=[n for n in z.namelist() if n.endswith("/FAME-cfdd03f.zip")]
        source=z.read(named)
    cert=dict(status="PASS",references=refs,existing_generations_reused=4,new_objects=0,exact_full_readback_bytes=sum(r["bytes"] for r in refs),
              embedded_fame_release=dict(upstream="https://github.com/sriramlab/FAME/tree/cfdd03f241400ff9dc045370540204013d65fb99",
                  member=named,bytes=len(source),sha256=hashlib.sha256(source).hexdigest()),
              study_only_clock=dict(package="libfaketime",ubuntu_series="noble",arch="amd64",version="0.9.10-2.1",package_sha256=clock,
              library_sha256=sha(a.clock_library),source_url="https://archive.ubuntu.com/ubuntu/pool/universe/f/faketime/libfaketime_0.9.10-2.1_amd64.deb",
              restore="Download libfaketime=0.9.10-2.1 with apt-get download, check the Debian package SHA-256, then use dpkg-deb -x into a new private directory. Only the authentic GENIE_GxG process receives the fixed epoch."),
              scope="Four unmodified public source/reference objects are reused. The clock package is a recoverable experimental software dependency.")
    with a.out.open("x",encoding="utf8") as out:json.dump(cert,out,indent=2);out.write("\n")

if __name__=="__main__":main()
