"""Verify reused public GCS generations and preserve only newly derived private VEST4 results."""
import argparse,hashlib,json,shutil,subprocess
from pathlib import Path
def sig(p):
    with p.open("rb") as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,"sha256").hexdigest())
def write(p,d):p.write_text(json.dumps(d,indent=2)+"\n")
def verify(p,v):assert sig(p)=={k:v[k] for k in ("bytes","sha256")}

def references(root,prior):
    old=json.loads((prior/"STUDY-REFERENCES.json").read_bytes());cust=json.loads((prior/"SOURCE-RECOVERY.json").read_bytes())
    original={}
    for k,v in old["original_sources"].items():
        source=Path(cust["P174_original_workbook"]["path"]) if k=="P174/mmc2.xlsx" else prior/k
        verify(source,v);original[k]=dict(path=str(source.resolve()),**v)
    for v in old["public_reusable_references"]:
        pin=v["uri"]+"#"+v["generation"]
        with subprocess.Popen(["gcloud","storage","cat",pin],stdout=subprocess.PIPE) as proc:
            h=hashlib.sha256();n=0
            for buf in iter(lambda:proc.stdout.read(1<<20),b""):h.update(buf);n+=len(buf)
            assert proc.wait()==0 and h.hexdigest()==v["sha256"] and n==v["bytes"]
    write(root/"SOURCE-RECOVERY.json",dict(original_sources=original,public_reusable_references=old["public_reusable_references"]))
    write(root/"STUDY-REFERENCES.json",dict(status="PASS",public_reusable_references=old["public_reusable_references"],original_sources=old["original_sources"],
        recovery="Restore Pejaver Table 2 and both P103 S1/S4 aggregates from the listed generations. All five original sources passed a full on-host readback; their local paths are in the private SOURCE-RECOVERY.json."))

def retain(root,dest):
    assert not dest.exists();rec=json.loads((root/"SOURCE-RECOVERY.json").read_bytes())
    for v in rec["original_sources"].values():verify(Path(v["path"]),v)
    dest.mkdir(mode=0o700,parents=True)
    files=[f for d in ("P103","P174","qualified") for f in (root/d).rglob("*") if f.is_file()]
    files+=list(root.glob("STUDY-*.json"))+[root/"BENCHMARK-COMPARISON.json",root/"SOURCE-RECOVERY.json"]
    inv=[]
    for f in sorted(files):
        relative=f.relative_to(root);p=dest/relative;p.parent.mkdir(mode=0o700,parents=True,exist_ok=True);shutil.copyfile(f,p);p.chmod(0o600)
        v=sig(f);verify(p,v);inv.append(dict(relative=str(relative),**v))
    path=dest/"PRIVATE-INVENTORY.json";write(path,inv);path.chmod(0o600)
    for v in json.loads(path.read_bytes()):verify(dest/v["relative"],v)
    write(root/"STUDY-PRIVATE-RETENTION.json",dict(status="PASS",files=len(inv),bytes=sum(v["bytes"] for v in inv),second_full_readback=True,
        private_inventory_sha256=sig(path)["sha256"],private_bundle=dest.name,earlier_original_readbacks=len(rec["original_sources"]),
        recovery="Use this named directory under the authorized host's study-results/vest4. PRIVATE-INVENTORY.json verifies every new file; SOURCE-RECOVERY.json lists prior original inputs and immutable GCS references."))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["references","retain"]);p.add_argument("root",type=Path);p.add_argument("location",type=Path)
    a=p.parse_args();(references if a.mode=="references" else retain)(a.root.resolve(),a.location.resolve())
