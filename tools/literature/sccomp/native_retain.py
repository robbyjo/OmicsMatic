"""Retain and fully reread the sccomp numerical benchmark evidence on its execution host."""
import hashlib
import json
import os
from pathlib import Path
import tarfile

os.umask(0o077)
root=Path("/tmp/omicsmatic-sccomp-native-20261208")
storage=Path.home()/".local/share/omicsmatic/sccomp/native-v1"
assert root.resolve()==root and storage.resolve()==storage
storage.mkdir(mode=0o700,parents=True,exist_ok=True)
archive=storage/"human-pbmc-hmc.tar.gz"
index=storage/"members.json"
def digest_stream(f): return hashlib.file_digest(f,"sha256").hexdigest()
def sha(p):
    with p.open("rb") as f:return digest_stream(f)
def record(p):
    assert p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(root)
    return {"bytes":p.stat().st_size,"sha256":sha(p)}
profiles=[root/"evidence"/label/"NATIVE-COMPARISON.json" for label in ("java-source","java-chain-mapped","pilot-chain-mapped")]
for result_path in profiles:
    result=json.loads(result_path.read_bytes())
    assert result["status"]=="PASS" and len(result["checks"])==7
files=sorted([p for p in (root/"evidence").rglob("*") if p.is_file()]+
             [root/name for name in ("native_compare.py","native_reference.R","native_fit.R","native_retain.py")])
members={str(p.relative_to(root)):record(p) for p in files}
if not archive.exists():
    tmp=archive.with_suffix(".partial")
    with tarfile.open(tmp,"x:gz",compresslevel=6) as t:
        for p in files:t.add(p,arcname=str(p.relative_to(root)),recursive=False)
    tmp.rename(archive)
seen={}
with tarfile.open(archive,"r|gz") as t:
    for m in t:
        assert m.isfile() and m.name not in seen
        with t.extractfile(m) as f:seen[m.name]={"bytes":m.size,"sha256":digest_stream(f)}
assert seen==members
if not index.exists():
    with index.open("x") as f:json.dump(members,f,indent=2);f.write("\n")
assert json.loads(index.read_bytes())==members
print(json.dumps({"status":"verified","private_archive":str(archive),"archive_bytes":archive.stat().st_size,
                  "archive_sha256":sha(archive),"private_member_index":str(index),"index_sha256":sha(index),
                  "member_count":len(members),"uncompressed_bytes":sum(v["bytes"] for v in members.values()),
                  "full_member_readback":True,"result_sha256":{p.parent.name:sha(p) for p in profiles},
                  "access":"Authorized Linux account only. Study-level raw outputs were retained on this host.",
                  "restore":"Verify archive and index hashes, then extract in a private directory. The included R and Python scripts reproduce the comparisons using sccomp 2.0.0 and the package specified in BUILD.json."},indent=2))
