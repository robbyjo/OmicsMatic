"""Retain the corrected fold-class results and fully reread the popV numerical benchmark evidence on its execution host."""
import hashlib
import json
import os
from pathlib import Path
import tarfile

os.umask(0o077)
root=Path("/tmp/omicsmatic-popv-native-20261208")
storage=Path.home()/".local/share/omicsmatic/popv/native-folds-v1"
assert root.resolve()==root and storage.resolve()==storage
storage.mkdir(mode=0o700,parents=True,exist_ok=True)
archive=storage/"mouse-corrected-folds.tar.gz"
index=storage/"members.json"
def digest_stream(f): return hashlib.file_digest(f,"sha256").hexdigest()
def sha(p):
    with p.open("rb") as f:return digest_stream(f)
def record(p):
    assert p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(root)
    return {"bytes":p.stat().st_size,"sha256":sha(p)}
profiles=[root/"evidence/java-corrected/NATIVE-COMPARISON.json",root/"evidence/java-corrected/NOTEBOOK-CLASSIFIERS.json"]
for i,p in enumerate(profiles):
    result=json.loads(p.read_bytes())
    assert result["status"]=="PASS" and len(result["cases"])==(24 if i==0 else 3)
    assert result["jar_sha256"]=="157e28c055e892e5ab7f36dde1820e55f802fe7094a1a575e17d99656ec6fccc"
files=sorted([p for folder in ("evidence/java-corrected","evidence/reduced-folds") for p in (root/folder).rglob("*") if p.is_file()]+
             [root/name for name in ("native_compare.py","native_reduced_folds.py","native_fold_retain.py","export_classifier.py")])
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
                  "full_member_readback":True,"result_sha256":{p.name:sha(p) for p in profiles},
                  "access":"Authorized Linux account only. The mouse study inputs, trained models and per-cell calls are retained here.",
                  "restore":"Verify archive and index hashes, then extract in a private directory. Restore the original archive from NATIVE-RETENTION.json, then overlay this supplement. Run the included Python scripts with popV 0.2.2 and scikit-learn 0.24.2. For native_notebook.py supply the pinned P093 submodule with its Harmony dependency. BUILD.json and NATIVE-REFERENCES.json identify the executable and comparison dependencies."},indent=2))
