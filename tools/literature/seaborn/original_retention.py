"""Retain the real public measurement derivatives and verified original scientific figures privately."""
import hashlib
import json
import os
import sys
import tarfile
from pathlib import Path

root, jar = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
digest = hashlib.file_digest
def sha(p):
    with p.open("rb") as f:
        return digest(f, "sha256").hexdigest()
report = json.loads((root/"ORIGINAL-COMPARISON.json").read_text())
assert report["status"] == "PASS" and report["jar_sha256"] == sha(jar)
products = sorted(root.glob("data/*.tsv"))
for row in report["comparisons"]:
    base = root/"packaged"/jar.name/row["release"]/row["case"]
    if sha(base/"figure.png") != row["identical_png_sha256"]:
        raise ValueError("Scientific figure changed after verification")
    products += [base/"figure.png",base/"artists.json",*sorted(base.glob("*.tsv"))]
names = [str(p.relative_to(root)) for p in products]
assert len(set(names))==len(names)
inventory = {n:sha(p) for p,n in zip(products,names)}
vault=Path.home()/".local/share/omicsmatic/seaborn/original"
vault.mkdir(parents=True,exist_ok=True,mode=0o700)
archive = vault/("published-measurements-"+sha(jar)[:16]+".tar.gz")
if not archive.exists():
    stage = vault/(archive.name+"."+str(os.getpid())+".partial")
    with tarfile.open(stage,"w:gz",compresslevel=6) as tar:
        for path,name in zip(products,names):
            tar.add(path,arcname=name,recursive=False)
    stage.chmod(0o600)
    try:
        os.link(stage, archive)
    finally:
        stage.unlink()
with tarfile.open(archive, "r:gz") as tar:
    assert tar.getnames()==names
    for name in names:
        assert digest(tar.extractfile(name),"sha256").hexdigest()==inventory[name]
manifest=archive.with_suffix(".members.json")
if not manifest.exists():
    manifest.write_text(json.dumps(inventory,indent=2)+"\n")
    manifest.chmod(0o600)
assert json.loads(manifest.read_text())==inventory
receipt=dict(status="PASS",archive="$HOME/"+str(archive.relative_to(Path.home())),bytes=archive.stat().st_size,
             sha256=sha(archive),members=len(names),full_member_sha256_readback=True,
             archive_scope="Prepared public penguin measurements and pasilla RNA-seq summaries, verified historical figures, numerical artist tables, cluster merges, display matrices and axes. Benchmark logs, direct duplicates and generated software files are disposable.",
             hash_inventory_sha256=sha(manifest),jar_sha256=sha(jar))
(root/"ORIGINAL-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")
