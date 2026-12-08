"""Retain actual human inputs, Stan CSVs, model objects and validated tables with independent byte readback."""
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tarfile
from original_runtime import save,sha
DEST=Path.home()/".local/share/omicsmatic/study-results/sccomp/original-20261208"

def verify(path,inventory):
    with tarfile.open(path,"r:*") as archive:
        assert len(archive.getmembers())==len(inventory)
        for m in archive.getmembers():
            assert m.isfile() and m.name in inventory
            assert hashlib.file_digest(archive.extractfile(m),"sha256").hexdigest()==inventory[m.name]

def main(root):
    comparison=json.loads((root/"ORIGINAL-COMPARISON.json").read_text())
    dg=json.loads((root/"ORIGINAL-DIAGNOSTICS.json").read_text())
    assert dg["jar_sha256"]==comparison["jar_sha256"] and dg["status"]==comparison["status"]=="PASS"
    files=set((root/"human").glob("*"))
    files.update((root/"prediction").glob("*.tsv"))
    for case in comparison["profiles"]:
        name=case["name"]
        direct=root/("direct-"+name)
        prefix="paper" if name.startswith("p145-") else "base"
        packaged=root/(prefix+"-"+name)
        files.update([direct/"test.rds",direct/"source-test.tsv"])
        files.update(direct.rglob("*.csv"))
        files.update((packaged/"original").rglob("*.csv"))
        files.update((packaged/"original").glob("*.tsv"))
        files.update([packaged/"original/fit.rds",packaged/"original/restore.R"])
        files.update((packaged).glob("*.tsv"))
        files.update([packaged/"posterior-draws.tsv.gz",packaged/"WARNINGS.md",root/("interchange-"+name)/"tests.tsv"])
    DEST.mkdir(0o700,parents=True,exist_ok=True)
    archive=DEST/("human-sccomp-"+comparison["jar_sha256"][:16]+".tar.gz")
    index=archive.with_name(archive.name+".inventory.json")
    inventory={str(p.relative_to(root)):sha(p) for p in sorted(files)}
    if archive.exists():
        assert index.exists() and json.loads(index.read_text())==inventory
    else:
        with tarfile.open(archive,"x:gz",compresslevel=2) as tar:
            for k in inventory:tar.add(root/k,arcname=k,recursive=False)
        archive.chmod(0o600)
        save(index,inventory)
        index.chmod(0o600)
    verify(archive,inventory)
    save(root/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=comparison["jar_sha256"],bytes=archive.stat().st_size,
         private_archive="$HOME/"+str(archive.relative_to(Path.home())),archive_sha256=sha(archive),
         member_inventory_sha256=sha(index),fully_reread_members=len(inventory),complete_human_source_fits=len(comparison["profiles"]),
         scope="GEO deposited donor and cell data, paper count/proportion sensitivities, original and packaged fitted R objects with raw CSV, tested effects, generated prediction oracle, and numeric native comparisons. Software caches and disposable validation controls excluded."))
    summaries=DEST/"aggregate-records"
    summaries.mkdir(mode=0o700,exist_ok=True)
    for name in ["ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-INITIAL.json","ORIGINAL-RETENTION.json"]:
        target=summaries/name
        if not target.exists():
            shutil.copyfile(root/name,target)
            target.chmod(0o600)
        assert sha(target)==sha(root/name)
if __name__=="__main__":main(Path(sys.argv[1]))
