"""Retain complete measured inputs and source interval/coefficient results in private scientific storage."""
from pathlib import Path
import hashlib,json,os,tarfile,sys
from original_install import sha
from original_profiles import PROFILES

def main(work):
    comparison=json.loads((work/"ORIGINAL-COMPARISON.json").read_text())
    assert comparison["status"]=="PASS" and len(comparison["profiles"])==len(PROFILES)
    assert json.loads((work/"ORIGINAL-DIAGNOSTICS.json").read_text())["status"]=="PASS"
    retained=Path.home()/".local/share/omicsmatic/ibis/source-qualification"
    retained.mkdir(parents=True,exist_ok=True,mode=0o700)
    name="public-genotype-ibd-"+comparison["jar_sha256"][:16]+".tar.gz"
    target=retained/name
    files=[work/"observed/panel.json",work/"large/verified-tiled.seg",
           *[work/"observed"/("cohort."+ext) for ext in ("bed","bim","fam")],
           *[work/"large"/("cohort."+ext) for ext in ("bed","bim","fam")]]
    for case in PROFILES:
        files+=sorted((work/"direct"/case).glob("ibis.*"))
    for tile in sorted((work/"large").glob("tile*")):
        files.extend(sorted(tile.glob("ibis.*"))); files.append(tile/"keep.txt")
    for receipt in ("ORIGINAL-REFERENCES.json","ORIGINAL-RUNTIME.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-LARGE-PANEL.json"):
        files.append(work/receipt)
    inventory={str(p.relative_to(work)):{"sha256":sha(p),"bytes":p.stat().st_size} for p in files}
    if not target.exists():
        pending=retained/(name+".tmp")
        with tarfile.open(pending,"x:gz") as dest:
            for member in sorted(inventory): dest.add(work/member,arcname=member,recursive=False)
        pending.chmod(0o600)
        os.link(pending,target);pending.unlink()
    with tarfile.open(target) as src:
        assert sorted(src.getnames())==sorted(inventory)
        for member in src.getnames():
            with src.extractfile(member) as fh: assert hashlib.file_digest(fh,"sha256").hexdigest()==inventory[member]["sha256"]
    private_inventory=retained/(name+".inventory.json")
    private_inventory.write_text(json.dumps(inventory,indent=2)+"\n");private_inventory.chmod(0o600)
    report={"status":"PASS","scope":"Complete public measured panels, direct original scientific products, all six pair-coverage subsets and documentation. Scientific products are stored in a private archive, with aggregate results in Git.",
            "path":"$HOME/.local/share/omicsmatic/ibis/source-qualification/"+name,"sha256":sha(target),"bytes":target.stat().st_size,"members":len(inventory),
            "all_member_hashes_verified":True,"logical_member_bytes":sum(v["bytes"] for v in inventory.values()),"jar_sha256":comparison["jar_sha256"]}
    (work/"ORIGINAL-RETENTION.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
