"""Retain the measured human SUPPA outputs privately, deduplicated by full content hash."""
import argparse,hashlib,io,json,os,tarfile,tempfile
from pathlib import Path
def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def preserve(r,scientific,dest):
    index={str(p.relative_to(r)):dict(sha256=digest(p),size=p.stat().st_size) for p in scientific}
    objects={meta["sha256"]:r/name for name,meta in index.items()}
    dest.parent.mkdir(exist_ok=True,parents=True);inv=json.dumps(index,sort_keys=True,indent=2).encode()
    if not dest.exists():
        temp=tempfile.NamedTemporaryFile(dir=dest.parent,prefix=".suppa-",delete=False);tmp=Path(temp.name);temp.close()
        try:
            with tarfile.open(tmp,"w:gz") as tar:
                hdr=tarfile.TarInfo("inventory.json");hdr.size=len(inv);tar.addfile(hdr,io.BytesIO(inv))
                for sha,p in sorted(objects.items()):
                    hdr=tarfile.TarInfo("objects/"+sha);hdr.size=p.stat().st_size
                    with p.open("rb") as f:tar.addfile(hdr,f)
            os.chmod(tmp,0o600);os.link(tmp,dest)
        finally:tmp.unlink(missing_ok=True)
    with tarfile.open(dest) as tar:
        assert set(tar.getnames())=={"inventory.json"}|{"objects/"+s for s in objects}
        assert tar.extractfile("inventory.json").read()==inv
        for sha in objects:assert hashlib.file_digest(tar.extractfile("objects/"+sha),"sha256").hexdigest()==sha
    return dict(archive_name=dest.name,bytes=dest.stat().st_size,sha256=digest(dest),logical_scientific_products=len(index),distinct_content_objects=len(objects),all_members_reverified=True)
def main():
    arg=argparse.ArgumentParser();arg.add_argument("root",type=Path);arg.add_argument("destination",type=Path);a=arg.parse_args();r=a.root.resolve()
    assert json.loads((r/"ORIGINAL-COMPARISON.json").read_text())["status"]=="PASS"
    assert (r/"ORIGINAL-TUTORIAL.json").exists()
    scientific=[]
    for ver in ("2.3","2.4"):
        for folder in sorted((r/"direct"/ver).iterdir()):
            if folder.is_dir():scientific.extend(f for f in sorted(folder.glob("events*")) if f.suffix not in (".log",))
    scientific.extend(r/"whole"/n for n in ("events.psi","events.dpsi","events.psivec"))
    main_archive=preserve(r,scientific,a.destination)
    scores=sorted((r/"direct").glob("*/*/events_scores.log"))
    assert len(scores)==4
    score_dest=a.destination.with_name(a.destination.name.removesuffix(".tar.gz")+"-cluster-scores.tar.gz")
    score_archive=preserve(r,scores,score_dest)
    receipt=dict(status="PASS",**main_archive,cluster_scores=score_archive,all_scientific_products=len(scientific)+len(scores),
        restore="On the authorized Linux host open the named archives under ~/.local/share/omicsmatic/suppa2/tutorial/. In each, inventory.json maps original paths to objects/<sha256>. Verify bytes against the inventory before use.")
    (r/"ORIGINAL-SCIENCE.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":main()
