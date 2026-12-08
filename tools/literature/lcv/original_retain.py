"""Retain actual aggregate GWAS inputs/estimates privately and verify every archived payload."""
import hashlib,json,os,tarfile,sys
from pathlib import Path
from original_runtime import sha,save
from original_qualify import PROFILES

def readback(archive, inventory):
    actual={}
    with tarfile.open(archive,"r:gz") as src:
        for m in src:
            assert m.isfile() and m.name in inventory and m.name not in actual
            actual[m.name]=hashlib.file_digest(src.extractfile(m),"sha256").hexdigest()
    assert actual==inventory

def main(root):
    comparison=json.loads((root/"ORIGINAL-COMPARISON.json").read_text())
    assert comparison["status"]=="PASS" and len(comparison["profiles"])==6
    assert json.loads((root/"ORIGINAL-DIAGNOSTICS.json").read_text())["status"]=="PASS"
    tag=comparison["jar_sha256"][:12]
    files=[root/"refs"/(trait+".sumstats.gz") for trait in ("height","bmi")]
    files += [root/"inputs.json",root/"input/height-bmi.tsv"]
    for name,_,_,_ in PROFILES:
        files += [root/"direct"/name/f for f in ("expected.tsv","original.rds")]
        files += [root/("packaged-"+tag)/name/f for f in ("original.rds","result.tsv","runtime.tsv")]
    for name in ("weak","borderline","nonuniform-zero-weight","quoted"):
        files += [root/("diagnostic-"+tag)/name/f for f in ("original.rds","result.tsv","runtime.tsv")]
    index={str(p.relative_to(root)):sha(p) for p in files}
    parent=Path.home()/".local/share/omicsmatic/lcv/original";parent.mkdir(parents=True,exist_ok=True,mode=0o700)
    archive=parent/("anthropometry-"+tag+".tar.gz");tmp=archive.with_suffix(".partial")
    if not archive.exists():
        with tarfile.open(tmp,"x:gz",compresslevel=4) as out:
            for key in index:out.add(root/key,arcname=key,recursive=False)
        readback(tmp,index);tmp.chmod(0o600);os.link(tmp,archive);tmp.unlink()
    readback(archive,index)
    manifest=archive.with_name(archive.name+".sha256.json");save(manifest,index);manifest.chmod(0o600)
    save(root/"ORIGINAL-RETENTION.json",dict(status="PASS",archive="$HOME/.local/share/omicsmatic/lcv/original/"+archive.name,
        archive_sha256=sha(archive),bytes=archive.stat().st_size,inventory_sha256=sha(manifest),members=len(index),
        fully_reread=True,source="Neale Lab aggregate height/BMI GWAS and source/packaged genome-wide estimates",
        restore="Extract the named member on the private analysis host. Rebuild the three exact transformed matrices with original_inputs.py, using the preserved two input GWAS and the LD reference in ORIGINAL-REFERENCES.json."))
if __name__=="__main__":main(Path(sys.argv[1]))
