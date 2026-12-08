"""Keep the complete observational input, derived study inputs and original scientific outputs privately."""
import hashlib,json,os,sys,tarfile
from pathlib import Path
from original_install import digest,save

def readback(archive,index):
    seen={}
    with tarfile.open(archive,"r:gz") as src:
        for m in src:
            assert m.isfile() and m.name in index and m.name not in seen
            seen[m.name]=hashlib.file_digest(src.extractfile(m),"sha256").hexdigest()
    assert seen==index

def main(r):
    os.umask(0o077)
    get=lambda name:json.loads((r/name).read_text())
    report=get("ORIGINAL-COMPARISON.json");assert report["status"]=="PASS" and len(report["profiles"])==8
    assert get("ORIGINAL-DIAGNOSTICS.json")["status"]=="PASS" and get("ORIGINAL-REFERENCES.json")["status"]=="PASS"
    tag=report["jar_sha256"][:12]
    files=[r/"refs/pbmc3k.h5ad",*[p for p in (r/"input").rglob("*") if p.is_file()]]
    for run in report["profiles"]:
        label=run["profile"];source=r/"direct"/label
        stage=r/("packaged-"+tag)/(label+"-"+run["input_format"])
        files.extend(source/s for s in ("activities.tsv","target-links.tsv","receptor-links.tsv","expected.rds"))
        files.extend(stage/s for s in ("activities.tsv","target-links.tsv","receptor-links.tsv","original.rds","runtime.tsv"))
    for s in ("zero-receptors","zero-targets","duplicated-response","constant"):
        stage=r/("diagnostic-"+tag)/s
        files.extend(p for p in stage.glob("*") if p.name in ("runtime.tsv","original.rds","activities.tsv","target-links.tsv","receptor-links.tsv"))
    files.extend((r/"control-inputs").glob("*"))
    index={p.relative_to(r).as_posix():digest(p) for p in sorted(set(files))}
    archive_dir=Path.home()/".local/share/omicsmatic/nichenet/original"
    archive_dir.mkdir(parents=True,mode=0o700,exist_ok=True)
    archive=archive_dir/("pbmc3k-"+tag+".tar.gz")
    if not archive.exists():
        temp=archive.with_suffix(".partial")
        with tarfile.open(temp,"x:gz",compresslevel=2) as tar:
            for key in index:tar.add(r/key,arcname=key,recursive=False)
        readback(temp,index);temp.chmod(0o600);os.link(temp,archive);temp.unlink()
    readback(archive,index)
    manifest=archive.with_name(archive.name+".sha256.json")
    if manifest.exists():assert json.loads(manifest.read_text())==index
    else:save(manifest,index);manifest.chmod(0o600)
    save(r/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=report["jar_sha256"],members=len(index),
         bytes=archive.stat().st_size,archive_sha256=digest(archive),inventory_sha256=digest(manifest),fully_reread=True,
         archive="$HOME/.local/share/omicsmatic/nichenet/original/"+archive.name,
         contents="Published measured healthy-donor PBMC data, analysis inputs, source R objects, packaged outputs and selected edge cases.",
         restore="Extract named members on the authorized analysis host. Obtain all three canonical models from the exact generations in ORIGINAL-REFERENCES.json."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
