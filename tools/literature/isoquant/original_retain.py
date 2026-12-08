"""Retain the measured genomic inputs and original scientific results on the authorized host."""
import hashlib,json,os,sys,tarfile
from pathlib import Path
from original_profiles import PROFILES
from original_runtime import sha,save
def readback(archive,index):
    seen={}
    with tarfile.open(archive,"r:gz") as stream:
        for member in stream:
            assert member.isfile() and member.name in index and member.name not in seen
            seen[member.name]=hashlib.file_digest(stream.extractfile(member),"sha256").hexdigest()
    assert seen==index

def main(root):
    os.umask(0o077)
    rec=json.loads((root/"ORIGINAL-COMPARISON.json").read_text())
    assert rec["status"]=="PASS" and len(rec["profiles"])==len(PROFILES)
    assert all(json.loads((root/("ORIGINAL-"+n+".json")).read_text())["status"]=="PASS" for n in ("DIAGNOSTICS","REFERENCES","RUNTIME"))
    files=[root/"inputs"/name for name in ("mcf7.bam","mcf7.bam.bai","observed.fastq")]
    for name in PROFILES:
        for folder in (root/"direct-ensembl"/name/"observed",root/"packaged"/name/"original/observed"):
            files.extend(f for f in folder.iterdir() if f.is_file())
        if name=="remapping":
            for directory in (root/"direct-ensembl"/name,root/"packaged"/name/"original"):
                files.extend(f for f in directory.rglob("*") if f.is_file() and (f.suffix==".bam" or f.name.endswith(".bam.bai")))
    files.extend((root/"usable-statistics").glob("*.stats"))
    files.extend((root/"usable-statistics/run/observed").glob("*.tsv"))
    files.append(root/"direct/annotated.log")
    files.extend((root/"direct/annotated").glob("*.corrected.gtf"))
    files.append(root/"diagnostics/duplicate-annotation/caller.log")
    index={p.relative_to(root).as_posix():sha(p) for p in sorted(set(files))}
    dest=Path.home()/".local/share/omicsmatic/isoquant/original"
    dest.mkdir(mode=0o700,parents=True,exist_ok=True)
    archive=dest/("sgnex-mcf7-chr22-"+rec["jar_sha256"][:12]+".tar.gz")
    if not archive.exists():
        tmp=archive.with_suffix(".partial")
        with tarfile.open(tmp,"x:gz",compresslevel=3) as stream:
            for key in index:stream.add(root/key,arcname=key,recursive=False)
        readback(tmp,index);os.link(tmp,archive);tmp.unlink()
    readback(archive,index)
    inv=archive.with_name(archive.name+".sha256.json")
    if inv.exists():assert json.loads(inv.read_text())==index
    else:save(inv,index)
    save(root/"ORIGINAL-RETENTION.json",dict(status="PASS",archive="$HOME/.local/share/omicsmatic/isoquant/original/"+archive.name,
         bytes=archive.stat().st_size,archive_sha256=sha(archive),inventory_sha256=sha(inv),members=len(index),fully_reread=True,
         includes="Original human long reads, BAM, recovered output read mappings, count and TPM tables, model GTFs, calibration statistics and duplicate-annotation control. Reference FASTA and GTF recover separately by generation."))

if __name__=="__main__":main(Path(sys.argv[1]).resolve())
