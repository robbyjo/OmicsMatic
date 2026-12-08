"""Retain the measured human BAM bytes and numerical outputs with complete independent readback."""
from pathlib import Path
import hashlib
import json
import os
import sys
import tarfile
from original_setup import SAMPLES,save,sha
def retained(r):
    files=set((r/"human").glob("*.bam"))
    for prefix in ["human_*","sensitive_*","mapq100_*","merge-human*"]:
        for d in (r/"direct").glob(prefix):
            for p in d.glob("*"):
                if p.name.endswith((".json",".tsv")) and p.name!="manifest.tsv":files.add(p)
    assert len(list((r/"human").glob("*.bam")))==len(SAMPLES)
    return {str(p.relative_to(r)):sha(p) for p in sorted(files)}
def main(r):
    for n in ["COMPARISON","DIAGNOSTICS","COUNTS","RUNTIME","REFERENCES"]:
        assert json.loads((r/f"ORIGINAL-{n}.json").read_text())["status"]=="PASS"
    digest=json.loads((r/"ORIGINAL-COMPARISON.json").read_text())["jar_sha256"]
    root=Path.home()/".local/share/omicsmatic/study-results/expansionhunter-denovo/original-20261208"
    root.mkdir(parents=True,exist_ok=True,mode=0o700);tar=root/("chr20-"+digest[:16]+".tar")
    wanted=retained(r);inventory=tar.with_suffix(".inventory.json")
    if not tar.exists():
        tmp=tar.with_suffix(".partial")
        with tarfile.open(tmp,"x") as stream:
            for n in wanted:stream.add(r/n,arcname=n,recursive=False)
        tmp.replace(tar)
    with tarfile.open(tar,"r") as stream:
        members=stream.getmembers();assert len(members)==len(wanted)
        for member in members:
            with stream.extractfile(member) as raw:assert hashlib.file_digest(raw,"sha256").hexdigest()==wanted[member.name]
    save(inventory,wanted)
    save(r/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=digest,members=len(wanted),individual_bams=len(SAMPLES),archive_bytes=tar.stat().st_size,archive_sha256=sha(tar),private_archive="$HOME/"+str(tar.relative_to(Path.home())),inventory_sha256=sha(inventory),scope="Exact public human chromosome 20 BAMs and original caller scientific outputs, including individual profiles, read-support logs and measured cohort merges. Packaged outputs compare byte for byte; released example products are reproducible from the checked source generation.",verification="Fully reread every retained member and matched SHA-256 to its measured source file. Public receipts omit read names and individual result rows."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
