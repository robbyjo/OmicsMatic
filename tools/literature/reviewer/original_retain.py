"""Retain and verify private scientific records of the public HG002 graph-alignment analyses."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile
from original_inputs import HG,LOCI,PROFILES,save,sha

def verify_archive(archive,inventory):
    with tarfile.open(archive) as tf:
        assert len(tf.getnames())==len(inventory) and set(tf.getnames())==set(inventory)
        for m in tf:
            assert m.isfile()
            with tf.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==inventory[m.name]

def main(r):
    cmp=json.loads((r/"ORIGINAL-COMPARISON.json").read_text())
    diag=json.loads((r/"ORIGINAL-DIAGNOSTICS.json").read_text())
    assert cmp["status"]==diag["status"]=="PASS" and cmp["jar_sha256"]==diag["jar_sha256"]
    items=[]
    for case in PROFILES:
        d=r/"direct"/(case+("-750" if case=="HG002-path" else ""))
        items.extend(d/n for n in ["plot.metrics.tsv","plot.phasing.tsv",*[f"plot.{l}.svg" for l in LOCI]])
        items.extend(r/"inputs/direct"/case/n for n in ["genotypes.vcf","genotypes.json","sorted.bam","sorted.bam.bai"])
        items.append(r/"packaged"/case/"figures.tsv")
    items.extend(r/"inputs/human"/n for n in ["catalog.json","truth-repeat.vcf.rows","truth-tier1.bed.rows","truth-small.json"])
    items.extend(r/"direct/HG002-path"/n for n in ["caller.log","plot.phasing.tsv","plot.metrics.tsv"])
    items.extend(r/"diagnostics"/n for n in ["one-unpaired.bam","one-unpaired.bam.bai","one-unpaired/figures.tsv",
        "one-unpaired/original/plot.AR.svg","one-unpaired/original/plot.metrics.tsv","one-unpaired/original/plot.phasing.tsv"])
    inv={str(p.relative_to(r)):sha(p) for p in items};assert len(items)==len(inv)
    prior=json.loads((r/"ORIGINAL-RUNTIME.json").read_text())["previous_HG002_archive_sha256"]
    assert sha(HG)==prior
    dest=Path.home()/".local/share/omicsmatic/study-results/reviewer/original-20261208"
    dest.mkdir(mode=0o700,parents=True,exist_ok=True)
    tar=dest/("hg002-"+cmp["jar_sha256"][:16]+".tar.gz")
    if not tar.exists():
        tmp=tar.with_suffix(".partial")
        with tarfile.open(tmp,"w:gz",compresslevel=3) as tf:
            for p in items:tf.add(p,arcname=str(p.relative_to(r)),recursive=False)
        verify_archive(tmp,inv);tmp.rename(tar)
    verify_archive(tar,inv)
    meta=tar.with_suffix(".inventory.json")
    if meta.exists():assert json.loads(meta.read_text())==inv
    else:save(meta,inv)
    save(r/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=cmp["jar_sha256"],archive="$HOME/"+str(tar.relative_to(Path.home())),
        bytes=tar.stat().st_size,archive_sha256=sha(tar),inventory_sha256=sha(meta),fully_reread_members=len(inv),
        earlier_expansionhunter_inputs_archive_sha256=prior,scope="Private graph alignments and indexes, original measured-genome SVGs and numeric tables, the original flank-mismatch result, and the removed-mate sensitivity. Each matching packaged scientific product can be restored from its original counterpart. Per-sample inputs and results remain in the authorized private scientific archive."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
