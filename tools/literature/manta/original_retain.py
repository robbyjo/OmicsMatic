"""Retain the measured Manta workflow products and reusable recovery identities on the authorized host."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
from original_setup import sha,HUMAN,PANEL

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);o=a.parse_args();r=o.root.resolve();os.umask(0o077)
    records={name:json.loads((r/("ORIGINAL-"+name+".json")).read_text()) for name in ["COMPARISON","DIAGNOSTICS","REGIONAL","RUNTIME","REFERENCES"]}
    assert all(v["status"]=="PASS" for v in records.values()) and len(records["COMPARISON"]["callsets"])==17
    jar=records["COMPARISON"]["jar_sha256"];assert records["DIAGNOSTICS"]["jar_sha256"]==jar
    for name,digest in records["RUNTIME"]["measured_inputs"].items():assert sha(r/"human"/name)==digest
    parents={HUMAN:"35b93049393dfcfa211ec3e78646c8285e829677d419a3b55b2c04135278784b",PANEL:"abc8db2e2258e7ac9b7db292a0ec7177c3d1550e54610c6a5a62e97ad22ec55c"}
    for name,digest in parents.items():assert sha(Path(os.path.expandvars(name)))==digest
    files={r/("ORIGINAL-"+n+".json") for n in records}
    for name in ["HCC1954N.contained.bam","HCC1954T.contained.bam","HCC1954N.contained.bam.bai","HCC1954T.contained.bam.bai","windows.bed.gz","windows.bed.gz.tbi","normals.tsv"]:
        files.add(r/"human"/name)
    files.add(r/"demo.log")
    source=[r/"demo/MantaDemoAnalysis"]+[q for q in (r/"direct").iterdir() if q.is_dir()]
    installed=[q/"original" for q in (r/"packaged").iterdir() if q.is_dir()]
    for folder in [*source,*installed]:
        for f in (folder/"results").rglob("*"):
            if f.is_file():files.add(f)
        for diag in ["workflow.exitcode.txt","workflow.warning.log.txt","workflow.error.log.txt"]:
            if (folder/diag).is_file():files.add(folder/diag)
    for target in (r/"packaged").iterdir():
        if (target/"summary.tsv").exists():files.add(target/"summary.tsv")
        for n in ["WARNINGS.md","analysis-status.json"]:
            if (target/n).is_file():files.add(target/n)
    files.update((r/"diagnostics").glob("*/output/WARNINGS.md"))
    files.update((r/"diagnostics").glob("*/output/analysis-status.json"))
    files.add(r/"direct/linked-paired/workspace/pyflow.data/logs/pyflow_tasks_stderr_log.txt")
    assert all(f.is_file() and not f.is_symlink() for f in files)
    inv={f.relative_to(r).as_posix():dict(bytes=f.stat().st_size,sha256=sha(f)) for f in sorted(files)}
    store=Path.home()/".local/share/omicsmatic/study-results/manta/original-20261208";store.mkdir(parents=True,exist_ok=True)
    archive=store/("manta-results-"+jar[:16]+".tar")
    if not archive.exists():
        tmp=archive.with_suffix(".partial")
        with tarfile.open(tmp,"x") as tf:
            for n in inv:tf.add(r/n,arcname=n,recursive=False)
        tmp.replace(archive)
    with tarfile.open(archive) as tf:
        assert set(tf.getnames())==set(inv)
        for m in tf:
            with tf.extractfile(m) as f:assert m.size==inv[m.name]["bytes"] and hashlib.file_digest(f,"sha256").hexdigest()==inv[m.name]["sha256"]
    Path(str(archive)+".members.json").write_text(json.dumps(inv,indent=2)+"\n")
    receipt=dict(status="PASS",jar_sha256=jar,archive="$HOME/.local/share/omicsmatic/study-results/manta/original-20261208/"+archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,members=len(inv),member_bytes=sum(x["bytes"] for x in inv.values()),all_members_fully_reread=True,
      parent_input_archives=parents,scope="New intrachromosomal alignment inputs, full measured VCFs, tabix indexes, scientific statistics, source diagnostic, and aggregate comparison outputs. Original input distributions and the previously retained raw regional BAMs have independent verified recovery records.")
    (r/"ORIGINAL-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":main()
