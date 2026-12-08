"""Privately retain measured CIRI source and packaged products and verify every archived byte."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tarfile
from original_initial import RUNS
from original_profiles import PROFILES
from original_resources import save,sha

STORE=Path.home()/".local/share/omicsmatic/ciri/original"


def main(stage,jar):
    d=stage.resolve()
    final=sha(jar)
    assert json.loads((d/"ORIGINAL-COMPARISON.json").read_text())["jar_sha256"]==final
    assert json.loads((d/"ORIGINAL-DIAGNOSTICS.json").read_text())["status"]=="PASS"
    selection=set()

    def take(path):
        assert path.is_file() and (path.resolve().is_relative_to(d) or path.is_symlink()),path
        selection.add(path.relative_to(d).as_posix())

    def study_tables(root):
        if not root.is_dir():return
        for p in root.rglob("*"):
            if not p.is_file():continue
            name=p.name
            if name.endswith((".gtf",".bed",".ciri","_genes.list")) or name in {
                "summary.tsv","analysis-status.json","WARNINGS.md","analysis-manifest.json"
            }:take(p)

    for name in ("original_inputs.py","original_initial.py","original_profiles.py","original_compare.py",
                 "original_diagnostics.py","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json",
                 "ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-INTERIM.json","ORIGINAL-RESTORE.json","chr1.yml"):
        take(d/name)
    take(d/"observed/source-manifest.json")
    for s in RUNS:
        for mate in (1,2):take(d/"observed"/f"{s}_{mate}.fq.gz")
        q=d/"direct"/s
        for b in [q/"align"/(s+".sorted.bam"),q/"circ"/(s+"_denovo.sorted.bam")]:
            take(b);take(Path(str(b)+".bai"))
        take(d/"direct"/(s+".log"));study_tables(q)
    take(d/"direct/observed.sam");take(d/"direct/measured.ciri")
    for profile in PROFILES:
        for scope in ("independent","packaged"):
            q=d/scope/profile;study_tables(q)
            for log in [q/"caller.log",d/scope/(profile+".log")]:
                if log.is_file():take(log)
    for name in ("standalone-high","bundled-high","standalone-low","standalone-none"):
        take(d/"packaged-global-config-pilot"/name/"original/calls.ciri")
    study_tables(d/"diagnostics");take(d/"diagnostics/absent-site.bed")
    for p in [d/"diagnostics/direct-no-overlap.log",d/"diagnostics/packaged-no-overlap/caller.log"]:
        if p.is_file():take(p)
    STORE.mkdir(parents=True,exist_ok=True,mode=0o700)
    archive=STORE/("endogenous-"+final[:16]+".tar.gz")
    inventory=archive.with_name(archive.name+".members.json")
    hashes={n:sha(d/n) for n in sorted(selection)}
    if not archive.exists():
        tmp=archive.with_name(archive.name+".writing")
        with tmp.open("xb") as out,gzip.GzipFile(fileobj=out,mode="wb",compresslevel=2,mtime=0) as gz,tarfile.open(fileobj=gz,mode="w|") as stream:
            for n in sorted(hashes):
                src=d/n;t=tarfile.TarInfo(n);t.mode=0o600;t.size=src.stat().st_size
                with src.open("rb") as fd:stream.addfile(t,fd)
        tmp.rename(archive)
    with tarfile.open(archive) as stream:
        observed={m.name:hashlib.file_digest(stream.extractfile(m),"sha256").hexdigest() for m in stream if m.isfile()}
    assert hashes==observed
    save(inventory,hashes)
    record=dict(status="PASS",jar_sha256=final,private_archive="$HOME/.local/share/omicsmatic/ciri/original/"+archive.name,
                archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,members=len(hashes),all_members_reread=True,
                member_inventory=inventory.name,member_inventory_sha256=sha(inventory),
                scope="Private measured sequencing prefixes and direct genomic/junction evidence for two published HEK293 libraries; source and packaged GTFs, gene expression, candidate tables and reporting controls. Reusable inputs are separately generation-pinned.")
    save(d/"ORIGINAL-RETENTION.json",record);save(STORE/"ORIGINAL-RETENTION.json",record)
    print(record["members"],record["archive_bytes"],flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);a=p.parse_args();main(a.stage,a.jar)
