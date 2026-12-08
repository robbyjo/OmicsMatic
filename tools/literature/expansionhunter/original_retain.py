"""Privately retain genuine HG002 inputs, benchmark extracts, and scientific outputs with per-member verification."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile
from original_setup import sha, save, CALLER

def main(root):
    os.umask(0o077)
    names=["RUNTIME","COMPARISON","DIAGNOSTICS","NATIVE-SMALL","REFERENCES"]
    checks={n:json.loads((root/f"ORIGINAL-{n}.json").read_text()) for n in names}
    assert all(v["status"]=="PASS" for v in checks.values()) and len(checks["COMPARISON"]["profiles"])==7
    jar=checks["COMPARISON"]["jar_sha256"];assert jar==checks["DIAGNOSTICS"]["jar_sha256"]==checks["NATIVE-SMALL"]["jar_sha256"]
    assert sha(CALLER)==checks["RUNTIME"]["executable_sha256"]
    files={root/f"ORIGINAL-{n}.json" for n in names}
    files.update(p for p in (root/"human").iterdir() if p.is_file())
    for pilot in root.glob("pilot-*"):
        first=json.loads((pilot/"ORIGINAL-COMPARISON.json").read_text())
        def scientific(profiles):
            return {k:{n:v for n,v in vals.items() if n not in ["source_warnings","packaged_status"]} for k,vals in profiles.items()}
        assert scientific(first["profiles"])==scientific(checks["COMPARISON"]["profiles"]) and first["independent_checks"]==checks["COMPARISON"]["independent_checks"]
        files.update(pilot.glob("ORIGINAL-*.json"))
    for name in checks["COMPARISON"]["profiles"]:
        direct=root/"direct"/name;pack=root/"packaged"/name
        for n in ["genotypes.vcf","genotypes.json","genotypes_realigned.bam"]:
            files.update([direct/n,pack/"original"/n])
        files.update([direct/"caller.log",pack/"caller.log"])
        for n in ["summary.tsv","analysis-status.json","WARNINGS.md"]:
            if (pack/n).is_file():files.add(pack/n)
    for p in (root/"native-small").rglob("*"):
        if p.is_file() and (p.suffix==".tsv" or p.name in ["analysis-status.json","WARNINGS.md"]): files.add(p)
    files.update((root/"diagnostics").glob("*/WARNINGS.md"))
    inv={p.relative_to(root).as_posix():{"size":p.stat().st_size,"sha256":sha(p)} for p in sorted(files)}
    assert len(inv)>70 and all(p.is_file() and not p.is_symlink() for p in files)
    dest=Path.home()/".local/share/omicsmatic/study-results/expansionhunter/original-20261208";dest.mkdir(parents=True,exist_ok=True)
    archive=dest/f"hg002-eh5-{jar[:16]}.tar"
    if not archive.exists():
        temp=archive.with_suffix(".partial")
        with tarfile.open(temp,"x") as tf:
            for n in inv:tf.add(root/n,arcname=n,recursive=False)
        temp.replace(archive)
    with tarfile.open(archive) as tf:
        assert set(tf.getnames())==set(inv)
        for m in tf:
            with tf.extractfile(m) as f: assert hashlib.file_digest(f,"sha256").hexdigest()==inv[m.name]["sha256"] and m.size==inv[m.name]["size"]
    save(Path(str(archive)+".members.json"),inv)
    save(root/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=jar,archive="$HOME/.local/share/omicsmatic/study-results/expansionhunter/original-20261208/"+archive.name,
         bytes=archive.stat().st_size,sha256=sha(archive),members=len(inv),member_bytes=sum(v["size"] for v in inv.values()),all_members_fully_reread=True,
         scope="HG002 regional BAM and CRAM and indices, curated catalog, independent phased and small-variant truth extracts, original and packaged per-sample outputs, graph BAMs, normalized numeric results and aggregate comparison controls. These products remain private on the authorized host."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
