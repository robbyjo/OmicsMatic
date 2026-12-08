"""Preserve measured aggregates, source-aligned human BAMs, original BCFs, and source diagnostics privately with complete member checksum readback."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
from original_benchmark import sha

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--jar-sha",required=True);o=a.parse_args();r=o.root.resolve()
    os.umask(0o077)
    for key in ["RUNTIME","REFERENCES","INPUTS","COMPARISON","EXTENDED","CONTROLS","PUBLICATION"]:
        doc=json.loads((r/("ORIGINAL-"+key+".json")).read_text());assert doc.get("status")=="PASS"
    release=json.loads((r/"ORIGINAL-PUBLICATION.json").read_text())
    assert release["qualified_jar_sha256"]==o.jar_sha
    assert json.loads((r/"ORIGINAL-COMPARISON.json").read_text())["jar_sha256"]==release["initial_jar_sha256"]
    files=set(r.glob("ORIGINAL-*.json"));files.discard(r/"ORIGINAL-RETENTION.json");files.discard(r/"ORIGINAL-CLEANUP.json")
    for name in ["human","extended/human"]:
        base=r/name
        # Original bounded alignments include source reads with interchromosomal mates.
        # Both the measured input and DELLY's transformed single-contig input are kept.
        for glob in ["*.source.bam","*.chr21.bam","*.chr21.bam.bai","*dels.vcf.gz","*large_svs.vcf.gz","*producer-sites.bcf*","*.tsv","*.bed"]:files.update(base.glob(glob))
    for base in [r/"direct",r/"extended"]:
        for g in ["*.bcf","*.bcf.csi","*.log","input-summary.json"]:files.update(v for v in base.glob(g) if ".terminal." not in v.name)
    for base in [r/"packaged",r/"extended",r/"publication"]:
        for target in base.iterdir():
            if (target/"summary.tsv").is_file():
                for name in ["original.bcf","original.bcf.csi","original.vcf","source.log","summary.tsv","WARNINGS.md"]:
                    f=target/name
                    if f.is_file():files.add(f)
    for name in ["five-direct.bcf","five-direct.bcf.csi","five-published.vcf","direct.log","multi.tsv","multi/original.bcf","multi/original.bcf.csi","multi/original.vcf","multi/summary.tsv","multi/source.log","multi/WARNINGS.md"]:
        p=r/"additional"/name
        if p.is_file():files.add(p)
    for base in [r/"source"]:
        files.update(base.glob("*.help"))
    assert not any(p.is_symlink() for p in files)
    inventory={p.relative_to(r).as_posix():{"sha256":sha(p),"bytes":p.stat().st_size} for p in sorted(files)}
    store=Path.home()/".local/share/omicsmatic/study-results/delly/HCC1954";store.mkdir(parents=True,exist_ok=True)
    archive=store/("hcc1954-original-"+o.jar_sha[:16]+".tar")
    if not archive.exists():
        tmp=archive.with_suffix(".partial")
        with tarfile.open(tmp,"x") as tf:
            for rel in inventory:tf.add(r/rel,arcname=rel,recursive=False)
        tmp.replace(archive)
    with tarfile.open(archive,"r") as tf:
        assert set(tf.getnames())==set(inventory)
        for member in tf:
            record=inventory[member.name]
            with tf.extractfile(member) as f:actual=hashlib.file_digest(f,"sha256").hexdigest()
            assert member.size==record["bytes"] and actual==record["sha256"]
    (store/(archive.name+".members.json")).write_text(json.dumps(inventory,indent=2)+"\n")
    rec=dict(status="PASS",archive="$HOME/.local/share/omicsmatic/study-results/delly/HCC1954/"+archive.name,sha256=sha(archive),archive_bytes=archive.stat().st_size,member_count=len(inventory),member_bytes=sum(x["bytes"] for x in inventory.values()),all_members_fully_reread=True,scope="Access-restricted archive on the authorized Linux host: measured tumor and normal regional alignments, original and packaged SV calls, scientific summaries and source diagnostics. Three additional 1000 Genomes control BAMs follow the separate panel recovery record.",jar_sha256=o.jar_sha)
    (r/"ORIGINAL-RETENTION.json").write_text(json.dumps(rec,indent=2)+"\n")
if __name__=="__main__":main()
