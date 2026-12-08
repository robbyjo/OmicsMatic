"""Retain sample-level human FASTQs, source slices and scientific alignments only on the private host."""
import collections, hashlib, json, os, sys, tarfile
from pathlib import Path
from original_install import sha
from original_direct import PROFILES

def main(work,jar):
    comparison=json.loads((work/"ORIGINAL-COMPARISON.json").read_text())
    assert comparison["status"]=="PASS" and comparison["jar_sha256"]==sha(jar)
    assert len(comparison["alignments"])==8 and all("unmapped_reverse_records_and_warning_checked" in r for r in comparison["alignments"].values())
    contigs=json.loads((work/"contig-check/ORIGINAL-CONTIG-NAMES.json").read_text())
    files=["human/gm12878_R1.fastq.gz","human/gm12878_R2.fastq.gz","human/published.prefix","human/locus/gm12878-GEM.fastq.gz","human/locus/deposited.tsv","human/experiment.json","contig-check/ORIGINAL-CONTIG-NAMES.json"]
    for name,row in contigs["cases"].items():
        file="contig-check/"+name+"/alignment.sam";assert sha(work/file)==row["original_sam_sha256"]
        files.append(file)
    assert len(contigs["cases"])==5
    for name in PROFILES:files.append(f"direct/{name}/alignment.bam")
    for name in ("COMPARISON","HUMAN","LOCUS-REFERENCE","DIRECT","RUNTIME","INDEPENDENT","REFERENCES","SOURCE"):
        files.append("ORIGINAL-"+name+".json")
    inventory={n:{"sha256":sha(work/n),"bytes":(work/n).stat().st_size} for n in sorted(files)}
    parent=Path.home()/".local/share/omicsmatic/bwa-meth/source-qualification";parent.mkdir(parents=True,exist_ok=True,mode=0o700)
    target=parent/("gm12878-and-release-"+comparison["jar_sha256"][:16]+".tar.gz")
    if not target.exists():
        tmp=target.with_name(target.name+".incoming")
        with tarfile.open(tmp,"x:gz",compresslevel=5) as t:
            for n in sorted(inventory):t.add(work/n,arcname=n,recursive=False)
        tmp.chmod(0o600);os.link(tmp,target);tmp.unlink()
    with tarfile.open(target) as t:
        assert sorted(t.getnames())==sorted(inventory)
        for n,v in inventory.items():
            with t.extractfile(n) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==v["sha256"]
    private_inventory=target.with_name(target.name+".inventory.json");private_inventory.write_text(json.dumps(inventory,indent=2)+"\n");private_inventory.chmod(0o600)
    summary={"status":"PASS","jar_sha256":comparison["jar_sha256"],"archive_sha256":sha(target),"bytes":target.stat().st_size,"members":len(inventory),"logical_member_bytes":sum(v["bytes"] for v in inventory.values()),"complete_archive_and_every_member_verified":True,
             "private_path":"$HOME/.local/share/omicsmatic/bwa-meth/source-qualification/"+target.name,"scope":"Measured paired GM12878 reads, preserved public BAM slice and independent GEM comparison records, eight full original coordinate-sorted BAMs, five parent-owned full original contig-name control SAMs and aggregate provenance. Only public reference and software objects were stored in GCS."}
    (work/"ORIGINAL-RETENTION.json").write_text(json.dumps(summary,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
