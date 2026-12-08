"""Preserve the assembly reference, confidence intervals and scientific comparisons with full readbacks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/expansionhunter-denovo/str-truth-set-v1/"
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def reference(root):
    inventory=json.loads((root/"REVIEW-SOURCES.json").read_bytes())["objects"];items=[]
    for key in ("confidence.bed.gz","reference.bed.gz"):
        m=inventory[key];p=root/key;assert sha(p)==m["sha256"]
        uri=PREFIX+m["uri"].split("/")[-1]
        cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
        if cp.returncode and not any(x in cp.stderr.lower() for x in ("412","precondition","conditionnotmet")):raise ValueError(cp.stderr)
        gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip();assert gen.isdigit()
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as g:
            assert hashlib.file_digest(g.stdout,"sha256").hexdigest()==m["sha256"] and g.wait()==0
        items.append(dict(uri=uri,generation=gen,bytes=m['bytes'],sha256=m['sha256'],complete_readback=True,
                          source_uri=m["uri"],source_generation=m["generation"],source_md5=m["md5"],restore=["gcloud","storage","cp",uri+"#"+gen,key]))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",references=items),indent=2)+"\n")

def private(root,destination):
    os.umask(0o077);destination.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((root/"REVIEW-SOURCES.json").read_bytes())
    keep=[root/p for p in [*manifest["objects"],*manifest["software"]]]
    assert len(manifest["objects"])==28
    keep+=list((root/"direct").glob("*.truth_set_EHdn_comparison_table.tsv"))+list((root/"direct").glob("*.EHdn_results_table.with_truth_set_concordance.tsv"))
    keep+=list((root/"comparisons").glob("*.tsv.gz"))+list((root/"packaged").glob("*/*.tsv"))
    keep+=list(root.glob("REVIEW-*.json"))+[root/"truth.bed"]
    keep=sorted(set(p for p in keep if p.name!="REVIEW-RETENTION.json"))
    assert all((root/("REVIEW-"+s+".json")) in keep for s in ("PACKAGE","DIRECT","BENCHMARK","REFERENCES","SOURCES"))
    hashes={p.relative_to(root).as_posix():sha(p) for p in keep}
    archive=destination/"syndip-benchmark-comparisons.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=destination,delete=False) as fp:temp=Path(fp.name)
        try:
            with tarfile.open(temp,"w:gz",compresslevel=1) as f:
                for p in keep:f.add(p,arcname=p.relative_to(root),recursive=False)
            os.link(temp,archive)
        finally:temp.unlink(missing_ok=True)
    actual={}
    with tarfile.open(archive,"r|gz") as stream:
        for member in stream:
            assert member.isfile() and member.name not in actual
            with stream.extractfile(member) as f:actual[member.name]=hashlib.file_digest(f,"sha256").hexdigest()
    assert actual==hashes
    (destination/"inventory.json").write_text(json.dumps(dict(members=hashes,archive_sha256=sha(archive)),indent=2)+"\n")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(dict(status="PASS",archive_sha256=sha(archive),scientific_files=len(hashes),logical_bytes=sum(p.stat().st_size for p in keep),archive_bytes=archive.stat().st_size,all_members_fully_reread=True,
        scope="Private original SynDip profiles, measured calls and truth, native matched pairs and scientific tables. Sources and derived scientific outputs are fully recoverable."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["reference","private"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path)
    a=p.parse_args()
    if a.action=="reference":reference(a.root.resolve())
    elif a.destination:private(a.root.resolve(),a.destination.expanduser())
    else:p.error("private requires --destination")
