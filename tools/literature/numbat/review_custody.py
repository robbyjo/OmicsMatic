"""Retain the public methods reference and private scientific results."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def references(root):
    source="https://raw.githubusercontent.com/kharchenkolab/NumbatAnalysis/bf181ad60fd6e7e10e1b0cf9041ac43be9864c41/"
    entries=[
        ("README.md",source+"README.md","3b12af69836edb51d9cebb81a1b431af8e19a4167becb50e174234b16f7e7968"),
        ("run_purple.sh",source+"scripts/run_purple.sh","b2df8730a886753dd6f0713f77c85fd35d8450159e132fcb86b383685778b703"),
        ("NCIN87_wgs_results_formated.csv","https://zenodo.org/records/20260649/files/NCIN87_wgs_results_formated.csv","c023cd36198a0ac406713ee28486b867382a0946bb7060e72cddc84faa572da8")]
    objects=[]
    for name,origin,expected in entries:
        p=root/"refs"/name
        uri="gs://fhs-data/joehanes/omicsmatic/references/numbat/method-benchmark/"+name
        assert digest(p)==expected
        cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],text=True,capture_output=True)
        if cp.returncode and not any(x in cp.stderr.lower() for x in ("412","precondition","conditionnotmet")):
            raise ValueError(cp.stderr)
        gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
        assert gen.isdigit()
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as proc:
            assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==expected and proc.wait()==0
        objects.append(dict(uri=uri,generation=gen,bytes=p.stat().st_size,sha256=expected,complete_readback=True,
                            source_uri=origin,restore=["gcloud","storage","cp",uri+"#"+gen,name]))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",references=objects),indent=2)+"\n")


def archive(root,dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    refs=["method.xml","WASHU-original.xml","benchmark_bulk.ipynb","benchmark_sc.ipynb","NCI-N87.ipynb","41467_2021_22804_MOESM4_ESM.xlsx","NCIN87_wgs_results_formated.csv"]
    files=[root/"refs"/n for n in refs]
    files.extend((root/"derived").glob("*.tsv"))
    files.extend((root/"packaged").glob("*/*.tsv"))
    files.extend((root/"work").glob("*.tsv"))
    files.extend(root/n for n in ("original.tsv","profiles.tsv","numeric.tsv","REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json"))
    hashes={p.relative_to(root).as_posix():digest(p) for p in files}
    assert len(hashes)==len(files) and len(files)>140
    out=dest/"paired-WGS-RNA-and-independent-scDNA.tar.gz"
    if not out.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as f: tmp=Path(f.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=3) as t:
                for p in sorted(files): t.add(p,arcname=p.relative_to(root),recursive=False)
            os.link(tmp,out)
        finally:tmp.unlink(missing_ok=True)
    actual={}
    with tarfile.open(out,"r|gz") as t:
        for member in t:
            assert member.isfile() and member.name not in actual
            with t.extractfile(member) as f:actual[member.name]=hashlib.file_digest(f,"sha256").hexdigest()
    assert actual==hashes
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=digest(out),members=hashes),indent=2)+"\n")
    receipt=dict(status="PASS",scientific_files=len(hashes),logical_bytes=sum(p.stat().st_size for p in files),archive_bytes=out.stat().st_size,
                 archive_sha256=digest(out),all_members_fully_reread=True,
                 scope="Original five-patient analysis notebooks and molecular evidence, independent NCI-N87 single-cell DNA bins, all direct and packaged interval-comparison tables.")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["reference","private"])
    p.add_argument("root",type=Path)
    p.add_argument("--destination",type=Path)
    a=p.parse_args()
    if a.action=="reference":references(a.root.resolve())
    elif a.destination:archive(a.root.resolve(),a.destination.expanduser())
    else:p.error("private requires --destination")
