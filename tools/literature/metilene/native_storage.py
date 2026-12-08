"""Retain measured scientific products privately and verify each member by full readback."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(archive, expected):
    with tarfile.open(archive, "r:gz") as reader:
        assert set(reader.getnames()) == set(expected)
        for name, properties in expected.items():
            data = reader.extractfile(name).read()
            assert properties == [len(data), sha(data)], name


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("comparison","scales","private","receipt"):
        parser.add_argument("--"+k,required=True,type=Path)
    opt=parser.parse_args()
    comparison=opt.comparison.resolve()
    evidence=json.loads((comparison/"NATIVE-COMPARISON.json").read_bytes())
    assert evidence["status"]=="PASS"
    opt.private.mkdir(mode=0o700,parents=True,exist_ok=True)
    archive=opt.private/"human-metilene-preparation-and-filtering.tar.gz"
    selected={}
    for name in ("sparse","complete"):
        assert (comparison/(name+"-original.tsv")).read_bytes()==(comparison/(name+"-java")/"matrix.tsv").read_bytes()
        for file in ("matrix.tsv","samples.tsv"):
            selected[f"{name}/{file}"]=comparison/(name+"-java")/file
    assert json.loads((opt.scales/"NATIVE-SCALES.json").read_bytes())["jar_sha256"]==evidence["jar_sha256"]
    for name in ("counts","percent"):
        for file in ("matrix.tsv","samples.tsv"):
            selected[f"observed-{name}/{file}"]=opt.scales/name/file
    for name, record in evidence["filter"].items():
        for file in ("filtered.tsv","differences.bedGraph","summary.tsv"):
            selected[f"{name}/{file}"]=comparison/(name+"-java")/file
        suffix=".05" if name.endswith("-default") else "1.01"
        pdf = comparison/(name+"-original_qval."+suffix+".pdf")
        assert pdf.is_file() and pdf.read_bytes().startswith(b"%PDF")
        selected[f"{name}/original-plots.pdf"]=pdf
    expected={name:[file.stat().st_size,sha(file.read_bytes())] for name,file in selected.items()}
    if not archive.exists():
        with tarfile.open(archive,"x:gz") as writer:
            for name,file in sorted(selected.items()):
                writer.add(file,arcname=name,recursive=False)
        os.chmod(archive,0o600)
    verify(archive,expected)
    inventory=opt.private/"members.json"
    data=json.dumps(expected,sort_keys=True,indent=2)+"\n"
    if inventory.exists(): assert inventory.read_text()==data
    else:
        with inventory.open("x") as f:f.write(data)
        os.chmod(inventory,0o600)
    verify(archive,json.loads(inventory.read_bytes()))
    receipt={"status":"PASS","jar_sha256":evidence["jar_sha256"],"scientific_files_verified":len(expected),
             "scientific_bytes_verified":sum(v[0] for v in expected.values()),"complete_private_readback":True,
             "scope":"Four measured six-sample methylation matrices, column provenance, six numeric DMR/CpG filter results with summaries and original R plots. Identical original and Java tables share one retained copy."}
    opt.receipt.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
