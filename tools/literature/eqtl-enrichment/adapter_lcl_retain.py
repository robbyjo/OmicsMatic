"""Retain the matched human GM12878/LCL scientific inputs and source output tables with full private readback."""
import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile


def sha(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--direct",type=Path,required=True)
    p.add_argument("--packaged",type=Path,required=True)
    p.add_argument("--evidence",type=Path,required=True)
    p.add_argument("--private-destination",type=Path,required=True)
    p.add_argument("--public-receipt",type=Path,required=True)
    o = p.parse_args()
    result = json.loads(o.evidence.read_bytes())
    if result["status"] != "PASS":
        raise ValueError("Require completed comparison")
    sources = {}
    for name in ("eqtl.chr22.tsv.gz","gm12878.chr22.tsv.gz","background.chr22.bed","methods.tsv","predictions.tsv","panel.json"):
        sources["inputs/"+name] = o.panel/name
    # Keep original source results, including source-generated scientific intermediates,
    # with the packaged terminal products that were independently compared.
    for file in sorted((o.direct/"results").rglob("*")):
        if file.is_file():
            sources["direct/"+str(file.relative_to(o.direct))] = file
    for table in result["quantitative_tables"]:
        sources["packaged/"+table] = o.packaged/"original"/table
    for name in ("original-summary.json","WARNINGS.md"):
        sources["packaged/"+name] = o.packaged/name
    os.umask(0o077)
    out = o.private_destination
    out.mkdir(parents=True,exist_ok=True)
    with ExitStack() as stack:
        expected = {n:(file.stat().st_size,sha(stack.enter_context(file.open("rb")))) for n,file in sources.items()}
    def validate(archive):
        with tarfile.open(archive,"r:gz") as tar:
            names = [m.name for m in tar.getmembers()]
            assert len(names) == len(expected) and set(names) == set(expected)
            for member in tar.getmembers():
                with tar.extractfile(member) as stream:
                    assert (member.size,sha(stream)) == expected[member.name]
    path = out / "gm12878-lcl-science.tar.gz"
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=out,prefix="staging-",delete=False) as tmp:
            temp = Path(tmp.name)
        try:
            with tarfile.open(temp,"w:gz") as tar:
                for name,source in sources.items():
                    tar.add(source,arcname=name,recursive=False)
            validate(temp)
            os.link(temp,path)
        finally:
            temp.unlink(missing_ok=True)
    validate(path)
    private = dict(archive=str(path), source_files={k:{"bytes":v[0],"sha256":v[1]} for k,v in expected.items()})
    (out/"inventory.json").write_text(json.dumps(private,indent=2)+"\n",encoding="utf-8")
    with path.open("rb") as stream:
        archive_digest = sha(stream)
    receipt = dict(status="PASS",scope="Chromosome 22 annotation and eQTL inputs, original statistical outputs, intervals, score curves, and matched packaged results",
                   retained_files=len(expected),uncompressed_bytes=sum(v[0] for v in expected.values()),
                   archive_bytes=path.stat().st_size,archive_sha256=archive_digest,full_private_readback=True,
                   comparison_sha256=hashlib.sha256(o.evidence.read_bytes()).hexdigest())
    o.public_receipt.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
