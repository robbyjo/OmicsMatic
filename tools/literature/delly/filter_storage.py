"""Preserve measured callsets, source comparisons and independent read-support results."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile


def digest(stream):
    return hashlib.file_digest(stream,"sha256").hexdigest()


def main(root,private,out):
    root=root.resolve();comparison=json.loads((root/"FILTER-COMPARISON.json").read_bytes())
    assert comparison["status"]=="PASS"
    names=json.loads((root/"cohorts.json").read_bytes())
    files={}
    def keep(name,path):
        assert name not in files and path.is_file()
        files[name]=path
    for cohort,c in names.items():
        original=Path(c["source_vcf"]);prepared=Path(c["vcf"])
        keep("published/"+cohort+"/"+original.name,original)
        keep("prepared/"+cohort+"/"+prepared.name,prepared)
        folder=root/"direct"/cohort
        keep("direct/"+cohort+"/samples.tsv",folder/"samples.tsv")
        for pattern in ("*.tsv","*.bcf"):
            for f in sorted(folder.glob(pattern)):
                if f.name not in ("source.bcf","samples.tsv"):
                    keep("direct/"+cohort+"/"+f.name,f)
        for f in sorted((root/"panel"/cohort).iterdir()):
            if f.is_file():keep("population-sensitivity/"+cohort+"/"+f.name,f)
        for f in sorted((root/"package"/cohort).rglob("*")):
            if f.is_file() and f.name in ("calls.vcf","evidence.tsv","summary.tsv"):
                keep("native/"+str(f.relative_to(root/"package")),f)
    for pat in ("FILTER-*.json",):
        for f in root.glob(pat):keep("verification/"+f.name,f)
    keep("verification/publication.json",root/"archive/publication.json")
    keep("verification/archive-members.json",root/"archive/release-members.json")
    reference=root/"reference/FILTER-REFERENCE.json";keep("verification/FILTER-REFERENCE.json",reference)
    indexed={name:(p.stat().st_size,digest(p.open("rb"))) for name,p in files.items()}
    private.mkdir(parents=True,exist_ok=True,mode=0o700)
    archive=private/"paired-delly-filter-comparisons.tar.gz"
    with tarfile.open(archive,"x:gz",compresslevel=6) as tar:
        for name,p in sorted(files.items()):
            tar.add(p,arcname=name,recursive=False)
    with tarfile.open(archive,"r:gz") as tar:
        assert set(tar.getnames())==set(indexed)
        for m in tar:
            assert (m.size,digest(tar.extractfile(m)))==indexed[m.name]
    (private/"full-inventory.json").write_text(json.dumps(indexed,indent=2)+"\n")
    result=dict(status="PASS",complete_readback=True,scientific_files=len(indexed),scientific_bytes=sum(s for s,_ in indexed.values()),
                private_archive_bytes=archive.stat().st_size,private_archive_sha256=digest(archive.open("rb")),jar_sha256=comparison["jar_sha256"],
                scope="Published callsets, original and Java scientific results, independent evidence and population-frequency matching decisions; full file inventory held privately.")
    out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","private","receipt"):p.add_argument(k,type=Path)
    args=p.parse_args();main(args.root,args.private,args.receipt)
