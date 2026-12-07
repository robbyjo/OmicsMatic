"""Retain verified scientific LDLR inputs/model outputs, excluding disposable logs and compiler products."""
import argparse, hashlib, json, os, tarfile, tempfile
from pathlib import Path

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","comparison","store","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args(); record=json.loads(a.comparison.read_text())
    assert record["status"]=="PASS" and len(record["cases"])>=8
    files = {str(x.relative_to(a.root)):x for x in (a.root/"inputs").rglob("*") if x.is_file()}
    for r in record["cases"]:
        d=a.root/"direct"/r["name"]
        if d.is_dir():
            for x in d.glob("result_*.txt"):files[str(x.relative_to(a.root))]=x
            assert digest(d/"result_effect.txt")==r["source_effect_sha256"]
        n=a.comparison.parent/r["name"]/"fit"
        for name in ("components.tsv","effects.tsv","heritability.tsv"):
            files[f'native/{r["name"]}/{name}']=n/name
        assert digest(n/"effects.tsv")==r["native_effect_sha256"]
    a.store.mkdir(mode=0o700,parents=True,exist_ok=True)
    checks={name:digest(x) for name,x in files.items()}
    sizes={name:x.stat().st_size for name,x in files.items()}
    dest=a.store/("ldlr-fits-"+record["jar_sha256"][:16]+".tar.gz")
    with tempfile.TemporaryDirectory(dir=a.store) as scratch:
        if not dest.exists():
            tmp=Path(scratch)/"retained.tar.gz"
            with tarfile.open(tmp,"w:gz",compresslevel=6) as archive:
                for name,x in sorted(files.items()):archive.add(x,arcname=name,recursive=False)
            tmp.chmod(0o600);os.link(tmp,dest)
    with tarfile.open(dest,"r:gz") as archive:
        assert set(archive.getnames())==set(checks)
        for member in archive:
            assert member.size==sizes[member.name]
            with archive.extractfile(member) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==checks[member.name]
    info=dict(status="PASS",jar_sha256=record["jar_sha256"],retained_files=len(files),uncompressed_bytes=sum(sizes.values()),
              compressed_bytes=dest.stat().st_size,all_members_read_back=True,
              scope="Measured public LDLR genotypes, annotation, sample covariates, null models, and original LDLR per-gene results and native per-gene products from all matched panels. Individual-level data and private member inventory remain on the authorized host.")
    a.out.write_text(json.dumps(info,indent=2)+"\n")
if __name__=="__main__":main()
