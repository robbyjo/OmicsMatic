"""Persist measured model products privately and verify all bytes from the compressed bundle."""
import argparse,hashlib,json,os,tarfile
from pathlib import Path

def digest(f):
    return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",required=True,type=Path);p.add_argument("--private",required=True,type=Path)
    a=p.parse_args();root=a.work.resolve();out=a.private.resolve();out.mkdir(parents=True,exist_ok=True);os.chmod(out,0o700)
    files=set()
    for pat in ("CEU/{}/{}","FIN/{}/{}"):
        for sub,wild in (("VCF","*.vcf.gz"),("IBD","*.ibd.gz"),("IBD","*.hbd.gz"),("HIST","*.ibd.hist")):
            files.update(root.glob(pat.format(sub,wild)))
    for pat in ("inputs/*/*.ibd.hist","inputs/*.tsv","direct/*/*.tsv","direct/*/summary.json","fitted/*/*.tsv","fitted/*/summary.json","packaged/*/*.tsv","ref/four-arms.tsv","human-calls.json","cases.json","MODEL-COMPARISON.json"):
        files.update(root.glob(pat))
    assert all(f.is_file() and not f.is_symlink() for f in files)
    bundle=out/"model-results.tar.gz"
    expected={}
    with tarfile.open(bundle,"x:gz",compresslevel=4) as t:
        for f in sorted(files):
            key=f.relative_to(root).as_posix()
            with f.open("rb") as stream:expected[key]=[f.stat().st_size,digest(stream)]
            t.add(f,arcname=key,recursive=False)
    seen=set()
    with tarfile.open(bundle) as t:
        for mem in t:
            assert mem.isfile() and mem.name not in seen
            assert expected[mem.name]==[mem.size,digest(t.extractfile(mem))]
            seen.add(mem.name)
    assert seen==set(expected)
    (out/"restoration.json").write_text(json.dumps(expected,indent=2)+"\n")
    public=dict(status="PASS",scope="Public human filtered genotype arms and observed segment calls, measured and simulated histograms, original and native expected counts, residuals and fitted histories.",files=len(files),uncompressed_bytes=sum(v[0] for v in expected.values()),archive_bytes=bundle.stat().st_size,full_member_readback=True)
    (root/"MODEL-RETENTION.json").write_text(json.dumps(public,indent=2)+"\n");print(json.dumps(public))

if __name__=="__main__":main()
