"""Restore source-pinned SUPPA2 and public tutorial input, then verify immutable GCS generations."""
import argparse, concurrent.futures, hashlib, json, subprocess, urllib.request
from pathlib import Path
from original_direct import DATA, REF, SRC
SHA={
    "SUPPA-v2.3.tar.gz": "53db517e5af6b7a78b419f8f907b16e429680cdb481cc8b1eb9d59d6126e8646",
    "SUPPA-v2.4.tar.gz": "8ab612a7123f49697c3dfdbbd52322e0612c592b1fda3c1e667b6e4f8a40d509",
    "Homo_sapiens.GRCh37.75.formatted.gtf.gz": "abb4120f5bf285acda35ae576d2e17dd7ba82c48a16c8a2a346881cce52d2948",
    "hg19_ensembl_events_all_events.ioe.gz": "efd6cf476dd42a49ea154871f2fa22ec6fbc711c884aec64b99dc0035eaf4325",
    "iso_tpm_formatted.txt.gz": "ffefe52315908238200fbe0f5623aa0f474f2dea5499910665067706468295c1",
    "Busskamp_multicondition.SE.dpsi.gz": "df7d4ab2a423f5e8f2ae36a77d6917000b513afa9b98bbaaa1a2b6a6805c8be8",
    "Busskamp_multicondition.SE.psivec.gz": "0384813909ccd43c82459274aa9d76710916f346198e9eff6809f7723dcdc504",
    "TRA2_diffSplice.dpsi.gz": "d5ba59f28432e9052ffcc022ff3e42e74bdef40eefe83a2396a036d36eecb85a"
}
GCS="gs://fhs-data/joehanes/omicsmatic/references/suppa2/"
def digest(path):
    with path.open("rb") as src:return hashlib.file_digest(src,"sha256").hexdigest()
def main():
    arg=argparse.ArgumentParser();arg.add_argument("root",type=Path);a=arg.parse_args();refs=a.root/"refs";refs.mkdir(exist_ok=True,parents=True)
    urls={Path(n).name:"https://raw.githubusercontent.com/comprna/SUPPA_supplementary_data/"+DATA+"/"+n for n in REF.values()}
    urls.update({"SUPPA-v"+v+".tar.gz":"https://codeload.github.com/comprna/SUPPA/tar.gz/"+rev for v,rev in SRC.items()})
    def one(item):
        name,source=item; local=refs/name
        if not local.exists():urllib.request.urlretrieve(source,local)
        assert digest(local)==SHA[name],name
        uri=GCS+name;proc=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(local),uri],capture_output=True,text=True)
        if proc.returncode and not any(x in proc.stderr.lower() for x in ["412","precondition","conditionnotmet"]):raise RuntimeError(proc.stderr)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        gen=str(meta["generation"]);assert int(meta["size"])==local.stat().st_size
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as p:
            assert hashlib.file_digest(p.stdout,"sha256").hexdigest()==SHA[name] and p.wait()==0
        return dict(name=name,source=source,uri=uri,generation=gen,size=local.stat().st_size,crc32c=meta.get("crc32c_hash",meta.get("crc32c")),sha256=SHA[name],full_readback=True,restore=["gcloud","storage","cp",uri+"#"+gen,"refs/"+name])
    with concurrent.futures.ThreadPoolExecutor(4) as ex:rows=list(ex.map(one,sorted(urls.items())))
    (a.root/"ORIGINAL-REFERENCES.json").write_text(json.dumps(dict(status="PASS",bytes=sum(x["size"] for x in rows),objects=rows),indent=2)+"\n")
if __name__=="__main__":main()
