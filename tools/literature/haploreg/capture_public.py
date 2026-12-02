"""Capture public HaploReg v4.2 regression responses for the three catalog studies."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request,urlopen

BASE="https://pubs.broadinstitute.org/mammals/haploreg/"
PAPER_IDS=["rs6751481","rs74258942","rs10494217","rs4659153"]
PROFILES={
    "annotations": ("EUR","1.1",[*PAPER_IDS,"rs999999999999"]),
    "eur": ("EUR","0.80",["rs10494217","rs61806199","rs4659153"]),
    "afr": ("AFR","0.80",["rs10494217","rs61806199"]),
    "asn": ("ASN","0.20",["rs6751481","rs74258942"]),
    "amr": ("AMR","1",["rs10494217"]),
}

def requests():
    for profile,(pop,threshold,ids) in PROFILES.items():
        for ident in ids:
            form=dict(query=ident,ldThresh=threshold,ldPop=pop,epi="vanilla",cons="both",genetypes="both",trunc="1000",oligo="1000",submit="Submit")
            yield profile+"-"+ident+".tsv",BASE+"haploreg.php?"+urlencode(dict(form,output="text"))
            if profile!="annotations":
                yield profile+"-"+ident+".html",BASE+"haploreg.php?"+urlencode(dict(form,output="html"))
    for ident in PAPER_IDS:
        yield "detail-"+ident+".html",BASE+"detail_v4.2.php?"+urlencode(dict(query=ident,id=ident))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    root=parser.parse_args().out
    root.mkdir(exist_ok=False)
    def fetch(spec):
        name,url=spec
        with urlopen(Request(url,headers={"User-Agent":"OmicsMatic-public-qualification/1"}),timeout=90) as f:
            b=f.read(16*1024*1024+1)
        assert 0<len(b)<=16*1024*1024
        if name.endswith(".tsv"):assert b.startswith(b"chr\tpos_hg38\t"),name
        else:assert b"HaploReg" in b,name
        (root/name).write_bytes(b)
        return name,dict(source=url,bytes=len(b),sha256=sha256(b).hexdigest())
    with ThreadPoolExecutor(max_workers=2) as pool:
        files=dict(pool.map(fetch,requests()))
    (root/"sources.json").write_text(json.dumps(files,indent=2)+"\n",encoding="utf8")
    print("Verified public responses:",len(files))


if __name__=="__main__":
    main()
