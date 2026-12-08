"""Verify original Manta source/software releases and the pre-existing UCSC hg19 reference generation."""
import hashlib
import json
from pathlib import Path
import subprocess as sp
import sys
from original_setup import BASE,RELEASE,REF,sha

def fetch_generation(uri,gen,local,upstream,digest):
    obj=uri+"#"+gen
    md=json.loads(sp.check_output(["gcloud","storage","objects","describe",obj,"--format=json"]))
    data=sp.check_output(["gcloud","storage","cat",obj])
    assert gen==str(md["generation"]) and hashlib.sha256(data).hexdigest()==digest
    assert len(data)==int(md["size"])==local.stat().st_size and sha(local)==digest
    return dict(object=uri,generation=gen,sha256=digest,bytes=len(data),crc32c=md.get("crc32c_hash") or md.get("crc32c"),source=upstream,fully_reread=True,restore=["gcloud","storage","cp",obj,local.name])

def main():
    r=Path(sys.argv[1]).resolve();refs=[]
    for name,h in RELEASE.items():
        src=r/"references"/name;assert sha(src)==h
        uri="gs://fhs-data/joehanes/omicsmatic/references/manta/1.4.0/"+name
        info=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True,capture_output=True)
        if info.returncode:sp.run(["gcloud","storage","cp","--if-generation-match=0",src,uri],check=True)
        gen=sp.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
        refs.append(fetch_generation(uri,gen,src,BASE+name,h))
    uri,gen=REF.rsplit("#",1);refs.append(fetch_generation(uri,gen,r/"references/hg19.chr21.fa.gz","https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr21.fa.gz","1953ac4ea94b65885bb619bea88a9a0c5c3ad7a98302b3de71be319995c6f8e7"))
    (r/"ORIGINAL-REFERENCES.json").write_text(json.dumps(dict(status="PASS",references=refs,scope="Two complete original GPL vendor releases, including their authors' shipped demonstration, and the reused UCSC chr21 sequence. Independently obtained human alignments and analysis products are private."),indent=2)+"\n")
if __name__=="__main__":main()
