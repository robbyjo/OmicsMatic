"""Lock article/code inventories and verify exact previously pinned Danish inputs."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
from urllib.request import Request, urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from admixtools.study_references import store

GCS="gs://fhs-data/joehanes/omicsmatic/references/metabat2/published-study-sources-v1/"
SR="957591d4104462ec6e52ab58d85a69798057e582"
AOA="441af48a0dc34ae00b35ef1324f5b96ebad42e18"
SOURCES={
    "P054-author-recovery.md":f"https://raw.githubusercontent.com/cmc-aau/mfd_sr_mags/{SR}/scripts/mag_recovery.md",
    "P054-Zenodo.json":"https://zenodo.org/api/records/15535748",
    "P054-source-tree.json":f"https://api.github.com/repos/cmc-aau/mfd_sr_mags/git/trees/{SR}?recursive=1",
    "P054-nitrifier-tree.json":f"https://api.github.com/repos/KalinkaKnudsen/mfd_nitrifiers/git/trees/{AOA}?recursive=1",
}


def main():
    p=ArgumentParser(description=__doc__)
    for name in ("refs","previous","out"):p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args()
    assert sha256(a.previous.read_bytes()).hexdigest()=="c57f02753e57c298212613a2ddaedb3c658957d51597db148ad40229d4b4b8a5"
    prior=json.loads(a.previous.read_bytes())["objects"]
    reused=[r for r in prior if r.get("accession") or r["name"] in {"P037-supplement-tables1-5.xlsx","P054-phylo-meta.tsv",
        "P054-samples.csv","P054-nitrososphaeraceae-ENA.tsv","GTDB-ar53-r232.tsv.gz"}]
    assert len(reused)==15
    for r in reused:
        b=(a.refs/r["name"]).read_bytes()
        assert sha256(b).hexdigest()==r["sha256"] and len(b)==r["bytes"] and r["full_generation_readback_verified"]
    records=[]
    for name,url in SOURCES.items():
        f=a.refs/name
        if not f.exists():
            with urlopen(Request(url,headers={"User-Agent":"OmicsMatic source evidence"}),timeout=45) as s:f.write_bytes(s.read())
        records.append((f,dict(name=name,source_url=url),GCS+name,None,None))
    with ThreadPoolExecutor(max_workers=4) as pool:new=list(pool.map(store,records))
    objects=reused+new
    assert all(r["full_generation_readback_verified"] for r in objects)
    a.out.write_text(json.dumps(dict(status="PASS",objects=objects,reused=len(reused),added=len(new),bytes=sum(r["bytes"] for r in objects)),indent=2)+"\n")


if __name__=="__main__":main()
