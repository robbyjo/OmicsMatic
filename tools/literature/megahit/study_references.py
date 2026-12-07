"""Verify the ten original versioned Danish GenBank size reports and restore the reused public sources."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys
from urllib.request import Request, urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from admixtools.study_references import store

GCS="gs://fhs-data/joehanes/omicsmatic/references/megahit/published-study-sources-v1/"
PRIOR="8047c14691f56dbe2f34eddf7cc4f307c8d7377a01cd4edd374b0a3d769de688"
OTHER={"P037-supplement-tables1-5.xlsx","P054-samples.csv","P054-author-recovery.md","P054-Zenodo.json","GTDB-ar53-r232.tsv.gz"}


def main():
    p=ArgumentParser(description=__doc__)
    for name in ("refs","previous","out"):p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args()
    if sha256(a.previous.read_bytes()).hexdigest()!=PRIOR:raise ValueError("Previous public source manifest differs")
    reused=[r for r in json.loads(a.previous.read_bytes())["objects"] if r.get("accession") or r["name"] in OTHER]
    assert len(reused)==15
    for r in reused:
        path=a.refs/r["name"]
        assert r["full_generation_readback_verified"] and r["generation"] and path.stat().st_size==r["bytes"] and sha256(path.read_bytes()).hexdigest()==r["sha256"]
    def add(r):
        name=r["accession"]+"_stats.txt"
        url=r["source_url"].removesuffix("_genomic.fna.gz")+"_assembly_stats.txt"
        path=a.refs/name
        if not path.exists():
            with urlopen(Request(url,headers={"User-Agent":"OmicsMatic genome assembly statistics audit"}),timeout=90) as response:
                path.write_bytes(response.read())
        text=path.read_text()
        assert r["accession"] in text and "# Assembly method:" in text and "# Sequencing technology:" in text and "contig-N50" in text
        return store((path,dict(name=name,assembly_accession=r["accession"],source_url=url),GCS+name,None,None))
    with ThreadPoolExecutor(max_workers=5) as pool:
        added=list(pool.map(add,[r for r in reused if "accession" in r]))
    name="P054-metadata-source.xlsx"
    url="https://raw.githubusercontent.com/cmc-aau/mfd_metadata/b1b17d4b4e8e289c4380d878c8bf1516eb107791/analysis/releases/2025-05-28_mfd_db.xlsx"
    path=a.refs/name
    if not path.exists():
        with urlopen(url,timeout=90) as response:path.write_bytes(response.read())
    added.append(store((path,dict(name=name,source_url=url,scope="Original author sample and sequencing metadata workbook"),GCS+name,None,None)))
    objects=reused+added
    result=dict(status="PASS",prior_reference_manifest_sha256=PRIOR,reused=len(reused),added=len(added),objects=objects,bytes=sum(r["bytes"] for r in objects))
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":main()
