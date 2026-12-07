"""Pin the exact study inputs, and read every immutable GCS generation in full."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys
from urllib.parse import urlencode

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from admixtools.study_references import store
from study_soil_inputs import ACCESSIONS, get

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/drep/published-study-sources-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/"
DANISH=PMC+"PMC12823411.1/41586_2025_9794_MOESM"
ROSTER="https://raw.githubusercontent.com/cmc-aau/mfd_sr_mags/957591d4104462ec6e52ab58d85a69798057e582/analysis/datasets/mfd-sr-mags_meta.tsv"
WORKFLOW="https://raw.githubusercontent.com/KalinkaKnudsen/mfd_nitrifiers/441af48a0dc34ae00b35ef1324f5b96ebad42e18/R_scripts/04_AOA_genome_quantification.R"


def main():
    p=ArgumentParser(description=__doc__)
    for key in ("references","soil-sources","out"):
        p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args()
    ena=a.references/"P054-nitrososphaeraceae-ENA.tsv"
    fields=ena.read_text().splitlines()[0].split("\t")
    ena_url="https://www.ebi.ac.uk/ena/portal/api/search?"+urlencode(dict(result="assembly",
        query='study_accession="PRJNA1071982" AND tax_tree(1643678)',fields=",".join(fields),format="tsv",limit=0))
    simple=[
        ("P037-supplement-tables1-5.xlsx",PMC+"PMC10764277.1/41586_2023_6838_MOESM3_ESM.xlsx","P037 quality and prevalence aggregate tables"),
        ("P054-phylo-meta.tsv",ROSTER,"P054 pinned author representative roster and cluster sizes"),
        ("P054-samples.csv",DANISH+"8_ESM.csv","P054 source sample barcode and environment crosswalk"),
        ("P054-AOA.csv",DANISH+"5_ESM.csv","P054 supplementary taxonomy background"),
        ("P054-protologues.xlsx",DANISH+"10_ESM.xlsx","P054 supplementary taxonomy background"),
        ("GTDB-ar53-r232.tsv.gz","https://data.gtdb.ecogenomic.org/releases/release232/232.0/ar53_metadata_r232.tsv.gz","GTDB R232 archaeal taxonomy and CheckM2 quality"),
        (ena.name,ena_url,"ENA family-level assembly metadata, 120 records; dated response ordering is retained"),
        ("P054-quantification.R",WORKFLOW,"P054 pinned author script documenting candidate secondary cluster IDs"),
    ]
    specs=[]
    for name,url,role in simple:
        path=a.references/name
        if not path.exists():
            path.write_bytes(get(url))
        specs.append((path,dict(name=name,source_url=url,scope=role),PREFIX+name,None,None))
    rows=json.loads(a.soil_sources.read_bytes())["records"]
    assert tuple(r["accession"] for r in rows)==ACCESSIONS
    for r in rows:
        url=r["source_url"]
        name=url.rsplit("/",1)[1]
        record=dict(name=name,source_url=url,scope="Danish environmental soil Nitrosotalea genome",accession=r["accession"],
                    source_md5=r["source_md5"],biosample=r["biosample"],habitat=r["soil_habitat"])
        specs.append((a.references/name,record,PREFIX+name,None,r["source_sha256"]))
    with ThreadPoolExecutor(max_workers=5) as pool:
        objects=list(pool.map(store,specs))
    assert len(objects)==18 and all(r["generation"] and r["full_generation_readback_verified"] for r in objects)
    assert all(r["source_md5"]==r["md5"] for r in objects if "source_md5" in r)
    a.out.write_text(json.dumps(dict(status="PASS",objects=objects,bytes=sum(r["bytes"] for r in objects)),indent=2)+"\n")


if __name__=="__main__":
    main()
