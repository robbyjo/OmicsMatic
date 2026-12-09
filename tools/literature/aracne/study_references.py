"""Check each unmodified public P134 input against its verified GCS generation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143584/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
BUCKET = "gs://fhs-data/joehanes/omicsmatic/references/"
BASE = BUCKET + "aracne/P134-v1/"
EXISTING = BUCKET + "viper-activity/P134-v1/"
# The versioned source URL, expected bytes, SHA-256, and any already-archived version.
INPUTS = {
    "GSE143584_CUMC_PDAC_Interactome_Counts.tab.gz": (GEO+"suppl/GSE143584_CUMC_PDAC_Interactome_Counts.tab.gz",64401673,"1197c57cdc980586d0cd0ad33da46981c22e569e39266f380e9bdde28aeee9a6",None),
    "GSE143584_batch_edit.xlsx": (GEO+"suppl/GSE143584_batch_edit.xlsx",14527,"0b5bece36ae20709c18a7ae134008468848efc734b9684610eb1beab5cc2e858",None),
    "GSE143584_family.soft.gz": (GEO+"soft/GSE143584_family.soft.gz",17782,"b8ef4d15d5886b39f36a1f4d06b1456497e68d4dee6af72cec36e633a5899a40",None),
    "figshare-13160078-v2.json": ("https://api.figshare.com/v2/articles/13160078/versions/2",2998,"a4464aaa38b6f69d353217c6225e53092286af561e8d9773bef588b2b9889258",None),
    "figshare-datacite-v2.json": ("https://api.datacite.org/dois/10.6084/m9.figshare.13160078.v2",6653,"2514ab5832effac483fdbe5da8bd3b35d385a7c3b572c5f63dbba759a0d85bea",None),
    "CUMC-Enet.rds": ("https://ndownloader.figshare.com/files/25424993",5610603,"d42dc8a2994c2ca287891c18f53dea569d8a8a468f9c8da1e1aaa61fddcc8927",None),
    "PMC10055246.3.xml": (PMC+"PMC10055246.3/PMC10055246.3.xml",171551,"1f4851d1e098bb8da8e3e9f66dc2e47ac530f38a6fc653bfa3184ac166f7e7e4",None),
    "41588_2026_2714_MOESM2_ESM.pdf": (PMC+"PMC13553295.1/41588_2026_2714_MOESM2_ESM.pdf",452569,"8e472e51c63d28dc789a337148a66db98fc03f43b4c05cd59a5b30dd652afb53",None),
    "41588_2026_2714_MOESM1_ESM.pdf": (PMC+"PMC13553295.1/41588_2026_2714_MOESM1_ESM.pdf",1638997,"8073d2bc0d0d240bc47366df4926b678323b5a4c5070a814b5cea38a2b21d266","1796845262484357"),
    "41588_2026_2714_MOESM3_ESM.xlsx": (PMC+"PMC13553295.1/41588_2026_2714_MOESM3_ESM.xlsx",2043348,"ec05e24e2b5f9c384cb7b806f78607bd662bd93940d98b10fb8c1aef0a95d4ec","1796845278187237"),
}


def archive(directory):
    result = []
    for name, (url, size, digest, generation) in INPUTS.items():
        path = directory / name
        if not path.is_file():
            with urllib.request.urlopen(url, timeout=120) as response:
                content = response.read(size + 1)
            if len(content) != size or hashlib.sha256(content).hexdigest() != digest:
                raise ValueError("Source changed: "+name)
            with path.open("xb") as f:
                f.write(content)
        data = path.read_bytes()
        if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Local source changed: "+name)
        uri = (EXISTING if generation else BASE) + name
        object_uri = uri+"#"+generation if generation else uri
        describe = ["gcloud","storage","objects","describe",object_uri,"--format=json"]
        stat = subprocess.run(describe,capture_output=True)
        if stat.returncode and generation is None:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True)
            stat = subprocess.run(describe,capture_output=True)
        stat.check_returncode()
        info = json.loads(stat.stdout)
        version = str(info["generation"])
        if generation and generation != version:
            raise ValueError("Unexpected generation: "+name)
        versioned = uri+"#"+version
        if subprocess.check_output(["gcloud","storage","cat",versioned]) != data:
            raise ValueError("Restored bytes differ: "+name)
        row = dict(local_name=name,source=url,bytes=size,sha256=digest,uri=uri,generation=version,
                   gcs_crc32c=info["crc32c_hash"],full_generation_readback=True,
                   restore=["gcloud","storage","cp",versioned,name])
        if name == "CUMC-Enet.rds":
            if hashlib.md5(data).hexdigest() != "23858105a4419e1476a2db1f99df033a":
                raise ValueError("Figshare MD5 mismatch")
            row.update(authors=["Carlo Maurer","Kenneth Olive"],doi="10.6084/m9.figshare.13160078.v2",
                       figshare_file_id=25424993,figshare_md5="23858105a4419e1476a2db1f99df033a",
                       rights="CC BY 4.0",rights_source="https://api.datacite.org/dois/10.6084/m9.figshare.13160078.v2")
        result.append(row)
    return {"paper":"P134","objects":result}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("references", type=Path)
    p.add_argument("out", type=Path)
    args=p.parse_args()
    args.references.mkdir(exist_ok=True, parents=True)
    result = archive(args.references)
    with args.out.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
