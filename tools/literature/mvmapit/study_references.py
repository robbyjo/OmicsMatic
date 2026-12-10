"""Verify the public study sources and store generation-specific GCS recovery instructions."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biobambam2.capture_references import pin

SOURCES={
    "supplement-v0.0.2.zip":("https://zenodo.org/api/records/15733563/files/jdstamp%2Fsme-supplementary-v0.0.2.zip/content",130924533,"09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"),
    "supplement.pdf":("https://pmc-oa-opendata.s3.amazonaws.com/PMC12461027.1/mmc1.pdf",6797288,"f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"),
}
XML_SHA="35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a"
XML_URL="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12461027/fullTextXML"

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",type=Path,required=True)
    parser.add_argument("--frozen-xml",type=Path,required=True)
    parser.add_argument("--prefix",required=True)
    a=parser.parse_args()
    if not a.prefix.startswith("gs://"):
        parser.error("Supply a dedicated GCS reference prefix")
    a.stage.mkdir(parents=True,exist_ok=True)
    refs=[]
    def archive(path,url):
        record=pin(path,a.prefix.rstrip("/")+"/"+path.name)
        refs.append(dict(record,source_url=url))
    for name,(url,size,expected) in SOURCES.items():
        path=a.stage/name
        if not path.is_file():
            tmp=path.with_suffix(".download")
            with urlopen(url,timeout=180) as remote,tmp.open("wb") as out:
                while chunk:=remote.read(2**20):
                    out.write(chunk)
            if tmp.stat().st_size!=size or digest(tmp)!=expected:
                raise ValueError("Download checksum mismatch for "+name)
            tmp.replace(path)
        if path.stat().st_size!=size or digest(path)!=expected:
            raise ValueError("Source mismatch for "+name)
        archive(path,url)
    raw=gzip.decompress(a.frozen_xml.read_bytes())
    if hashlib.sha256(raw).hexdigest()!=XML_SHA:
        raise ValueError("Frozen XML changed")
    path=a.stage/"PMC12461027.xml"
    if path.exists() and path.read_bytes()!=raw:
        raise ValueError("Saved primary source differs")
    if not path.exists():
        path.write_bytes(raw)
    archive(path,XML_URL)
    result=dict(status="PASS",source_doi="10.1016/j.ajhg.2025.07.004",zenodo_doi="10.5281/zenodo.15733563",
                zenodo_md5="6ffdac53fc7c7a68dec5771cf9e21a3d",release_git_commit="38d6b5d45be5147141a3c85f4ccc60ef1f0f25b9",
                references=refs,scope="Original public study sources, aggregate summary statistics and the authors’ simulated example. Controlled individual UK Biobank records were not requested.")
    out=a.stage/"STUDY-REFERENCES.json"
    blob=(json.dumps(result,indent=2,ensure_ascii=False)+"\n").encode()
    if out.exists() and out.read_bytes()!=blob:
        raise ValueError("Existing generation receipt differs")
    out.write_bytes(blob)

if __name__=="__main__":
    main()
