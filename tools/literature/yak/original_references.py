"""Mirror and fully read back only the eleven byte-identical public source objects used for the Yak controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import Request, urlopen
import shutil

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original
from original_runtime import VERSIONS, LICENSE_REVISION, LICENSE_ARCHIVE_SHA

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/yak/giab-mhc-v1/"


def digest(path):
    d=hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(2<<20),b""):d.update(data)
    return d.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-record",type=Path,required=True,help="Original GIAB-SOURCES.json or the published REFERENCES.json")
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mirror",action="store_true")
    a=p.parse_args()
    rows=json.loads(a.source_record.read_text())["objects"]
    sources={r['name']:{k:v for k,v in r.items() if k in {'name','source','bytes','sha256','byte_start','byte_end_inclusive','source_bytes'}} for r in rows}
    for commit,version,nb,sha in VERSIONS.values():
        name="yak-"+commit+".tar.gz"
        sources[name]=dict(name=name,source="https://codeload.github.com/lh3/yak/tar.gz/"+commit,bytes=nb,sha256=sha)
    name="yak-license-"+LICENSE_REVISION+".tar.gz"
    sources[name]=dict(name=name,source="https://codeload.github.com/lh3/yak/tar.gz/"+LICENSE_REVISION,bytes=26219,sha256=LICENSE_ARCHIVE_SHA)
    if len(sources)!=11:raise ValueError("Expected three GitHub source/license archives, two haplotigs and six public original index/byte-range objects")
    a.refs.mkdir(parents=True,exist_ok=True)

    def obtain(r):
        path=a.refs/r['name']
        if path.parent.resolve()!=a.refs.resolve() or not r['source'].startswith(('https://raw.githubusercontent.com/NCBI-Hackathons/','https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/','https://codeload.github.com/lh3/yak/')):raise ValueError("Unexpected original URL or object path")
        if not path.exists():
            headers={} if 'byte_start' not in r else {'Range':f"bytes={r['byte_start']}-{r['byte_end_inclusive']}",'Accept-Encoding':'identity'}
            with urlopen(Request(r['source'],headers=headers),timeout=180) as src,path.open('xb') as dst:
                if headers and (src.status!=206 or src.headers['Content-Range']!=f"bytes {r['byte_start']}-{r['byte_end_inclusive']}/{r['source_bytes']}"):raise ValueError("Unexpected source byte range")
                shutil.copyfileobj(src,dst,2<<20)
        if path.stat().st_size!=r['bytes'] or digest(path)!=r['sha256']:raise ValueError("Source byte verification failed: "+r['name'])
        return mirror_original(path,path.name,r,PREFIX) if a.mirror else r

    with ThreadPoolExecutor(max_workers=4) as ex:objects=list(ex.map(obtain,sources.values()))
    with a.out.open("x") as f:
        json.dump(dict(status="PASS",objects=objects,scope="Byte-identical source archives, both complete published child haplotig FASTAs, two complete parent BAM indexes, and the exact original header and adjacent compressed blocks fetched from each public NIST BAM. Generated read sequences, k-mer databases and reports remain outside the reference prefix."),f,indent=2)
        f.write("\n")


if __name__=="__main__":main()
