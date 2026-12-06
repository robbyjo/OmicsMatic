"""Restore the public paper inputs and freeze two additional GEO cell matrices and a registered image."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from urllib.request import urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/saw/public-study-v1/"


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def prepare(a):
    adrenal=json.loads(a.adrenal.read_text())["objects"]
    face=json.loads(a.face.read_text())["C01939A4.h5ad"]
    atlas=next(r for r in json.loads(a.independent.read_text())["objects"] if r["relative"].endswith("/HumanStereoSeqAllSamples.h5ad"))
    a.out.mkdir(mode=0o700,exist_ok=True,parents=True)
    def load(row):
        name=row["uri"].split("/")[-1]; path=a.out/name
        if not path.exists():
            temp=path.with_name(name+".restoring")
            subprocess.run(["gcloud","storage","cp",row["uri"]+"#"+row["generation"],temp],check=True)
            assert temp.stat().st_size==row["bytes"] and sha(temp)==row["sha256"]
            temp.rename(path)
        assert path.stat().st_size==row["bytes"] and sha(path)==row["sha256"]
        return dict(name=name,source=row.get("source_url",row.get("source")),uri=row["uri"],generation=row["generation"],
                    bytes=path.stat().st_size,sha256=row["sha256"],full_generation_readback_verified=True,
                    restore=["gcloud","storage","cp",row["uri"]+"#"+row["generation"],name])
    def geo(acc,image=False):
        url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="+acc+"&targ=self&form=text&view=brief"
        record=urlopen(url,timeout=60).read().decode()
        suffix="ssDNA_tissue_regist.tif.gz" if image else "adjusted.cellbin.h5ad"
        links=[s.split(" = ")[1] for s in record.splitlines() if s.startswith("!Sample_supplementary_file") and s.endswith(suffix)]
        assert len(links)==1
        source=links[0].replace("ftp://","https://",1); path=a.out/(acc+(".ssDNA.tif.gz" if image else ".adjusted.cellbin.h5ad"))
        if not path.exists():
            temp=path.with_name(path.name+".downloading")
            with urlopen(source,timeout=300) as stream,temp.open("wb") as dest:
                size=int(stream.headers["Content-Length"]);shutil.copyfileobj(stream,dest,1024*1024)
            assert temp.stat().st_size==size
            temp.rename(path)
        with path.open("rb") as f:
            magic=f.read(8)
            assert (magic.startswith(b"\x1f\x8b") if image else magic==b"\x89HDF\r\n\x1a\n")
        row=dict(name=path.name,source=source,geo_record=url,bytes=path.stat().st_size,sha256=sha(path))
        return mirror_original(path,path.name,row,PREFIX)
    with ThreadPoolExecutor(5) as pool:
        jobs=[pool.submit(load,r) for r in [adrenal[-1],face,atlas,*adrenal[:-1]]]
        jobs.extend(pool.submit(geo,a) for a in ["GSM8874476","GSM8874477"])
        jobs.append(pool.submit(geo,"GSM8874477",True))
        rows=[r.result() for r in jobs]
    assert len(rows)==len({r["name"] for r in rows})==9
    a.receipt.write_text(json.dumps(dict(status="PASS",objects=rows,all_generation_readbacks_verified=True,
        total_bytes=sum(x["bytes"] for x in rows),new_derived_results_uploaded=False),indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for arg in ("adrenal","face","independent","out","receipt"):
        ap.add_argument("--"+arg,type=Path,required=True)
    prepare(ap.parse_args())
