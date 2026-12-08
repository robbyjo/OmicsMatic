"""Extract complete two-cell-type slices of the P009 coronal and matched external Allen cohorts.

Read each original source once using the immutable public URL. Check its full digest,
then retain the original values, donor, age and coordinates for selected cells.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import h5py
import numpy as np
import requests
import time
from study_inputs import column, texts


def run(stage,source):
    if source=="coronal":
        m=next(x for x in json.loads((stage/"refs/zenodo.json").read_bytes())["files"] if x["key"]=="aging_coronal.h5ad")
        url,size,md=m["links"]["self"],m["size"],m["checksum"]
    else:
        title="BrainAgingSpatialAtlas_MERFISH"+("_LPS" if source=="LPS" else "")
        d=next(x for x in json.loads((stage/"refs/allen.json").read_bytes())["datasets"] if x["title"]==title);a=d["assets"][0]
        url,size,md=a["url"],a["filesize"],None
    b=io.BytesIO();sha=hashlib.sha256();h=hashlib.md5()
    if source=="coronal":
        block=64<<20
        def read(lo):
            hi=min(size,lo+block)-1
            for attempt in range(4):
                r=requests.get(url,headers={"Range":f"bytes={lo}-{hi}"},timeout=(30,240))
                if r.status_code==429:
                    time.sleep(max(60,int(r.headers.get("Retry-After",60))))
                    continue
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {lo}-{hi}/{size}"
                assert len(r.content)==hi-lo+1
                return r.content
            raise RuntimeError("Zenodo range limit persisted. Retry later.")
        with ThreadPoolExecutor(8) as ex:
            for chunk in ex.map(read,range(0,size,block)):b.write(chunk);sha.update(chunk);h.update(chunk)
    else:
        with requests.get(url,stream=True,timeout=(30,240)) as r:
            r.raise_for_status()
            for chunk in r.iter_content(8<<20):b.write(chunk);sha.update(chunk);h.update(chunk)
    assert b.tell()==size and (not md or md=="md5:"+h.hexdigest())
    b.seek(0);counts={}
    with h5py.File(b) as f:
        ref=source=="coronal";obs=f["obs"]
        labels=column(obs,"celltype" if ref else "cell_type")
        genes=column(f["var"],"_index" if ref else "feature_name")
        coords=f["obsm/spatial" if ref else "obsm/X_spatial_coords"][:]
        keys=("mouse_id","age","celltype","cohort","volume","center_x","center_y") if ref else ("donor_id","age","cell_type","cell_type_annot","slice","tissue")
        meta={k:column(obs,k) for k in keys if k in obs}
        namedata="P009-coronal-" if ref else "Allen-"+source+"-"
        for label,slug in [("T cell","T-cell"),("OPC" if ref else "oligodendrocyte precursor cell","OPC")]:
            ids=np.flatnonzero(labels==label);counts[slug]=len(ids);dst=stage/"data"/(namedata+slug+".h5")
            if dst.exists():
                with h5py.File(dst) as prior:assert prior.attrs["source_sha256"]==sha.hexdigest() and np.array_equal(prior["source_row"][:],ids)
                continue
            with h5py.File(dst,"x") as out:
                texts(out,"source_row",ids);texts(out,"genes",genes);texts(out,"spatial",coords[ids])
                for k,v in meta.items():texts(out,k,v[ids])
                rows=[]
                for start in range(0,len(labels),16384):
                    used=ids[(ids>=start)&(ids<start+16384)]
                    if len(used):rows.append(f["X"][start:start+16384][used-start])
                texts(out,"X",np.concatenate(rows));out.attrs.update(source=url,source_size=size,source_sha256=sha.hexdigest())
    q=dict(source=source,source_url=url,source_bytes=size,verified_md5=h.hexdigest(),source_sha256=sha.hexdigest(),counts=counts)
    (stage/"analysis"/("samples-"+source+".json")).write_text(json.dumps(q,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",type=Path);ap.add_argument("source",choices=["coronal","LPS","AGING"]);a=ap.parse_args();run(a.stage,a.source)
