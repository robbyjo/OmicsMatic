"""Audit the released per-cell total_counts column after ISS decoding."""
import argparse
import json
from pathlib import Path
import numpy as np
from numcodecs import get_codec
from r021_fields import Source, write_json

DATASETS = {"joint": "UpperLimb_67pcw_raw", "leg": "LowerLimb_57pcw_imputed",
            "shoulder": "Shoulder_73pcw_raw", "knee": "Knee_73pcw_imputed"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    src=Source(args.out/"refs")
    results={}
    for site,dataset in DATASETS.items():
        url="https://cellgeni.cog.sanger.ac.uk/developing-skeleton-atlas/iss/"+dataset+".zarr/obs"
        obs=json.loads(src.get(url+"/.zattrs"))
        assert "total_counts" in obs["column-order"]
        meta=json.loads(src.get(url+"/total_counts/.zarray"))
        size,=meta["shape"]
        n,=meta["chunks"]
        totals=[]
        for i in range((size+n-1)//n):
            raw=src.get(url+"/total_counts/"+str(i))
            decoded=get_codec(meta["compressor"]).decode(raw) if meta["compressor"] else raw
            totals.extend(np.frombuffer(decoded,dtype=meta["dtype"])[:min(n,size-i*n)])
        a=np.array(totals)
        assert a.size==size and np.isfinite(a).all()
        results[site]={"source":url+"/total_counts","cells":size,"minimum":float(a.min()),
                       "maximum":float(a.max()),"exactly_four":int(np.sum(a==4)),
                       "more_than_four":int(np.sum(a>4)),"below_four":int(np.sum(a<4)),
                       "non_integer_values":int(np.sum(a!=np.floor(a)))}
    write_json(args.out/"transcript-counts.json",results)
    write_json(args.out/"transcript-source-members.json",src.members)


if __name__=="__main__":
    main()
