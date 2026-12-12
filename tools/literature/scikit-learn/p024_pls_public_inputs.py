"""Audit the public expression/clinical join using source-published keys. Fetch only required HDF5 ranges."""
import argparse
import csv
from contextlib import contextmanager
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import zipfile

import h5py
import numpy as np
import requests

ASSETS = {
    "RADC": ("ece85f2f-a73a-439a-8d83-f07cb763ea54",6282594824),
    "MSSM": ("bd4f1702-c5c0-4f76-9717-7ffdea263043",36092365967),
}
PREFIX="https://datasets.cellxgene.cziscience.com/"
TABLES="41586_2025_9573_MOESM3_ESM.zip"
CELL_PREDICTIONS="41586_2025_9573_MOESM4_ESM.zip"


class RangeReader(io.RawIOBase):
    """Seekable, version-addressed HTTP reader with a small block cache."""
    block_size=262144

    def __init__(self,url,size):
        super().__init__()
        self.url=url
        self.size=size
        self.offset=0
        self.session=requests.Session()

    @lru_cache(maxsize=24)
    def block(self,i):
        start=i*self.block_size
        end=min(start+self.block_size-1,self.size-1)
        with self.session.get(self.url,headers={"Range":f"bytes={start}-{end}"},timeout=60) as r:
            if r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {start}-{end}/{self.size}":
                raise IOError("Server returned an unexpected HDF5 range or version")
            return r.content

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self,offset,whence=0):
        self.offset=(0,self.offset,self.size)[whence]+offset
        return self.offset

    def tell(self):
        return self.offset

    def readinto(self,buffer):
        remaining=min(len(buffer),max(0,self.size-self.offset))
        count=0
        while remaining>0:
            i,o=divmod(self.offset,self.block_size)
            block=self.block(i);n=min(remaining,len(block)-o)
            if n<=0:raise IOError("Empty range in a nonempty HDF5 read")
            buffer[count:count+n]=block[o:o+n]
            self.offset+=n;count+=n;remaining-=n
        return count

    def close(self):
        self.block.cache_clear()
        self.session.close()
        super().close()


def numeric(value,low,high):
    try:
        return low<=float(value)<=high
    except ValueError:
        return False


@contextmanager
def public_file(directory, archive, member):
    extracted = directory / Path(member).name
    if extracted.is_file():
        with extracted.open("rb") as stream:
            yield stream
    else:
        with zipfile.ZipFile(directory / archive) as bundle, bundle.open(member) as stream:
            yield stream


def audit(directory):
    member = "2024-07-15352A-s3/PsychAD_SupplementaryTable1.csv"
    with public_file(directory, TABLES, member) as stream:
        raw = stream.read()
    clinical_rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    lookup = {row["DonorID"]: row for row in clinical_rows}
    if len(lookup) != len(clinical_rows):
        raise ValueError("Nonunique Table 1 DonorID")
    with public_file(directory, CELL_PREDICTIONS, "Immune_model_predictions.csv") as stream:
        cell_keys = {row["barcode"] for row in csv.DictReader(io.TextIOWrapper(stream))}
    with h5py.File(directory/"ImmunePLS.h5ad") as m:
        fitted_donors=set(m["uns/donors"].asstr()[:])
    results={}
    for cohort,(version,size) in ASSETS.items():
        url=PREFIX+version+".h5ad"
        with RangeReader(url,size) as remote,h5py.File(remote,"r") as h:
            obs=h["obs"]
            donors=obs["donor_id/categories"].asstr()[:]
            dcode=obs["donor_id/codes"][:];classes=obs["class/categories"].asstr()[:]
            immune,=np.flatnonzero(classes=="Immune")
            mask=obs["class/codes"][:]==immune
            if np.min(dcode)<0 or np.max(dcode)>=len(donors):raise ValueError("Missing donor code")
            count=np.bincount(dcode[mask],minlength=len(donors))
            meta=[lookup[name] for name in donors]
            if any(r["Cohort"]!=cohort for r in meta):raise ValueError("Table 1 cohort differs")
            tier=np.array([r["Tier2_AD"]=="Y" for r in meta])
            paired=np.array([numeric(r["Braak"],0,6) and numeric(r["Dementia"],0,1) for r in meta])
            barcode=obs["barcodekey"]
            base=barcode["categories"] if isinstance(barcode,h5py.Group) else barcode
            same=0
            for start in range(0,len(base),131072):
                same+=sum(v in cell_keys for v in base.asstr()[start:start+131072])
            result=dict(dataset_version=version,source=url,bytes=size,total_cells=len(dcode),donors=len(donors),
                joined_table1=len(meta),direct_match_to_fitted_donor_key=len(fitted_donors & set(donors)),
                official_export_donor_key_matches=len(fitted_donors & set(obs["SubID_export_synapse/categories"].asstr()[:])),
                published_barcode_keys_examined=len(base),direct_supplementary_barcode_matches=int(same),
                immune_cells=int(count.sum()),immune_donors=int((count>0).sum()),
                tier2_donors=int(tier.sum()),tier2_immune_cells=int(count[tier].sum()),
                tier2_at_least_one_immune_cell=int((tier&(count>0)).sum()),
                tier2_complete_clinical_donors=int((tier&paired).sum()),
                tier2_complete_clinical_immune_cells=int(count[tier&paired].sum()),
                tier2_complete_clinical_min_five_donors=int((tier&paired&(count>=5)).sum()),
                tier2_complete_clinical_min_five_cells=int(count[tier&paired&(count>=5)].sum()),
                published_model_outcome_columns=all(k in obs for k in ["BRAAK_AD","Dementia"]),
                available_fold_column=any("split" in k.lower() or "fold" in k.lower() for k in obs))
            results[cohort]=result
    return dict(table1_source="https://pmc-oa-opendata.s3.amazonaws.com/PMC13600946.1/"+TABLES,
        table1_member=member,table1_member_sha256=hashlib.sha256(raw).hexdigest(),table1_donors=len(lookup),
        table1_keys_overlapping_saved_model_donors=len(set(lookup)&fitted_donors),
        archived_model_donors=len(fitted_donors),published_immune_cell_barcodes=len(cell_keys),cohorts=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    result=audit(args.source)
    with args.out.open("x",encoding="utf8") as f:
        f.write(json.dumps(result,indent=2)+"\n")
