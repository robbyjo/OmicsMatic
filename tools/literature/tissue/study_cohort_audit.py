"""Compare the 28 published Table S16 counts and independently identify the retained validation cells."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile
from xml.etree import ElementTree as ET
import h5py
import numpy as np


def run(stage):
    ns={"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(stage/"refs/supplement.zip") as z:
        sub=z.read(next(n for n in z.namelist() if "TableS16_" in n))
    with zipfile.ZipFile(io.BytesIO(sub)) as w:
        strings=["".join(z.itertext()) for z in ET.fromstring(w.read("xl/sharedStrings.xml"))]
        rows=[]
        for r in ET.fromstring(w.read("xl/worksheets/sheet1.xml")).findall(".//s:sheetData/s:row",ns):
            row=[]
            for c in r.findall("s:c",ns):
                v=c.findtext("s:v",default="",namespaces=ns);row.append(strings[int(v)] if c.get("t")=="s" and v else v)
            rows.append(row)
    baseline=json.loads((stage/"STUDY-COHORT.json").read_bytes());published=json.loads((stage/"STUDY-PUBLISHED.json").read_bytes())
    classes=rows[0][1:];assert len(classes)==14 and rows[1][0]=='Number "Near" T cell' and rows[2][0]=='Number "Near" NSC'
    totals={}
    with h5py.File(stage/"refs/P009-coronal-proximity.h5") as h:
        types=h["celltype"].asstr()[:]
        for pos,key in enumerate(("T_cell","NSC"),1):
            label=h["proximity_"+key].asstr()[:]
            count={g:int(((types==g)&(label=="Near")).sum()) for g in classes}
            expected=dict(zip(classes,map(int,rows[pos][1:])))
            far={g:int(((types==g)&(label=="Far")).sum()) for g in classes}
            totals[key]=dict(published_total=sum(expected.values()),reconstructed_total=sum(count.values()),
                             matching_cell_types=sum(count[k]==expected[k] for k in classes),
                             published_per_type=expected,reconstructed_per_type=count,far_counts=far)
            if key=="NSC":
                assert expected==published["notebook_NSC_near_cell_counts"]
                totals[key]["notebook_far_matches"]=sum(far[k]==published["notebook_NSC_far_cell_counts"][k] for k in classes)
        fine=(h["mouse_id"].asstr()[:]=="93")&(h["region"].asstr()[:]=="VEN")
        with h5py.File(stage/"refs/P009-coronal-coarse-sensitivity.h5") as old:
            coarse=(old["mouse_id"].asstr()[:]=="93")&(old["region"].asstr()[:]=="VEN")
            for k in ("counts","source_row","x","y","celltype","volume","proximity_NSC","proximity_T_cell","proximity_Neuroblast"):
                assert np.array_equal(h[k][:][fine],old[k][:][coarse]),k
        ids=h["source_row"][:][fine];assert len(ids)==267
    report=dict(status="PASS",source_table_sha256=hashlib.sha256(sub).hexdigest(),counts=totals,
                selected_minus_original=baseline["selected"]-baseline["published_rows"],source_geo_resolution="quick_setup maps the public subregion column to region before applying each threshold",
                coarse_region_only_sensitivity=json.loads((stage/"analysis/coarse-selection.json").read_bytes())["selected"],
                verified_identical_selected_ventricle_cells=267,ventricle_ids_sha256=hashlib.sha256(ids.astype("<i8").tobytes()).hexdigest(),
                note="The held-out calculation uses every selected cell in this ventricle stratum. Counts and identities of the full notebook selection cannot be recovered exactly without its original clock input.")
    (stage/"STUDY-COHORT-CHECK.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
