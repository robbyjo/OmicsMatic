"""Check published classic Visium selections, browser edits and landmark fits independently."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np


def read(path):
    return json.loads(path.read_bytes())


def records(path,header=True):
    with path.open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f) if header else csv.reader(f))


def independent_mask(actions, raw, coordinates):
    flags={r[0]:r[1]=="1" for r in raw}
    labels={}
    for act in actions:
        if act["kind"]=="spots":
            ids=act["barcodes"]
        elif act["kind"]=="circle":
            x,y=act["center"]; radius=act["radius"]
            ids=[k for k,(a,b) in coordinates.items() if (x-a)**2+(y-b)**2<=radius**2]
        elif act["kind"]=="polygon":
            vertices=act["points"]
            ids=[]
            for k,(x,y) in coordinates.items():
                winding=0.0
                for a,b in zip(vertices,vertices[1:]+vertices[:1]):
                    left=complex(a[0]-x,a[1]-y);right=complex(b[0]-x,b[1]-y)
                    rot=right*left.conjugate()
                    winding+=math.atan2(rot.imag,rot.real)
                if abs(winding)>math.pi:
                    ids.append(k)
        else:
            raise ValueError("Invalid shape")
        for k in ids:
            if act["op"]=="include": flags[k]=True
            elif act["op"]=="exclude":
                flags[k]=False;labels.pop(k,None)
            elif act["op"]=="region" and flags[k]:
                labels[k]=act["label"]
            elif act["op"]=="clear-region":
                labels.pop(k,None)
    return flags,labels


def fit_check(original, report, landmarks):
    fids={(f["row"],f["col"]):f for f in original["fiducial"]}
    rows=list(csv.DictReader(landmarks.read_text().splitlines(),delimiter="\t"));design=[];target=[]
    for p in rows:
        pt=fids[int(p["row"]),int(p["col"])];x=pt["x"];y=pt["y"]
        design.extend([[x,-y,1,0],[y,x,0,1]]);target.extend([float(p["image_x"]),float(p["image_y"])])
    coef,_,rank,_=np.linalg.lstsq(design,target,rcond=None)
    assert rank==4
    a,b,tx,ty=coef
    expected=np.array([[a,-b,tx],[b,a,ty],[0,0,1]])
    assert np.max(np.abs(expected-np.array(report["transform"])))<1e-6
    delta=[]
    for key in ["oligo","fiducial"]:
        for orig,v in zip(original[key],report[key],strict=True):
            xy=expected@np.array([orig["x"],orig["y"],1])
            assert math.dist(xy[:2],[v["imageX"],v["imageY"]])<1e-6
            assert abs(v["dia"]-orig["dia"]*math.hypot(a,b)/math.hypot(*np.array(original["transform"])[:2,0]))<1e-8
            delta.append(math.dist([orig["imageX"],orig["imageY"]],[v["imageX"],v["imageY"]]))
    residual=np.array(target)-np.array(design)@coef
    return dict(landmarks=len(rows),validated_marker_centers=len(delta),maximum_shift_from_saved_pixels=max(delta),
                rms_landmark_residual_pixels=float(np.linalg.norm(residual)/math.sqrt(len(rows))))


def compare(root):
    results={}
    for sample in ["he","if","paper"]:
        f=root/"fixtures"; raw=records(f/(sample+"-positions.csv"),False)
        edit=root/(sample+"-edit")/"results"; apply=root/(sample+"-applied")/"results"
        initial=records(edit/"tissue_positions.csv"); changed=records(apply/"tissue_positions.csv")
        assert len(raw)==len(initial)==len(changed)==4992
        coords={r["barcode"]:(float(r["pxl_col_in_fullres"]),float(r["pxl_row_in_fullres"])) for r in initial}
        assert len(coords)==len(raw)
        maxdelta=0.
        for a,b in zip(raw,initial,strict=True):
            assert a[:4]==[b[k] for k in ["barcode","in_tissue","array_row","array_col"]]
            maxdelta=max(maxdelta,abs(float(a[4])-coords[a[0]][1]),abs(float(a[5])-coords[a[0]][0]))
        assert maxdelta<=0.5
        acts=read(root/(sample+"-edits.json"))["actions"]
        expected,labels=independent_mask(acts,raw,coords)
        assert expected=={r["barcode"]:r["in_tissue"]=="1" for r in changed}
        roi={r["Barcode"]:r["Region"] for r in records(apply/"barcode-regions.csv")}
        assert roi==labels and len(set(roi.values()))==2
        assert (root/(sample+"-regions.csv")).read_bytes()==(apply/"barcode-regions.csv").read_bytes()
        assert (apply/"tissue-barcodes.tsv").read_text().splitlines()==[a[0] for a in raw if expected[a[0]]]
        results[sample]=dict(spots=len(raw),originally_selected=sum(r[1]=="1" for r in raw),after_edits=sum(expected.values()),
                             region_counts={label:list(labels.values()).count(label) for label in sorted(set(labels.values()))},
                             maximum_published_coordinate_difference_pixels=maxdelta,browser_and_java_region_exports_byte_equal=True,
                             all_final_tissue_flags_and_region_assignments_equal_independent=True)
        if sample=="paper":
            assert not (apply/"alignment.json").exists()
            continue
        original=read(f/(sample+"-alignment.json"));assert read(edit/"alignment.json")==original
        final=read(apply/"alignment.json")
        assert {k:v for k,v in original.items() if k!="oligo"}=={k:v for k,v in final.items() if k!="oligo"}
        lookup={(int(r[2]),int(r[3])):r[0] for r in raw}
        for a,b in zip(original["oligo"],final["oligo"],strict=True):
            assert b.get("tissue",False)==expected[lookup[a["row"],a["col"]]]
            assert {k:v for k,v in a.items() if k!="tissue"}=={k:v for k,v in b.items() if k!="tissue"}
        for mode in ["fit","reference-fit"]:
            name=sample+("-landmarks.tsv" if mode=="fit" else "-reference-landmarks.tsv")
            fitted=read(root/(sample+"-"+mode)/"results/alignment.json")
            qual=fit_check(original,fitted,root/name)
            results[sample][mode]=qual
        assert results[sample]["reference-fit"]["maximum_shift_from_saved_pixels"]<0.01
    return results


if __name__=="__main__":
    print(json.dumps(compare(Path(sys.argv[1])),indent=2))
