"""R020 public organoid composition sensitivity from the Zenodo 14161275 HNOCA atlas and Supplementary Tables 1/3."""
import argparse
import csv
import io
import json
import hashlib
import random
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

COLUMNS = ("annot_region_rev2", "annot_level_1", "assay_differentiation", "bio_sample")
ALIASES = {"EC": "Endothelial cell", "MC": "Mesenchyme", "NC Derivatives": "Neural crest derivatives"}


def sheet(book, name):
    """Read the named OOXML sheet, keeping column letters for sparse rows."""
    with zipfile.ZipFile(io.BytesIO(book)) as z:
        ids = {r.get("Id"): r.get("Target").lstrip("/") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        node, = (s for s in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet") if s.get("name") == name)
        target = ids[next(v for k,v in node.attrib.items() if k.endswith("}id"))]
        root = ET.fromstring(z.read(target if target.startswith("xl/") else "xl/"+target))
        for row in root.findall(".//{*}sheetData/{*}row"):
            cells = {}
            for c in row.findall("{*}c"):
                val = c.find("{*}v")
                if val is not None and val.text is not None:
                    col = re.fullmatch(r"([A-Z]+)\d+", c.get("r"))[1]
                    cells[col] = strings[int(val.text)] if c.get("t") == "s" else val.text
            if cells:
                yield cells


def workbooks(path):
    with zipfile.ZipFile(path) as z:
        members = [z.read(next(k for k in z.namelist() if k.endswith(f"Table_S{n}.xlsx"))) for n in (1,3)]
    rows = sheet(members[0], "Protocol")
    header = next(rows)
    design = {name: set() for k,name in header.items() if k not in ("A","B","C")}
    for row in rows:
        if re.match(r"^\d+-", row.get("A","")):
            term = re.sub(r"[\s\-/]", "_", re.sub(r"^\d+-", "", row["A"]))
            for k,value in row.items():
                if k not in ("A","B","C") and value:
                    design[header[k]].add(term)
    rows = sheet(members[1], "Regularized LM")
    assert next(rows) == {"A":"Morphogen groups","B":"Estimated coefficient","C":"Cell type/region label"}
    published = {(r["A"],r["C"]):float(r["B"]) for r in rows}
    return design, published


def observations(atlas, extracted):
    if atlas:
        import h5py
        with h5py.File(atlas) as f:
            return [(f["obs"][k]["categories"].asstr()[:].tolist(), f["obs"][k]["codes"][:]) for k in COLUMNS]
    return [(json.loads((extracted/(k+".json")).read_text()), np.load(extracted/(k+".npy"),allow_pickle=False)) for k in COLUMNS]


def tsv(path, header, rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def prepare(atlas, extracted, source_zip, out):
    design, published = workbooks(source_zip)
    features = sorted({m for m,_ in published})
    regions = sorted({r for _,r in published})
    assert len(features)==15 and len(regions)==17 and len(published)==255
    assert set(features)==set.union(*design.values())
    pairs = observations(atlas,extracted)
    rname,cname,pname,sname = (p[0] for p in pairs)
    r,c,p,s = (v.astype(np.int64) for _,v in pairs)
    assert all(len(v)==len(r) and np.all(v>=0) for _,v in pairs)
    # Reject ambiguous or unmatched protocol labels before filtering cell classes.
    groups = defaultdict(set)
    for sample,protocol in np.unique(np.column_stack((s,p)),axis=0):
        groups[sample].add(pname[protocol])
    single = {k:next(iter(v)) for k,v in groups.items() if len(v)==1}
    eligible = {k:v for k,v in single.items() if v in design}
    region_index = {name:i for i,name in enumerate(regions)}
    region = np.array([region_index.get(x,-1) for x in rname])[r]
    fallback = r==rname.index("Unspecific")
    broad = [region_index.get(ALIASES.get(x,x),-1) for x in cname]
    for j,name in enumerate(cname):
        if broad[j]<0 and np.any(fallback & (c==j)):
            assert name in ("PSC","Neuroepithelium"), name
    region[fallback] = np.array(broad)[c[fallback]]
    matched = np.isin(s,list(eligible))
    take = matched & (region>=0)
    counts = np.zeros((len(sname),len(regions)),dtype=np.int64)
    np.add.at(counts,(s[take],region[take]),1)
    samples = sorted(np.flatnonzero(counts.sum(axis=1)),key=lambda j:sname[j])
    order = list(samples)
    random.Random(20261213).shuffle(order)
    folds = {j:i%10+1 for i,j in enumerate(order)}
    out.mkdir()
    manifest = {}
    for j,name in enumerate(regions):
        fn = re.sub(r"[^A-Za-z0-9]+","-",name)+".tsv"
        manifest[name] = fn
        tsv(out/fn, ["sample_id","fold","response",*features],
            ([f"sample-{i+1:03d}",folds[k],format(np.log1p(100*counts[k,j]/counts[k].sum()),".17g"),
              *(int(m in design[eligible[k]]) for m in features)] for i,k in enumerate(samples)))
    tsv(out/"published.tsv",["term","region","coefficient"],((m,r,v) for (m,r),v in sorted(published.items())))
    audit = dict(atlas_cells=len(r),atlas_biosamples=len(groups),atlas_protocols=len(pname),
                 workbook_protocols=len(design),exact_protocol_names=len(set(pname)&set(design)),
                 unmatched_protocol_names=sorted(set(pname)-set(design)),ambiguous_protocol_biosamples=len(groups)-len(single),
                 unmatched_protocol_biosamples=len(single)-len(eligible),excluded_cell_classes_within_eligible=int(sum(matched & (region<0))),
                 modeled_cells=int(counts.sum()),modeled_biosamples=len(samples),modeled_protocols=len({eligible[k] for k in samples}),
                 model_terms=features,region_to_input=manifest,region_counts={v:int(counts[:,i].sum()) for i,v in enumerate(regions)},
                 public_coefficients=len(published),published_signs=dict(Counter("positive" if b>0 else "negative" if b<0 else "zero" for b in published.values())),
                 release_label_aliases=ALIASES,input_sha256={v:hashlib.sha256((out/v).read_bytes()).hexdigest() for v in manifest.values()})
    (out/"design.json").write_text(json.dumps(audit,indent=2)+"\n",encoding="utf-8")
    print(audit["modeled_cells"],"cells across",len(samples),"biosamples and",len(regions),"responses")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--atlas",type=Path,help="hnoca_cleanedmeta.h5ad")
    group.add_argument("--observations",type=Path,help="Four exact HDF5 obs categorical .json/.npy pairs")
    parser.add_argument("--source-zip",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    a=parser.parse_args()
    prepare(a.atlas,a.observations,a.source_zip,a.out)
