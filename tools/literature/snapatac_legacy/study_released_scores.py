"""Reconcile two historical SnapATAC model definitions and all released Xu cell-line scores."""
import argparse
import json
from pathlib import Path

from lxml import html
import numpy as np
import pandas as pd
from scipy.special import erfc

KEY = ["chr", "start", "end", "TargetGene", "CellType"]


def read(path):
    df = pd.read_csv(path, sep="\t", float_precision="round_trip")
    df = df.rename(columns={"zvalue":"z", "stde":"sd", "Pval":"p"})
    if df[KEY].isna().any().any():
        raise ValueError("Missing genomic region, gene or cell type in released table")
    return df


def compare(a, b, fields, rtol=1e-10, atol=1e-12):
    result = {}
    for field in fields:
        x, y = np.asarray(a[field]), np.asarray(b[field])
        ok = np.isclose(x, y, rtol=rtol, atol=atol, equal_nan=True)
        finite = np.isfinite(x) & np.isfinite(y)
        result[field] = {"rows":len(x),"matching":int(ok.sum()),"different":int((~ok).sum()),
                         "both_finite":int(finite.sum()),"max_abs_error":float(np.max(np.abs(x[finite]-y[finite]))) if finite.any() else None}
    return result


def identities(frame, gated):
    z = frame.beta / frame.sd
    raw = erfc(abs(frame.z)/np.sqrt(2))
    p = np.where((frame.z<0) & gated, 1, raw)
    fields = ["z","p"]
    expected = {"z":z, "p":p}
    if gated:
        with np.errstate(divide="ignore"):
            expected["logPval"] = -np.log10(frame.p)
        fields.append("logPval")
    return {"rows":len(frame),"negative_z":int((frame.z<0).sum()),"positive_z":int((frame.z>0).sum()),
            "same_region_gene_key_repetitions":int(frame.duplicated(KEY).sum()),"equations":compare(frame,expected,fields)}


def notebook_preview(path, table):
    book = json.loads(path.read_text())
    cells = [c for c in book["cells"] if "df.output =" in "".join(c["source"])]
    assert len(cells)==1
    records = []
    for out in cells[0]["outputs"]:
        lines = out.get("data",{}).get("text/html")
        if not lines:
            continue
        tab = html.fromstring("".join(lines))
        names = [x.text_content().strip() for x in tab.xpath(".//thead/tr[1]/th")]
        for row in tab.xpath(".//tbody/tr"):
            values = [x.text_content().strip() for x in row.xpath("./td")]
            if len(values)==len(names) and values[0].startswith("chr"):
                records.append(dict(zip(names,values)))
    assert records
    preview=pd.DataFrame(records).rename(columns={"stde":"sd","zvalue":"z","Pval":"p"})
    for k in ["start","end"]:preview[k]=preview[k].astype(int)
    fields=[v for v in ["beta","sd","z","p","logPval"] if v in preview]
    for k in fields:preview[k]=preview[k].astype(float)
    m=preview.merge(table,on=KEY,suffixes=("_preview","_released"),how="inner")
    return {"rows":len(preview),"matched_rows":len(m),"unique_matched_keys":len(m.drop_duplicates(KEY)),
            "rtol":1e-5,"atol":5e-7,"displayed_value_comparison":compare(
        {k:m[k+"_preview"] for k in fields},{k:m[k+"_released"] for k in fields},fields,1e-5,5e-7)}


def cross(a,b,kind):
    # Preserve duplicate and unmatched keys when reconciling historical snapshots.
    a=a.copy(); b=b.copy()
    for df in [a,b]:
        df["occurrence"]=df.groupby(KEY,sort=False).cumcount()
    key=KEY+["occurrence"]
    joined=a.merge(b,on=key,suffixes=("_a","_b"),how="inner",sort=False)
    fields=["beta","sd","z","p"]
    observed={k:joined[k+"_b"] for k in fields}
    expected={k:joined[k+"_a"] for k in fields}
    if kind=="default":
        expected["p"]=np.where(expected["z"]<0,1,expected["p"])
    return {"matching_keys":len(joined),"first_only":len(a)-len(joined),"second_only":len(b)-len(joined),
            "fields":compare(expected,observed,fields)}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("references",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();root=a.references
    current=read(root/"P153-Xu-scores.tsv.gz");old=read(root/"P153-Xu-former.tsv.gz");default=read(root/"P153-Xu-default.tsv.gz")
    result={"scope":"All published Xu study source rows. These comparisons operate on released coefficient tables.",
            "numeric_tolerance":{"rtol":1e-10,"atol":1e-12},
            "uniform_current":identities(current,False),"uniform_historical":identities(old,False),"default":identities(default,True),
            "uniform_current_vs_historical":cross(current,old,"uniform"),"uniform_current_vs_default":cross(current,default,"default"),
            "default_notebook_preview":notebook_preview(root/"P153-Xu-default.ipynb",default),
            "uniform_notebook_preview":notebook_preview(root/"P153-Xu-uniform.ipynb",current)}
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
