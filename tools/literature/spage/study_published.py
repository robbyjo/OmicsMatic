"""Audit original released P009 exercise/validation notebooks against Supplementary Tables 10 and 12."""
import argparse
import ast
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile
import numpy as np
import openpyxl
from study_clock import model

NAMES={"pilot":"External MERFISH dataset (140 genes)","sagittal":"Sagittal Section Aging MERFISH dataset",
       "exercise":"Exercise MERFISH dataset","oskm":"Partial Reprogramming MERFISH dataset","aging":"MERFISH (Allen et al., 2023)",
       "sn":"Single-nuclei RNAseq (Allen et al., 2023)","sc":"Single-cell RNAseq (Ximerakis et al., 2019)",
       "lps":"LPS MERFISH (Allen et al., 2023)","ad":"Alzheimers' Disease STARmap (Zeng et al., 2023)"}
BLOCKS={"3E_":{10:"pilot",20:"sn",29:"sc",36:"sagittal"},
        "4A_":{11:"exercise",23:"oskm",38:"lps",51:"ad"},
        "4C_":{11:"aging",13:"lps",21:"ad",48:"sn",57:"sc"}}
COMPARE={"pilot":["Old vs Middle-Aged","Old vs Young","Middle-Aged vs Young"],
         "sn":["Old vs Juvenile"],"sc":["Old vs Young"],"sagittal":["Old vs Young"],
         "exercise":["Old Exercise vs Old Sedentary","Old Exercise vs Young Sedentary","Old Sedentary vs Young Sedentary"],
         "oskm":["Old OSKM vs Old Control","Old OSKM vs Young Control","Old Control vs Young Control"],
         "lps":["LPS vs Control"],"ad":["Alzheimer's Disease vs Control"],"aging":["Old vs Juvenile","Old vs Young","Young vs Juvenile"]}


def getlist(src,name):
    # Parse isolated assignments via AST, since notebook cells may use line magics elsewhere.
    for ln in ast.parse(src).body:
        if isinstance(ln,ast.Assign) and any(isinstance(t,ast.Name) and t.id==name for t in ln.targets):return ast.literal_eval(ln.value)
    raise ValueError(name)


def run(stage):
    r=stage/"refs";src=r/"source"
    archive=zipfile.ZipFile(r/"41586_2024_8334_MOESM4_ESM.zip")
    def book(term):
        return openpyxl.load_workbook(io.BytesIO(archive.read(next(n for n in archive.namelist() if term in n))),data_only=True,read_only=True)
    table=list(book('S10_').active.values);rows=table[1:];names=table[0][1:]
    exact={};genes=[x[0] for x in rows]
    for i,ct in enumerate(names,1):
        m=model(stage,ct)
        diff=np.abs(m[1].coef_-np.array([row[i] for row in rows],float))
        exact[ct]=dict(features=len(diff),nonzero=int(np.sum(m[1].coef_!=0)),intercept=float(m[1].intercept_),max_abs_difference=float(diff.max()))
    assert len(names)==14 and len(genes)==300 and all(v['max_abs_difference']<1e-8 for v in exact.values())
    tabs=book('S12_');sheets={};matrix={}
    for sh in tabs.worksheets[1:]:
        numeric=[row for row in list(sh.values)[1:] if isinstance(row[4],(float,int))]
        d={(row[1],row[2],row[3]):list(row[4:7]) for row in numeric};assert len(d)==len(numeric)
        sheets[sh.title]=len(d);matrix[sh.title]=d
    stats={};missing={};compared={}
    for n,blocks in BLOCKS.items():
        bookpath=next(src.glob(n+"*.ipynb"));doc=json.loads(bookpath.read_bytes());checked=[]
        for idx,ds in blocks.items():
            c=doc["cells"][idx];text="".join("".join(z.get("text",[])) for z in c.get("outputs",[]))
            code="".join(c['source']);types=getlist(code,"celltypes");comparisons=COMPARE[ds]
            assert len(getlist(code,"comparisons"))==len(comparisons)
            parts=re.split(r"(?m)^DIFF(?: LOWER| UPPER)?:\s*\n",text)[1:]
            columns=[list(map(float,p.split())) for p in parts];assert len(columns)==3 and all(len(z)==len(types)*len(comparisons) for z in columns)
            sheet="Mean imputed" if n=="4C_" else "Main (SpaGE imputed)"
            for j,k in enumerate((ct,cn) for ct in types for cn in comparisons):
                ct,cn=k;key=NAMES[ds],cn,ct
                a=np.array(matrix[sheet][key],float);b=np.array([z[j] for z in columns])
                checked.append(dict(dataset=ds,comparison=cn,cell_type=ct,same=bool(np.array_equal(a,b)),maximum_absolute_difference=float(np.max(np.abs(a-b))),worksheet=a.tolist(),notebook=b.tolist()))
        compared[n]=dict(rows=len(checked),exact_rows=sum(x['same'] for x in checked),exact_numeric_fields=sum(np.sum(np.array(x['worksheet'])==x['notebook']) for x in checked).item(),
            total_numeric_fields=len(checked)*3,discrepancies=[x for x in checked if not x['same']])
        book_id=bookpath.name
        for i,c in enumerate(doc["cells"]):
            text="".join("".join(z.get("text",[])) for z in c.get("outputs",[]))
            nmiss=list(map(int,re.findall(r"Imputing values for (\d+) missing genes",text)))
            if nmiss:missing[book_id+"#"+str(i)]={str(k):v for k,v in Counter(nmiss).items()}
    m=matrix['Main (SpaGE imputed)'];alt=matrix['Mean imputed']
    shared=sorted(set(m)&set(alt))
    same=np.array([np.sign(m[k][0])==np.sign(alt[k][0]) for k in shared]);d=np.abs([m[k][0]-alt[k][0] for k in shared])
    o=dict(status="PASS",source="Original public mouse P009 clocks, Supplementary Tables 10/12 and executed author notebooks.",source_archive_sha256=hashlib.sha256((r/"41586_2024_8334_MOESM4_ESM.zip").read_bytes()).hexdigest(),
        coefficient_rows=len(genes),clock_models=len(names),coefficient_fields=len(genes)*len(names),coefficient_profiles=exact,
        original_s12_numeric_rows_by_sheet=sheets,notebook_s12_comparisons=compared,printed_missing_genes_by_run=missing,
        main_vs_mean=dict(comparable_rows=len(shared),same_signed_median_differences=int(same.sum()),median_absolute_difference_months=float(np.median(d)),maximum_absolute_difference_months=float(np.max(d))),
        published_old_opc_lps_minus_control_months=m[(NAMES["lps"],"LPS vs Control","OPC")],notes="The main S12 sheet includes datasets with a complete gene panel. The overlapping mean-imputation rows are a sensitivity comparison, not independent observations. The external T-cell group is present in the notebook imputation log, but it is absent from the reported old LPS contrast.")
    (stage/"STUDY-PUBLISHED.json").write_text(json.dumps(o,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();run(a.stage)
