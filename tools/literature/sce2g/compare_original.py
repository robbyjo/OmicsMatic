"""Compare the packaged observational power-law scorer with the unchanged original Click entry point."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path


def sha(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write(path, cols, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        tab = csv.DictWriter(out, fieldnames=cols, delimiter="\t", lineterminator="\n")
        tab.writeheader()
        tab.writerows(rows)


def read(path):
    with gzip.open(path,"rt",encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def call(cmd, work, name, expected=0):
    with (work/(name+".log")).open("wb") as log:
        status = subprocess.run([str(x) for x in cmd],stdout=log,stderr=subprocess.STDOUT).returncode
    if status != expected:
        raise ValueError(name+" returned "+str(status)+"; expected "+str(expected)+"; inspect log in "+str(work))
    return status


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","python","reference","work","report"):
        parser.add_argument("--"+name, type=Path, required=True)
    a=parser.parse_args()
    a.work.mkdir(parents=True,exist_ok=False)
    records={}
    source = a.reference / "run_e2g_cv.py"
    cases=[("multiome-default","multiome",True,False,.01,1),("atac-default","atac",False,False,.01,0),
           ("multiome-missing-tpm","multiome",False,False,.01,1),("atac-grouped","atac",True,True,.01,0),
           ("multiome-grouped","multiome",True,True,.1,.5),("atac-threshold","atac",True,False,.01,1),
           ("zero-epsilon","atac",True,False,0,-2),("negative-epsilon","multiome",True,False,-.25,-.1),
           ("boolean-tpm","multiome",True,False,.01,1)]
    prefix=["java","-jar",a.jar,"sce2g","score-original"]
    for case, model, tpm, grouped, eps, cutoff in cases:
        here=a.work/case
        here.mkdir()
        folder=a.reference/("multiome_powerlaw_v3" if model=="multiome" else "scATAC_powerlaw_v3")
        with (folder/"feature_table.tsv").open() as f:
            features=[row["feature"] for row in csv.DictReader(f,delimiter="\t")]
        keys=["barcode","CellType"] + features + (["RNA_pseudobulkTPM"] if tpm else [])
        labels=["alpha","beta","alpha","beta","alpha","solo","beta"]
        numbers=["0","-0.1","0","0.001","Inf","1","NaN"]
        if eps <= 0:
            numbers = ["1", "-1", "2", "5", "-2", "3", "4"]
        rows=[]
        for i,(label,number) in enumerate(zip(labels,numbers)):
            row=dict.fromkeys(features,number)
            row.update(barcode=str(i+1).zfill(4),CellType=label)
            if tpm: row["RNA_pseudobulkTPM"]=["1",".5","1","0","2","2","NA"][i]
            if case=="boolean-tpm": row["RNA_pseudobulkTPM"] = ["False","True"][i%2]
            rows.append(row)
        table=here/"features.tsv"
        write(table,keys,rows)
        output=here/"packaged"
        cmd=[*prefix,"--features",table,"--id-columns","CellType,barcode" if grouped else "barcode","--model",model,"--python",a.python,
             "--reference",a.reference,"--out",output]
        if grouped: cmd+=["--cell-type-column","CellType"]
        if eps!=.01: cmd+=["--epsilon",eps]
        if cutoff!=(1 if model=="multiome" else 0): cmd+=["--tpm-threshold",cutoff]
        call(cmd,here,"packaged")
        observed=read(output/"results/scores.tsv.gz")
        assert len(observed)==len(rows)
        expected={}
        for group in (dict.fromkeys(labels) if grouped else ["all"]):
            subset=[row for row in rows if not grouped or row["CellType"]==group]
            group_input=here/(group+".tsv")
            write(group_input,keys,subset)
            direct=here/(group+".out.gz")
            call([a.python,source,"--predictions",group_input,"--feature_table_file",folder/"feature_table.tsv",
                  "--trained_model",folder/"model.pkl","--model_dir",folder,"--crispr_benchmarking","False",
                  "--epsilon",eps,"--tpm_threshold",cutoff,"--output_file",direct],here,"original-"+group)
            for row in read(direct):
                expected[int(row["barcode"])]=row
        names=["E2G.Score","E2G.Score.qnorm"]+(["E2G.Score.qnorm.ignoreTPM"] if cutoff and tpm else [])
        errors=0
        nonfinite=0
        for i, result in enumerate(observed,1):
            assert int(result["input_row"])==i and result["barcode"]==rows[i-1]["barcode"]
            assert list(result)==["input_row"]+(["CellType"] if grouped else [])+["barcode"]+names
            if grouped: assert result["CellType"]==rows[i-1]["CellType"]
            for name in names:
                x=float(result[name] or "NaN")
                y=float(expected[i][name] or "NaN")
                if math.isnan(x) and math.isnan(y): nonfinite+=1
                elif x!=y: errors+=1
        assert not errors
        report=json.loads((output/"results/run.json").read_text())
        assert report["outputs_sha256"]["scores.tsv.gz"]==sha(output/"results/scores.tsv.gz")
        assert report["nonfinite"]=={k:sum(math.isnan(float(row[k] or "nan")) for row in observed) for k in names}
        assert (report["status"]=="completed-with-warnings")==bool(report["warnings"])
        if not grouped: assert any("Multiple CellType" in note for note in report["warnings"])
        if grouped: assert any("nonfinite" in note for note in report["warnings"])
        if model=="multiome" and not tpm: assert any("absent" in note for note in report["warnings"])
        records[case]=dict(rows=len(rows),fields=names,compared_cells=len(rows)*len(names),
                           unequal_finite_or_nonfinite=errors,matched_nan=nonfinite,
                           original_row_order_and_literal_ids_equal=True,source_warnings_verified=True)
    here=a.work/"recovery"
    here.mkdir()
    folder=a.reference/"multiome_powerlaw_v3"
    table=a.work/"multiome-default/features.tsv"
    reference=here/"damaged-reference"
    shutil.copytree(a.reference,reference)
    with (reference/"multiome_powerlaw_v3/model.pkl").open("ab") as f: f.write(b"damaged")
    malformed=here/"malformed.tsv"
    with table.open() as f:
        tab=csv.DictReader(f,delimiter="\t")
        keys=tab.fieldnames
        rows=list(tab)
    rows[0][keys[2]]="None"
    write(malformed,keys,rows)
    direct_failed=call([a.python,source,"--predictions",malformed,"--feature_table_file",folder/"feature_table.tsv",
                        "--trained_model",folder/"model.pkl","--model_dir",folder,"--crispr_benchmarking","False",
                        "--output_file",here/"invalid-original.gz"],here,"invalid-original",1)
    recovered={}
    for name, features, ref, python, code in [
        ("corrupt-pickle",table,reference,a.python,2),("literal-None",malformed,a.reference,a.python,2),
        ("absent-python",table,a.reference,here/"missing-python",3),("absent-source",table,here/"absent-source",a.python,3)]:
        out=here/name
        call([*prefix,"--model","multiome","--features",features,"--reference",ref,"--python",python,"--out",out],here,name,code)
        assert not (out/"results").exists() and (out/"WARNINGS.md").is_file()
        recovered[name]=dict(exit_code=code,results_absent=True,action_visible=True)
    for label_name, label in (("empty", ""), ("spaces", "   "), ("na", "NA")):
        altered = rows[0].copy()
        altered[keys[2]] = "0"
        altered["CellType"] = label
        bad_group=here/("group-"+label_name+".tsv")
        write(bad_group,keys,[altered, rows[1]])
        out=here/("group-"+label_name)
        call([*prefix,"--model","multiome","--features",bad_group,"--reference",a.reference,"--python",a.python,
              "--cell-type-column","CellType","--out",out],here,"group-"+label_name,2)
        assert not (out/"results").exists() and (out/"WARNINGS.md").is_file()
        recovered["group-"+label_name]=dict(exit_code=2,results_absent=True,action_visible=True)
    zero_out=here/"zero-epsilon-at-zero"
    call([*prefix,"--model","multiome","--features",table,"--reference",a.reference,"--python",a.python,
          "--epsilon",0,"--out",zero_out],here,"zero-epsilon-at-zero",2)
    assert not (zero_out/"results").exists() and (zero_out/"WARNINGS.md").is_file()
    recovered["zero-epsilon-at-zero"]=dict(exit_code=2,results_absent=True,action_visible=True)
    out=dict(scope="Software-only seven-row numerical control with dummy identifiers. No tissue or participant data.",
             version="1.3",jar_sha256=sha(a.jar),source_sha256=sha(source),cases=records,recovery=recovered,
             unmodified_click_rejects_literal_None=direct_failed==1)
    a.report.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
