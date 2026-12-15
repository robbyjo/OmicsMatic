#!/usr/bin/env python3
"""Compare three published statistical tables with a packaged CLI. Requires openpyxl and SciPy."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path
import shutil
import sys
from zipfile import BadZipFile

try:
    from openpyxl import load_workbook
    from scipy.stats import fisher_exact, t
except ImportError as exc:
    print("SKIP3 Install openpyxl and SciPy in the permitted Python environment and retry.", exc, file=sys.stderr)
    sys.exit(3)


def invoke(args, op, header, entries, extra):
    table=args.out/(op+".tsv")
    with table.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(entries)
    dest=args.out/op
    subprocess.run(["java","-jar",args.jar,"study-stats",op,"--input",table,"--out",dest,
                    "--no-config","--no-log",*extra],check=True)
    with (dest/"results.tsv").open(encoding="utf-8") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    if len(rows)!=len(entries):
        raise ValueError("Row count mismatch for "+op)
    return rows


def compare_trios(w,args):
    fields=[]
    reference=[]
    for row in list(w.worksheets[8].values)[2:]:
        if not isinstance(row[3],int):
            continue
        if row[0]=="combined":
            se,lo,hi=row[6:9]
        else:
            # In S9 rows 23-32 the printed headings imply impossible SEs.
            # Report this alternative column interpretation separately and verify both endpoints.
            lo,hi,se=row[6:9]
            if row[0] not in ("male","female") or se<=0 or abs((lo+hi)/2-row[5])>5.1e-5:
                raise ValueError("Inspect the sex-specific columns before applying the alternative interpretation")
        fields.append((row[5],se,row[3]))
        reference.append((lo,hi,row[9]))
    results=invoke(args,"ptdt-summary",["mean","se","n"],fields,["--mean","mean","--se","se","--n","n"])
    deltas=[]
    for (mu,se,n),(lo,hi,p),row in zip(fields,reference,results,strict=True):
        actual=[float(row[k]) for k in ["lower95","upper95","p"]]
        ref=[mu-t.ppf(.975,n-1)*se,mu+t.ppf(.975,n-1)*se,2*t.sf(abs(mu/se),n-1)]
        if max(abs(a-b) for a,b in zip(actual,ref))>1e-10:
            raise ValueError("Independent t comparison failed")
        deltas.append([abs(a-b) for a,b in zip(actual,[lo,hi,p])])
    if len(fields)!=30:
        raise ValueError("Check the S9 version")
    return dict(rows=len(fields),source_warning="Rows 23-32 use the alternative lower, upper, SE interpretation",
                combined_max_differences=dict(zip(["low","high","p"],map(max,zip(*deltas[:20])))),
                alternative_max_differences=dict(zip(["low","high","p"],map(max,zip(*deltas[20:])))))


def compare_tables(w,args):
    fields=[]
    published=[]
    for number in [10,11,13]:
        sheet=list(w.worksheets[number-1].values)
        counts=(1,2,4)
        sizes=[int(re.search(r"n=(\d+)",sheet[3][k])[1]) for k in counts]
        for r in sheet[4:]:
            if not str(r[0]).startswith(("Early death,","Complete remission,","Relapse,")):
                continue
            events=[int(str(r[k]).split()[0]) for k in counts]
            for i,j,p in [(0,1,3),(0,2,5),(1,2,6)]:
                fields.append([events[i],sizes[i]-events[i],events[j],sizes[j]-events[j]])
                published.append((number,r[0],p+1,r[p]))
            if str(r[0]).startswith("Complete remission,"):
                sizes=events
    if len(fields)!=27:
        raise ValueError("Expected 27 categorical comparisons")
    results=invoke(args,"fisher",list("abcd"),fields,["--counts","a,b,c,d"])
    mismatches=[]
    for (sheet,endpoint,column,target),row,(a,b,c,d) in zip(published,results,fields,strict=True):
        pv=float(row["p"])
        if abs(pv-fisher_exact([[a,b],[c,d]]).pvalue)>1e-10:
            raise ValueError("Independent exact test failed")
        ok=pv<float(target[1:]) if str(target).startswith("<") else abs(pv-target)<=0.005
        if not ok:
            mismatches.append(dict(sheet=sheet,endpoint=endpoint,column=column,reported=target,computed=pv))
    return dict(comparisons=len(fields),outside_tolerance=mismatches)


def compare_auc(w,args):
    sizes={}
    for r in list(w.worksheets[0].values)[4:]:
        if r[0] is not None and isinstance(r[16],int) and isinstance(r[17],int):
            if str(r[0]) in sizes:
                raise ValueError("Duplicate validation phenotype")
            sizes[str(r[0])]=(r[16],r[17])
    measurements=[]
    refs=[]
    missing=[]
    for i in range(8,14):
        sheet=list(w.worksheets[i].values)
        column=sheet[2].index("PRS.SE")-1
        key=sheet[2].index("Phecode/abbr.")
        for number,row in enumerate(sheet[3:],4):
            code=str(row[key])
            for j in range(column,column+6,2):
                auc,se=row[j:j+2]
                if not isinstance(auc,(int,float)):
                    continue
                if code not in sizes or not isinstance(se,(int,float)):
                    missing.append([i+1,number,j+1])
                    continue
                measurements.append([auc,*sizes[code]])
                refs.append((se,i+1,number,j+1))
    results=invoke(args,"auc-se",["auc","pos","neg"],measurements,
                   ["--auc","auc","--positive","pos","--negative","neg"])
    delta=[]
    for (a,p,n),(se,sheet,row,col),calc in zip(measurements,refs,results,strict=True):
        # Algebraically equivalent form with the two class-specific variance terms factored.
        control=math.sqrt(a*(1-a)*(1+(p-1)*(1-a)/(2-a)+(n-1)*a/(1+a))/(p*n))
        val=float(calc["se"])
        if abs(control-val)>1e-11:
            raise ValueError("Independent AUC uncertainty comparison failed")
        delta.append((abs(se-val),sheet,row,col))
    return dict(s1_phenotypes=len(sizes),measurements=len(measurements),skipped=len(missing),
                unmatched_locations=missing,within_1e_10=sum(r[0]<=1e-10 for r in delta),
                max_difference_sheet_row_column=max(delta))


def verify_inputs(args, comparisons):
    manifest = Path(__file__).resolve().parents[3] / "docs/literature/statistical-workflows/TABLE-SOURCES.json"
    sources = {(item["pid"], item["name"]): item for item in json.loads(manifest.read_text(encoding="utf8"))}
    if not args.jar.is_file() or not shutil.which("java"):
        raise FileNotFoundError("Supply --jar and put the Java runtime on PATH.")
    for pid, name, _ in comparisons:
        path = args.tables / name
        info = sources[pid, name]
        if not path.is_file():
            raise FileNotFoundError(f"Download {info['url']} to {path} and retry.")
        if path.stat().st_size != info["bytes"] or hashlib.sha256(path.read_bytes()).hexdigest() != info["sha256"]:
            raise ValueError(f"Unexpected workbook for {pid}. Check the edition and fetch {info['url']}.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--tables",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    comparisons = [
            ("R006","41588_2024_1929_MOESM4_ESM.xlsx",compare_tables),
            ("R022","41586_2024_8217_MOESM4_ESM.xlsx",compare_trios),
            ("R037","41586_2025_9350_MOESM3_ESM.xlsx",compare_auc)]
    verify_inputs(args, comparisons)
    args.out.mkdir(parents=True,exist_ok=False)
    results={}
    for pid,name,comparison in comparisons:
        path=args.tables/name
        w=load_workbook(path,read_only=True,data_only=True)
        try:
            result=comparison(w,args)
        finally:
            w.close()
        result.update(sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        if pid == "R006" and (result["comparisons"] != 27 or result["outside_tolerance"]):
            raise ValueError("Published Fisher comparisons changed. Review remission denominators and rounding.")
        if pid == "R022":
            print("WARNING R022", result["source_warning"], "Verify the column order before interpreting these estimates.", file=sys.stderr)
        if pid == "R037" and (result["skipped"] or result["measurements"] != 4107 or result["within_1e_10"] != 4107):
            raise ValueError("AUC comparison incomplete. Check Phecode matching and case/control counts.")
        results[pid]=result
        print(pid,str(result)[:500])
    (args.out/"results.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIP3 Check the required input paths and permissions.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, KeyError, ValueError, BadZipFile, subprocess.CalledProcessError) as exc:
        print("FAIL2 Discard incomplete results. Correct the problem and retry with a fresh --out.", exc, file=sys.stderr)
        sys.exit(2)
