"""Compare original isoTWAS 1.0.0/ACAT 0.91 and the packaged stagewise command on private input/output paths."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

SOURCE = {"p_screen.R":"901b4a9e0a383dfd772c8e312aaf2c4c98cef27bfefe7fda8fc555915a83ad3e",
          "p_confirm.R":"f9b87877927cd955ae737f6f1c73e4865d7decd5950e1f33cc12871293029ef3"}
NUMERIC = {"N.transcripts","P","Screen.P","Screen.P.Adjusted","Confirmation.Alpha","Confirmation.P"}
GENE_HEADER = ["Gene","N.transcripts","Screen.P","Screen.P.Adjusted","Screen.Passed","Confirmation.Alpha"]
TX_HEADER = ["Gene","Transcript","P","Confirmation.P","P108.Selected"]


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file,"sha256").hexdigest()


def cases(args):
    cases = [(p.stem,p,"P","p108-fdr",True) for p in sorted(args.studies.glob("*.tsv"))]
    if len(cases) != 30:
        raise ValueError("Expected all 30 tissue/trait inputs from the published workbooks")
    ext = args.work / "controls"
    if args.phase == "original":
        ext.mkdir(parents=True)
        models = sorted(args.release_burdens.glob("ENSG*/vignette-continuous.tsv"))
        if len(models) != 3:
            raise ValueError("Expected three original human model tables")
        with (ext/"vignette.tsv").open("x") as f:
            for i,m in enumerate(models):
                lines = m.read_text().splitlines(True)
                f.writelines(lines if i == 0 else lines[1:])
        values = {
            "bounds":"Gene\tFeature\tP\nA\t1\t0\nB\t2\t1\nC\t3\t1e-200\nC\t4\t0.3\n",
            "ties":"Gene\tFeature\tP\nA\t1\t0.3\nB\t2\t0.7\nA\t3\t0.01\nA\t4\t0.01\nA\t5\t0.025\n",
            "both":"Gene\tFeature\tP\nA\t1\t0\nA\t2\t1\n",
            "missing":"Gene\tFeature\tP\nA\t1\tNA\n",
            "nogate":"Gene\tFeature\tP\tpermute.P\nA\t1\t0.7\t0.01\nB\t2\t1\t0.001\n",
        }
        for label,contents in values.items():
            (ext/(label+".tsv")).write_text(contents)
    for label,source,mode,workflow,ok in [
        ("vignette-p","vignette","P","components",True), ("vignette-z","vignette","Z","components",True),
        ("vignette-study","vignette","P","p108-fdr",True), ("endpoints","bounds","P","components",True),
        ("ties","ties","P","components",True), ("no-screened-genes","nogate","P","p108-fdr",True),
        ("mixed-endpoints","both","P","components",False), ("missing","missing","P","components",False)]:
        cases.append((label,ext/(source+".tsv"),mode,workflow,ok))
    return cases


def compare_tables(first,second):
    result = {"all_ordered_ids_and_decisions_equal":True,"max_absolute_error":0.0,"max_relative_error":0.0}
    for name,header in [("genes",GENE_HEADER),("transcripts",TX_HEADER)]:
        total = 0
        with (first/(name+".tsv")).open() as a, (second/(name+".tsv")).open() as b:
            rows1, rows2 = csv.DictReader(a,delimiter="\t"),csv.DictReader(b,delimiter="\t")
            if rows1.fieldnames != header or rows2.fieldnames != header:
                raise ValueError("Unexpected headers in " + name)
            from itertools import zip_longest
            for i,(x,y) in enumerate(zip_longest(rows1,rows2)):
                if x is None or y is None:
                    raise ValueError("Unequal row count in " + name)
                total += 1
                for key in header:
                    if key not in NUMERIC or "NA" in (x[key],y[key]):
                        if x[key] != y[key]:
                            raise ValueError(f"Ordered row, gate or missingness discrepancy at {name} line {i+2}, {key}")
                    else:
                        left,right = float(x[key]),float(y[key])
                        err = abs(left-right)
                        rel = err / max(abs(left),abs(right)) if err else 0.0
                        result["max_absolute_error"] = max(result["max_absolute_error"],err)
                        result["max_relative_error"] = max(result["max_relative_error"],rel)
                        if not math.isclose(left,right,rel_tol=1e-11,abs_tol=0.0):
                            raise ValueError(f"Numerical discrepancy at {name} line {i+2}, {key}: relative {rel}")
        result[name + "_rows"] = total
    return result


def qualify(case,args):
    label,filename,mode,workflow,ok = case
    base = args.work/"runs"/label
    base.mkdir(parents=True,exist_ok=True)
    out = base/args.phase
    if out.exists():
        raise ValueError("Output already exists: " + str(out))
    if args.phase == "original":
        cmd = [args.rscript,"--vanilla",str(Path(__file__).with_name("original_stagewise.R")),str(args.source),
               str(filename),mode,workflow,"0.05",str(out)]
    else:
        cmd = [args.java,"-Xmx2g","-jar",str(args.jar),"isotwas","stagewise","--input",str(filename),
               "--mode",mode,"--workflow",workflow,"--out",str(out)]
    with (base/(args.phase + ".log")).open("x") as log:
        proc = subprocess.run(cmd,stderr=subprocess.STDOUT,stdout=log,env=os.environ.copy(),check=False)
    if (proc.returncode == 0) != ok:
        raise ValueError(f"Unexpected exit for {label}, {args.phase}: {proc.returncode}")
    if not ok and any((out/(n + ".tsv")).exists() for n in ["genes","transcripts"]):
        raise ValueError("Unexpected results in failed analysis: " + label)
    if args.phase == "original":
        return label,{"exit":proc.returncode}
    if not ok:
        if proc.returncode != 2 or not (out/"WARNINGS.md").is_file():
            raise ValueError("Missing actionable rejection: " + label)
        return label,{"exit":2,"results_absent":True,"warnings_present":True}
    comparison = compare_tables(base/"original",out)
    if label == "endpoints":
        warnings = (out/"WARNINGS.md").read_text()
        if not all(token in warnings for token in ["exactly 0","exactly 1"]):
            raise ValueError("Missing original endpoint warnings")
        comparison["both_endpoint_warnings_present"] = True
    return label,comparison


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--phase",required=True,choices=["original","candidate"])
    cli.add_argument("--work",type=Path,required=True)
    cli.add_argument("--source",type=Path,required=True)
    cli.add_argument("--studies",type=Path,required=True)
    cli.add_argument("--release-burdens",type=Path,required=True)
    cli.add_argument("--jar",type=Path)
    cli.add_argument("--rscript",default="Rscript")
    cli.add_argument("--java",default="java")
    cli.add_argument("--jobs",type=int,default=3)
    cli.add_argument("--receipt",type=Path)
    args = cli.parse_args()
    if {name:sha(args.source/name) for name in SOURCE} != SOURCE:
        raise ValueError("Changed original stagewise source")
    if args.phase == "candidate" and (args.jar is None or args.receipt is None):
        cli.error("Candidate needs --jar and --receipt")
    inputs = cases(args)
    with ThreadPoolExecutor(args.jobs) as pool:
        outcomes = dict(pool.map(lambda case:qualify(case,args),inputs))
    if args.phase == "candidate":
        studies = {label:r for label,r in outcomes.items() if label.startswith(("Adult-","Developmental-"))}
        result = dict(package_version="1.0.0",acat_version="0.91", original_source_sha256=SOURCE,
            jar_sha256=sha(args.jar), status="passed", study_scope="Re-analysis of the two published raw association worksheets by tissue and trait",
            study_cases=len(studies), all_ordered_labels_and_decisions_equal=all(r["all_ordered_ids_and_decisions_equal"] for r in studies.values()),
            compared_gene_rows=sum(r["genes_rows"] for r in studies.values()),
            compared_transcript_rows=sum(r["transcripts_rows"] for r in studies.values()),
            max_absolute_error=max(r["max_absolute_error"] for r in studies.values()),
            max_relative_error=max(r["max_relative_error"] for r in studies.values()),
            relative_tolerance=1e-11, absolute_tolerance=0.0,
            controls={label:r for label,r in outcomes.items() if label not in studies})
        args.receipt.write_text(json.dumps(result,indent=2)+"\n")
    print(len(outcomes),"completed",args.phase,"cases")
