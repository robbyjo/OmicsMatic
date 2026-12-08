"""Compare ANGSD executable and Java outputs on the same public human chromosome-X count vectors."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def run(args,stdout,stderr=None):
    with stdout.open("xb") as out:
        if stderr is None:
            subprocess.run(list(map(str,args)),stdout=out,stderr=subprocess.STDOUT,check=True)
        else:
            with stderr.open("xb") as err:
                subprocess.run(list(map(str,args)),stdout=out,stderr=err,check=True)


def compare_number(value,display):
    expected=float(display)
    if math.isnan(expected):
        return math.isnan(value),0.0
    if not math.isfinite(value) or not math.isfinite(expected):
        return value==expected,0.0
    half_unit=0.5*float(Decimal(10)**Decimal(display).as_tuple().exponent)
    diff=abs(value-expected)
    # At a zero boundary, one optimizer step can be on the order of machine precision.
    return diff<=half_unit+max(5e-13,abs(expected)*2e-12),diff


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("jar","exe","counts","hapmap","out"):
        p.add_argument("--"+x,type=Path,required=True)
    p.add_argument("--case",required=True)
    p.add_argument("--start",type=int,default=20000000)
    p.add_argument("--end",type=int,default=21000000)
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--jack",type=int,default=100)
    p.add_argument("--min-depth",type=int,default=2)
    p.add_argument("--max-depth",type=int,default=200)
    p.add_argument("--min-maf",type=float,default=0.05)
    p.add_argument("--skip-transitions",action="store_true")
    p.add_argument("--skip-method1-ml",action="store_true")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    source=[a.exe,"-h",a.hapmap,"-a",a.counts,"-p","2","-s",a.seed,"-b",a.start,"-c",a.end,
            "-m",a.min_maf,"-d",a.min_depth,"-e",a.max_depth,"-j",a.jack,"-f",int(a.skip_transitions),"-l",int(a.skip_method1_ml)]
    run([*source,"-k",1],a.out/"source-sites.tsv",a.out/"source-sites.log")
    run(source,a.out/"source-estimate.log")
    native=a.out/"native"
    native_args=["java","-Xmx2g","-jar",a.jar,"angsd","estimate","--counts",a.counts,"--hapmap",a.hapmap,
         "--start",a.start,"--end",a.end,"--min-maf",a.min_maf,"--min-depth",a.min_depth,"--max-depth",a.max_depth,
         "--skip-transitions",str(a.skip_transitions).lower(),"--skip-method1-ml",str(a.skip_method1_ml).lower(),
         "--seed",a.seed,"--max-jackknife",a.jack,"--threads",2,"--write-counts","true","--out",native]
    run(native_args,a.out/"native.log")
    with (a.out/"source-sites.tsv").open() as f, (native/"selected-counts.tsv").open() as g, (native/"sites.tsv").open() as hs:
        counts=csv.reader(g,delimiter="\t");next(counts)
        sites=iter(csv.DictReader(hs,delimiter="\t"))
        windows=positions=0
        for line in f:
            row=line.split()
            if not row:continue
            if row[0]=="hapmap":
                v=next(sites)
                assert row[1]==v["hapmap_position"]
                major="ACGT".index(v["major_base"])
                orig=float(row[4])
                assert abs(float(v["nonmajor_frequency"])-(1-orig if major==int(row[2]) else orig))<=5.01e-7
                windows+=1
            elif row[0]=="counts":
                assert row[1:]==next(counts)
                positions+=1
            else:raise ValueError("Unexpected original site export")
        assert next(sites,None) is None and next(counts,None) is None and positions==9*windows
    log=(a.out/"source-estimate.log").read_text()
    pattern=r"Method([12]): (old_llh|new_llh) Version: MoM:(\S+) SE\(MoM\):(\S+) ML:(\S+) SE\(ML\):(\S+)"
    models={(r[0],r[1]):r[2:] for r in re.findall(pattern,log)}
    assert len(models)==4
    numbers=[]
    with (native/"results.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            source_values=models[(row["method"],row["likelihood"])]
            for key,ref in zip(("MoM","SE_MoM","ML","SE_ML"),source_values,strict=True):
                value=float(row[key]);match,diff=compare_number(value,ref)
                numbers.append(dict(method=row["method"],likelihood=row["likelihood"],metric=key,
                                    source_display=ref,native=row[key],absolute_difference=diff,agrees=match))
    success=len(numbers)==16 and all(x['agrees'] for x in numbers)
    result={"status":"PASS" if success else "FAIL","case":a.case,"counts_sha256":sha(a.counts),"panel_sha256":sha(a.hapmap),
        "source_executable_sha256":sha(a.exe),"package_sha256":sha(a.jar),"seed":a.seed,"jackknife_limit":a.jack,
        "start":a.start,"end":a.end,"min_maf":a.min_maf,"min_depth":a.min_depth,"max_depth":a.max_depth,
        "skip_transitions":a.skip_transitions,"skip_method1_ml":a.skip_method1_ml,
        "matching_windows":windows,"matching_position_count_records":positions,"all_four_estimator_rows":numbers}
    (a.out/"comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(a.case,result["status"],windows,positions,sum(x['agrees'] for x in numbers),flush=True)
    if not success:raise ValueError("Source estimator disagreement. See comparison.json.")


if __name__=="__main__":
    main()
