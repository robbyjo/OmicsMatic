"""Compare the 0.7.6 executable with observed tumor/control genotype evidence."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess

TYPES = ("DEL","DUP","INV","INS","TRA")
PROFILES = {
    "default": (500,500000000,.2,0,.75,10,False),
    "pass": (500,500000000,.2,0,.75,10,True),
    "support-sensitivity": (1,500000000,.1,.05,1,4,False),
}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def table(path):
    opener=gzip.open if path.name.endswith(".gz") else open
    with opener(path,"rt") as handle:
        names=None
        for row in handle:
            if row.startswith("#CHROM"):
                names=row.rstrip().split("\t")[9:]
                continue
            if row.startswith("#"):
                continue
            data=row.rstrip("\n").split("\t")
            fields=data[8].split(":")
            meta=dict(pair.split("=",1) if "=" in pair else (pair,True) for pair in data[7].split(";"))
            assert names and len(data[9:])==len(names)
            yield data, meta, {n:dict(zip(fields,col.split(":"))) for n,col in zip(names,data[9:])}


def f32(x):
    return struct.unpack("f",struct.pack("f",x))[0]


def expected(data,info,gts,tumor,control,typ,params):
    minsize,maxsize,minaf,maxaf,ratio,cov,passonly=params
    if info["SVTYPE"]!=typ or (passonly and data[6]!="PASS"):
        return None
    if typ!="TRA" and not minsize<=int(info.get("END",data[1]))-int(data[1])+1<=maxsize:
        return None
    n,t=gts[control],gts[tumor]
    if n["GT"] not in ("0/0","0|0") or "." in t["GT"]:
        return None
    ref,alt=("RR","RV") if "PRECISE" in info else ("DR","DV")
    nr,na,tr,ta=(int(v[k]) for v,k in [(n,ref),(n,alt),(t,ref),(t,alt)])
    if na+nr<=0 or ta+tr<=0 or ta+tr<cov:
        return None
    if f32(na/(na+nr))>f32(maxaf) or f32(ta/(ta+tr))<f32(minaf):
        return None
    def depth(x):
        rc=int(x["RC"]); flank=sum(int(x[k]) for k in ("RCL","RCR")) if "RCL" in x and "RCR" in x else 0
        return f32(rc/flank) if flank else rc
    nc=depth(n)
    return 1. if nc==0 else f32(depth(t)/nc)


def cmd(args):
    return subprocess.run([str(x) for x in args],check=True,capture_output=True,text=True)


def compare_original(roots, exe):
    study=json.loads((roots/"cohorts.json").read_bytes())
    result={}
    for cohort,c in study.items():
        vcf=Path(c["vcf"]);tumor=c["tumor"];normal=c["normal"];directory=roots/"direct"/cohort
        directory.mkdir(exist_ok=True,parents=True)
        roles=directory/"samples.tsv";roles.write_text(tumor+"\ttumor\n"+normal+"\tcontrol\n")
        bcf=directory/"source.bcf"
        cmd(["bcftools","view","--no-version","-Ob","-o",bcf,vcf])
        cmd(["bcftools","index","-f",bcf])
        rows=list(table(vcf))
        assert all(set(g)=={tumor,normal} for d,i,g in rows)
        assert len({d[2] for d,_,_ in rows})==len(rows)
        cases={}
        for profile,pr in PROFILES.items():
            for typ in TYPES:
                case=profile+"-"+typ;out=directory/(case+".bcf")
                flags=["-t",typ,"-f","somatic","-s",roles,"-o",out]
                if profile=="pass": flags.append("-p")
                if profile=="support-sensitivity": flags+=["-m","1","-a",".1","-c",".05","-r","1","-v","4"]
                log=cmd([exe,"filter",*flags,bcf]);(directory/(case+".log")).write_text(log.stdout+log.stderr)
                actual=cmd(["bcftools","query","-f","%ID\t%INFO/SOMATIC\t%INFO/RDRATIO\n",out]).stdout
                (directory/(case+".tsv")).write_text(actual)
                parsed={k:float(v) for k,flag,v in [row.split("\t") for row in actual.splitlines()] if flag=="1"}
                assert len(parsed)==len(actual.splitlines())
                expected_calls={}
                for d,i,g in rows:
                    rd=expected(d,i,g,tumor,normal,typ,pr)
                    if rd is not None: expected_calls[d[2]]=rd
                assert list(parsed)==list(expected_calls),(cohort,case,len(parsed),len(expected_calls),set(parsed)^set(expected_calls))
                errs=[abs(parsed[k]-v) for k,v in expected_calls.items()]
                assert all(math.isclose(parsed[k],v,rel_tol=6e-6,abs_tol=5e-7) for k,v in expected_calls.items())
                cases[case]={"selected":len(parsed),"rd_ratios_compared":len(errs),"max_abs_error_printed_rd":max(errs,default=0),
                             "independent_ids_order_and_multiplicity_identical":True,"score_table_sha256":digest(directory/(case+".tsv"))}
        result[cohort]=dict(input_sha256=digest(vcf),input_records=len(rows),type_counts=dict(Counter(i["SVTYPE"] for d,i,g in rows)),profiles=cases)
    return dict(status="PASS",exe_sha256=digest(exe),source_release="0.7.6",input_source_delly_release="1.2.9",cohorts=result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("binary",type=Path)
    a=p.parse_args()
    (a.root/"FILTER-ORIGINAL.json").write_text(json.dumps(compare_original(a.root,a.binary),indent=2)+"\n")
