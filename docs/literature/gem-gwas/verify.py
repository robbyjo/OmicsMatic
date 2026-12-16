"""Deterministic synthetic human GWAS input. No participant data or network access."""
import csv
import hashlib
import json
import math
from pathlib import Path
from random import Random
import struct
import subprocess
import sys
import zlib


def pack(fmt, *args):
    return struct.pack("<"+fmt, *args)


def string16(s):
    return pack("H", len(s)) + s.encode("ascii")


def fixture(d, n=600, uncertain=False):
    rng = Random(20261216)
    ids = [f"id{i+1}" for i in range(n)]
    records = []
    loci = []
    positions = (2001, 3002, 5003, 9004, 12000)
    for j, pos in enumerate(positions):
        freq = (0.27, 0.41, 0.11, 0.34, 0.0)[j]
        g = [int(rng.random() < freq) + int(rng.random() < freq) for _ in ids]
        loci.append(g)
        missing = {3, 7, 11} if uncertain and j < 4 else set()
        b = pack("IHBB", n, 2, 2, 2) + bytes([130 if i in missing else 2 for i in range(n)]) + bytes([0,8])
        for i, x in enumerate(g):
            if i in missing:
                b += bytes([0, 0])
            elif uncertain and j < 4:
                b += bytes([(240,12), (9,231), (4,10)][x])
            else:
                b += bytes((255*(x == 0), 255*(x == 1)))
        comp = zlib.compress(b)
        rec = string16("v"+str(j+1)) + string16("rs"+str(100+j)) + string16("4")
        rec += pack("IH", pos, 2) + pack("I",1)+b"A" + pack("I",1)+b"G"
        records.append(rec+pack("II",len(comp)+4,len(b))+comp)
    block = b"".join(map(string16,ids))
    header = pack("IIII4sI",20+8+len(block),20,len(records),n,b"bgen",0x80000009)
    (d/"panel.bgen").write_bytes(header + pack("II",len(block)+8,n) + block + b"".join(records))
    lines = []
    for i, name in enumerate(ids):
        age = rng.gauss(0,1)
        score = rng.gauss(0,1)
        pc = rng.gauss(0,1)
        sex = i%2
        g = loci[0][i]
        mu = 0.24*age+0.6*sex+0.12*pc-0.38*score+0.09*g+0.39*g*score
        y = mu + rng.gauss(0,1)*(0.8+0.45*sex)
        case = int(rng.random() < 1/(1+math.exp(0.7-mu)))
        lines.append([name,y,case,score,age,sex,pc])
    with (d/"traits.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle,delimiter="\t",lineterminator="\n")
        writer.writerow(["id","trait","case","score","age","sex","pc"])
        writer.writerows(reversed(lines))


def direct(d, exe, stem, exposures, adjust, trait, file="panel.bgen", miss=.05):
    out = stem+".tsv"
    args = [str(exe), "--bgen",file,"--pheno-file","traits.tsv","--delim","\t",
            "--sampleid-name","id","--pheno-name",trait,"--pheno-type",str(int(trait=="case")),
            "--exposure-names",*exposures,"--robust","1","--maf","0.001",
            "--miss-geno-cutoff",str(miss),"--threads","1","--out",out]
    if adjust:
        args.extend(["--int-covar-names",*adjust])
    args.extend(["--covar-names",*(x for x in ("age","sex","pc") if x not in set(exposures+adjust))])
    p = subprocess.run(args,cwd=d,capture_output=True,timeout=90)
    if p.returncode != 0:
        raise ValueError((p.returncode,p.stdout[-540:],p.stderr[-250:]))
    return d / out


PROFILES = [(["score"], []), (["score","sex"], ["age"]), (["age","sex","score"], [])]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def prepare(root, exe):
    exe = exe.resolve()
    version = subprocess.run([exe,"--version"], capture_output=True, timeout=20)
    # v1.1 prints the banner with exit status 1.
    if version.stdout.strip()!=b"GEM version: 1.1" or version.returncode!=1:
        raise ValueError("Use the authors' GEM v1.1 binary")
    report = {"version":"1.1","exe_sha256":sha(exe),"examples":{}}
    for uncertain, kind in [(False,"hard"),(True,"prob")]:
        d = root / kind
        d.mkdir()
        fixture(d,uncertain=uncertain)
        for trait in ("trait","case"):
            for j,(ex,adj) in enumerate(PROFILES):
                direct(d,exe,"reference-"+trait+str(j),ex,adj,trait)
        files = [d/"panel.bgen",d/"traits.tsv",*sorted(d.glob("reference-*.tsv"))]
        report["examples"][kind] = {p.name:sha(p) for p in files}
    return report


def check(data, output, command, meta):
    report = {"runs":[], "tested_variants":0, "numeric_comparisons":0,
              "max_relative_error":0, "max_p_absolute_error":0}
    for kind in ("hard","prob"):
        d = data / kind
        for name,expected in meta["examples"][kind].items():
            if sha(d/name)!=expected:
                raise ValueError("Reference input changed")
        for trait in ("trait","case"):
            for j,(ex,adj) in enumerate(PROFILES):
                tag = trait+str(j)
                out = output/(kind+"-"+tag)
                cov = [x for x in ("age","sex","pc") if x not in set(ex+adj)]
                args = [*command,"scan","--bgen",d/"panel.bgen","--phenotypes",d/"traits.tsv",
                        "--type","quantitative" if trait=="trait" else "binary","--trait",trait,
                        "--exposures",",".join(ex),"--covariates",",".join(cov),
                        "--set-name","test"+str(j),"--out",out]
                if adj:
                    args.extend(["--adjust-interactions", ",".join(adj)])
                p = subprocess.run(args,capture_output=True,cwd=output,timeout=90)
                if p.returncode:
                    raise ValueError((p.returncode,p.stderr[-420:]))
                actual = read(out/"results.tsv")
                expected = read(d/("reference-"+tag+".tsv"))
                excluded = read(out/"excluded.tsv")
                if len(actual)!=4 or len(expected)!=4 or len(excluded)!=1 or excluded[0]["variant"]!="v5":
                    raise ValueError("Incorrect filtering")
                if kind=="prob" and trait=="case" and "after logistic weighting" not in (out/"WARNINGS.md").read_text():
                    raise ValueError("Missing logistic warning")
                tails = read(out/"interaction-tails.tsv")
                if len(tails)!=4:
                    raise ValueError("Expected one tail per retained variant")
                for idx, (x,y,tail) in enumerate(zip(actual,expected,tails),1):
                    if x["variant"]!=y["SNPID"] or y["rsID"]!="rs"+str(99+idx):
                        raise ValueError("Identifier mismatch")
                    if tail["group"]!=sha(d/"panel.bgen")+"_"+str(idx) or tail["test"]!="test"+str(j):
                        raise ValueError("Incorrect group or label")
                    if tail["kind"]!="chisq" or tail["value"]!=x["ChiSq_Interaction"] or int(tail["aux"])!=len(ex):
                        raise ValueError("Incorrect interaction tail export")
                    for col,val in y.items():
                        if col in ("SNPID","rsID"):
                            continue
                        if col in ("CHR","POS","Allele1","Allele2","N_Samples"):
                            if x[col]!=val:
                                raise ValueError((idx,col,x[col],val))
                            continue
                        a,b = float(x[col]),float(val)
                        if not math.isclose(a,b,rel_tol=5.1e-6,abs_tol=0):
                            raise ValueError((kind,tag,idx,col,a,b))
                        report["numeric_comparisons"] += 1
                        if b:
                            report["max_relative_error"] = max(report["max_relative_error"],abs(a/b-1))
                        if col.startswith("P_Value_"):
                            report["max_p_absolute_error"] = max(report["max_p_absolute_error"],abs(a-b))
                    for k in range(1,len(ex)+1):
                        if not math.isclose(float(x[f"SE_Interaction_{k}"])**2,float(x[f"Var_Beta_Interaction_{k}_{k}"])):
                            raise ValueError("Incorrect robust SE")
                report["tested_variants"] += len(actual)
                report["runs"].append({"panel":kind,"trait":trait,"exposures":ex,"adjust_interactions":adj,
                                       "sha256":sha(out/"results.tsv")})
    return report


def main():
    import argparse
    from tempfile import TemporaryDirectory
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gem",type=Path)
    parser.add_argument("jar",type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as path:
        d = Path(path)
        meta = prepare(d,args.gem)
        report = check(d,d,["java","-jar",str(args.jar.resolve()),"gem-gwas","--no-config","--no-log"],meta)
        print(json.dumps({"jar_sha256":sha(args.jar),"original":meta,"comparison":report},indent=2))


if __name__=="__main__":
    main()
