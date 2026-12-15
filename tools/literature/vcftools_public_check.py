#!/usr/bin/env python3
"""Compare packaged VCFtools operations with direct original releases on the public TBX15 region."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import subprocess
from pathlib import Path

VERSIONS = ("0.1.13", "0.1.15", "0.1.16", "0.1.17")
COLUMNS = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
SENTINEL = "rs10494217"

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def write_vcf(path, header, samples, records):
    with path.open("w", encoding="utf-8", newline="\n") as stream:
        for line in header:
            stream.write(line)
        stream.write("#" + "\t".join(COLUMNS + samples) + "\n")
        for row in records:
            stream.write("\t".join(row) + "\n")

def roster(path, samples):
    path.write_text("".join(name + "\n" for name in samples), encoding="utf-8")

def measured_inputs(vcf, panel, work):
    groups = {}
    with panel.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            groups[row["sample"]] = row["pop"]
    header, records = [], []
    with (gzip.open(vcf, "rt") if vcf.name.endswith(".gz") else vcf.open()) as stream:
        for line in stream:
            if line.startswith("##"):
                header.append(line)
            elif line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                if len(set(samples)) != 2504 or set(samples) != set(groups):
                    raise ValueError("Use the Phase 3 all-sample VCF, with its matching panel")
                ix = [i for i, name in enumerate(samples) if groups[name] in ("FIN","GBR")]
                names = [samples[i] for i in ix]
            else:
                row = line.rstrip().split("\t")
                records.append(row[:9] + [row[9+i] for i in ix])
    sub = [r for r in records if "," not in r[4]]
    pos = [int(r[1]) for r in records if r[2] == SENTINEL]
    if pos != [119469188]:
        raise ValueError("Provide the recorded GRCh37 region containing rs10494217")
    # Use distinct named polymorphic SNPs, prioritizing distance to the paper marker.
    seen, nearby = set(), []
    for r in sorted(sub,key=lambda r: abs(int(r[1])-pos[0])):
        if r[2].startswith("rs") and r[1] not in seen and len(r[3])==len(r[4])==1:
            alleles = {a for gt in r[9:] for a in gt.split(":")[0].split("|")}
            if alleles == {"0","1"}:
                seen.add(r[1])
                nearby.append(r)
                if len(nearby) == 24:
                    break
    nearby.sort(key=lambda r: int(r[1]))
    if len(nearby) != 24 or not any(r[2]==SENTINEL for r in nearby):
        raise ValueError("Expected the sentinel and 23 phased neighboring polymorphisms")
    for file, batch in [("all",records),("biallelic",sub),("ld",nearby)]:
        write_vcf(work/(file+".vcf"),header,names,batch)
    for group in ("FIN","GBR"):
        roster(work/(group+".txt"),[name for name in names if groups[name]==group])
    with (work/"pairs.tsv").open("w") as stream:
        stream.write("ID1\tID2\n")
        for i,left in enumerate(nearby):
            for right in nearby[i+1:]:
                stream.write(left[2]+"\t"+right[2]+"\n")
    return {"source_samples":len(samples),"source_sites":len(records),"selected_samples":len(names),
            "populations":{g:sum(groups[n]==g for n in names) for g in ("FIN","GBR")},
            "biallelic_sites":len(sub),"multiallelic_sites":len(records)-len(sub),
            "ld_sites":len(nearby),"ld_pairs":len(nearby)*(len(nearby)-1)//2,
            "sentinel":SENTINEL,"position":pos[0],"region":"1:119425669-119532179"}

def boundary_inputs(work):
    samples = ["A1","A2","A3","B1","B2","B3"]
    patterns = [(1,"A","G",["0/0"]*6), (5,"A","G",["0/0","0/1","0/.","1/1","./.","1/0"]),
                (10,"C","T",["1/1"]*6), (11,"A","G",["1/1","0/1","0/0","./.","./.","./."]),
                (12,"A","G,T",["0/1","0/2","1/2","./.","2/2","2/."]),
                (20,"A","C",["./."]*6), (21,"A","C",["0/0","0/0","0/1","0/1","1/1","1/1"]),
                (31,"G","T",["0/1","0/0","1/1","1","0/1","0/0"]),
                (32,"G","C",["0/0","./1","1/0",".","0/1","0/0"]),
                (49,"C","G",["1/0","0/1","1/0","0/1","1/0","0/1"]),
                (61,"T","C",["./1","0/0","1/1","0/.","./.","0/0"])]
    header=['##fileformat=VCFv4.2\n','##contig=<ID=1,length=65>\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n']
    rows=[["1",str(p),"v"+str(p),ref,alt,".","PASS",".","GT"]+gt for p,ref,alt,gt in patterns]
    header.append('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
    extra=[
        ["1","33","v33","A","T",".","PASS",".","DP:GT","8:0/1","4","7:0/0","5:1/1","9:0/1","8:0/0"],
        ["1","34","v34","A","C",".","PASS",".","DP","7","7","9","5","3","4"]]
    write_vcf(work/"edge-pi.vcf",header,samples,sorted(rows+extra,key=lambda r:int(r[1])))
    write_vcf(work/"edge-fst.vcf",header,samples,[r for r in rows if "," not in r[4] and r[1] not in ("31","32")])
    write_vcf(work/"polyploid.vcf",header,samples,[["1","3","bad","A","C",".","PASS",".","GT","0/1/1","0/0","0/0","1/0","0/1","1/1"]])
    roster(work/"A.txt",samples[:3])
    roster(work/"B.txt",samples[3:])

def invoke(cmd,folder,label,expected=0,cwd=None):
    log=folder/(label+".log")
    with log.open("wb") as stream:
        run=subprocess.run([str(i) for i in cmd],stdout=stream,stderr=subprocess.STDOUT,cwd=cwd)
    if run.returncode!=expected:
        raise ValueError(f"{label} returned {run.returncode} (expected {expected}); see {log}")

def tables(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def check_numeric(a,b):
    a,b=float(a),float(b)
    if math.isnan(a) and math.isnan(b):
        return 0.0
    if not math.isfinite(a) or not math.isfinite(b) or not math.isclose(a,b,rel_tol=5.1e-6,abs_tol=1e-12):
        raise ValueError(f"Numeric mismatch {a!r} vs original {b!r}")
    return abs(a-b)

def comparisons(work):
    fst = ["--pop1",work/"FIN.txt","--pop2",work/"GBR.txt"]
    ff = ["--weir-fst-pop",work/"FIN.txt","--weir-fst-pop",work/"GBR.txt"]
    edge = ["--pop1",work/"A.txt","--pop2",work/"B.txt"]
    ef = ["--weir-fst-pop",work/"A.txt","--weir-fst-pop",work/"B.txt"]
    keep = ["--keep",work/"FIN.txt"]
    tests = []
    def add(label,vcf,original,adapter,up_args,project_args,suffix,native=None,extra=()):
        tests.append((label,work/(vcf+".vcf"),original,adapter,up_args,project_args,suffix,native,list(extra)))
    add("fst-site","biallelic","fst","fst-original",ff,fst,"weir.fst","fst-sites")
    add("pi-site","all","pi","pi-original",keep+["--site-pi"],keep,"sites.pi")
    for tag,file,original,project,window,step in [
        ("region","biallelic",ff,fst,20000,2000),("sparse","edge-fst",ef,edge,10,5),
        ("disjoint","edge-fst",ef,edge,10,10),("gap","edge-fst",ef,edge,3,7)]:
        add("fst-"+tag,file,"fst","fst-original",original+["--fst-window-size",window,"--fst-window-step",step],
            project+["--window",window,"--step",step],"windowed.weir.fst","fst-windows")
    for tag,file,sel,window,step in [
        ("region","all",keep,20000,2000),("sparse","edge-pi",[],10,5),("subset","edge-pi",["--keep",work/"A.txt"],10,5),
        ("disjoint","edge-pi",[],10,10),("gap","edge-pi",[],3,7)]:
        add("pi-"+tag,file,"pi","pi-original",sel+["--window-pi",window,"--window-pi-step",step],
            sel+["--window",window,"--step",step],"windowed.pi","pi-windows")
    fil=["--maf","0.05","--max-missing","0.9"]
    add("filter","all","filter","filter-original",fil+["--recode","--recode-INFO-all"],fil,"recode.vcf")
    for mode,flag,suffix in [("genotype","--geno-r2","geno.ld"),("haplotype","--hap-r2","hap.ld")]:
        add("ld-"+mode,"ld","ld","ld-original",[flag,"--ld-window",30,"--ld-window-bp",200000],["--mode",mode,"--ld-window",30,"--ld-window-bp",200000],suffix,"ld-pairs")
    return tests

def compare_native(operation, ref_file, project, minimum):
    actual = tables(project/({"fst-sites":"fst.tsv","ld-pairs":"ld.tsv"}.get(operation,"windows.tsv")))
    expected = tables(ref_file)
    largest = 0.0
    def same(field, row, src):
        nonlocal largest
        largest = max(largest,check_numeric(row[field],src[field]))
    if operation=="ld-pairs":
        ref = {(v["CHR"],v["POS1"],v["POS2"]):v for v in expected}
        if len(actual)!=len(ref):
            raise ValueError("LD pair count differs")
        for row in actual:
            r=ref[(row["CHROM"],row["POS1"],row["POS2"])]
            largest=max(largest,check_numeric(row["R2"],r["R^2"]))
            original_count = r.get("N_INDV",r.get("N_CHR"))
            if int(row["N_OBS"])!=int(original_count):
                raise ValueError("LD observation count differs")
    elif operation=="fst-sites":
        if len(actual)!=len(expected):
            raise ValueError("Site count differs")
        for r,x in zip(expected,actual):
            if r["CHROM"]!=x["CHROM"] or r["POS"]!=x["POS"]:
                raise ValueError("Site ordering differs")
            same("WEIR_AND_COCKERHAM_FST",x,r)
    else:
        expected=[r for r in expected if int(r["N_VARIANTS"])>=minimum]
        if len(actual)!=len(expected):
            raise ValueError(f"Window count differs: {len(actual)} vs {len(expected)}")
        for x,r in zip(actual,expected):
            for k in ("CHROM","BIN_START","BIN_END","N_VARIANTS"):
                if x[k] != r[k]:
                    raise ValueError(f"Window {k} differs: {x[k]} vs {r[k]}")
            for k in (["WEIGHTED_FST","MEAN_FST"] if operation=="fst-windows" else ["PI"]):
                same(k,x,r)
    return {"rows":len(actual),"largest_abs_difference":largest}

def independent_ld(table,vcf,mode):
    variants={}
    with vcf.open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            cols=line.rstrip().split("\t")
            phased=[tuple(map(int,gt.split(":")[0].split("|"))) for gt in cols[9:]]
            variants[cols[2]]=[sum(t) for t in phased] if mode=="genotype" else [a for t in phased for a in t]
    biggest=0
    rows=tables(table)
    for row in rows:
        x,y=variants[row["ID1"]],variants[row["ID2"]]
        n=len(x)
        mx,my=sum(x)/n,sum(y)/n
        xy=sum((a-mx)*(b-my) for a,b in zip(x,y))
        xx=sum((a-mx)**2 for a in x)
        yy=sum((b-my)**2 for b in y)
        err=abs(float(row["R2"])-xy**2/(xx*yy))
        if err>1e-12 or int(row["N_OBS"])!=n or int(row["N_INDV"])!=190:
            raise ValueError("Native named-pair LD disagrees with the independent Pearson calculation")
        biggest=max(biggest,err)
    if len(rows)!=276:
        raise ValueError("Expected 276 unique sequenced variant pairs")
    return biggest

def initial_reference_summary(path,suffix):
    if suffix=="recode.vcf":
        with path.open() as stream:
            return {"rows":sum(not line.startswith("#") for line in stream)}
    rows=tables(path)
    out={"rows":len(rows)}
    if suffix=="weir.fst":
        for r in rows:
            if r["POS"]=="119469188":
                out["sentinel_Fst"]=float(r["WEIR_AND_COCKERHAM_FST"])
        out["undefined"]=sum(not math.isfinite(float(r["WEIR_AND_COCKERHAM_FST"])) for r in rows)
    elif suffix.startswith("window"):
        out["variant_count_range"]=[min(int(x["N_VARIANTS"]) for x in rows),max(int(x["N_VARIANTS"]) for x in rows)] if rows else []
    return out

def run(args):
    work=args.out.resolve()
    work.mkdir(parents=True,exist_ok=False)
    vcf,panel=args.input.resolve(),args.panel.resolve()
    sample=measured_inputs(vcf,panel,work)
    boundary_inputs(work)
    versions={}
    for spec in args.original:
        ver,exe=spec.split("=",1)
        if ver not in VERSIONS or ver in versions:
            raise ValueError("Supply each supported upstream release once as VERSION=EXECUTABLE")
        versions[ver]=Path(exe).resolve(strict=True)
    jar=args.jar.resolve(strict=True) if args.jar else None
    report={"region":sample,"input_sha256":sha(vcf),"panel_sha256":sha(panel),
            "jar_sha256":sha(jar) if jar else None,"originals":{},"native":{},"admission":{}}
    for ver,exe in versions.items():
        versiondir=work/ver
        versiondir.mkdir()
        version={"executable_sha256":sha(exe),"results":{}}
        report["originals"][ver]=version
        for label,vcf_path,kind,adapter,options,flags,suffix,native,extra in comparisons(work):
            if kind=="ld" and ver!="0.1.16":
                continue  # The paper leaves LD edition unspecified; qualify its role under 0.1.16.
            direct=versiondir/(label+"-direct")
            direct.mkdir()
            runtime=args.ld_executable.resolve(strict=True) if kind=="ld" else exe
            invoke([runtime,"--vcf",vcf_path,*options,"--out","result"],versiondir,label+"-direct",cwd=direct)
            ref=direct/("result."+suffix)
            result=initial_reference_summary(ref,suffix)
            result["original_output_sha256"]=sha(ref)
            if kind=="ld":
                result["distribution_ld_executable_sha256"]=sha(runtime)
            if jar:
                project=versiondir/(label+"-adapter")
                invoke(["java","-jar",jar,"vcftools",adapter,"--input",vcf_path,*flags,
                        "--runtime-version",ver,"--executable",runtime,"--out",project,"--no-config","--no-log"],
                       versiondir,label+"-adapter")
                if sha(project/("result."+suffix))!=sha(ref):
                    raise ValueError(f"Packaged {ver} {label} does not match direct output")
                result["adapter_bytes_identical"]=True
                if native:
                    for minimum in ([1,3] if native=="fst-windows" else [1]):
                        key=label+(("-min"+str(minimum)) if minimum>1 else "")
                        target=work/(key+"-java")
                        if not target.exists():
                            nf=flags if native!="ld-pairs" else ["--mode",flags[1],"--pairs",work/"pairs.tsv"]
                            if minimum>1:
                                nf=nf+["--min-sites",minimum]
                            invoke(["java","-jar",jar,"vcftools",native,"--input",vcf_path,*nf,
                                    "--out",target,"--no-config","--no-log"],work,key+"-java")
                        comp=compare_native(native,ref,target,minimum)
                        if native=="ld-pairs":
                            comp["independent_correlation_max_abs_error"]=independent_ld(target/"ld.tsv",vcf_path,flags[1])
                        report["native"].setdefault(key,{})[ver]=comp
            version["results"][label]=result
    if jar and versions:
        ver,exe=next(iter(versions.items()))
        alternatives=[i for i in VERSIONS if i!=ver]
        for case,wanted,path,version in [("missing-runtime",3,work/"no-vcftools",ver),
                                        ("wrong-version",3,exe,alternatives[0])]:
            output=work/case
            invoke(["java","-jar",jar,"vcftools","pi-original","--input",work/"all.vcf","--out",output,
                    "--executable",path,"--runtime-version",version,"--no-config","--no-log"],work,case,wanted)
            if list(output.glob("result.*")) or not (output/"WARNINGS.md").is_file():
                raise ValueError("Skipped analysis must explain its prerequisite and withhold scientific files")
            report["admission"][case]={"exit":wanted,"scientific_files":0,"warnings":True}
    if jar:
        for name,op,options in [
            ("polyploid-failure","pi-windows",["--input",work/"polyploid.vcf","--window","10"]),
            ("overlap-failure","fst-windows",["--input",work/"edge-fst.vcf","--pop1",work/"A.txt",
                                              "--pop2",work/"A.txt","--window","10"])]:
            target=work/name
            invoke(["java","-jar",jar,"vcftools",op,*options,"--out",target,"--no-config","--no-log"],work,name,2)
            if (target/"windows.tsv").exists():
                raise ValueError("A failed native analysis published a scientific output")
            report["admission"][name]={"exit":2,"scientific_files":0}
    (work/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(work/"comparison.json")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True,help="Public Phase 3 GRCh37 TBX15 1:119425669-119532179 VCF")
    parser.add_argument("--panel",type=Path,required=True,help="Phase 3 integrated all-sample panel")
    parser.add_argument("--jar",type=Path,help="Packaged Java executable. Omit for direct reference outputs only")
    parser.add_argument("--original",action="append",required=True,help="VERSION=path, repeat for original releases")
    parser.add_argument("--ld-executable",type=Path,default=Path("/usr/bin/vcftools"),help="Distribution 0.1.16 executable for the unversioned LD comparison")
    parser.add_argument("--out",type=Path,required=True,help="New directory for inputs, direct outputs and comparisons")
    run(parser.parse_args())
