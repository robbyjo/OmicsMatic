# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a verified original FitHiChIP release and inspect its scientific products."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

PINS = {
    "publication-era": ("0ea1ac21be870908c672316ffbb630189dc6fae2", "806f499c91ea79418460540f096f85e74c6b69542576f63efc71890b47ddcefd"),
    "11.0": ("d12860422a1e3bc9965220b1c7de78b0c88f7fa3", "9f3a1572cb7c3484e230f876435af3ebfe6a83252033e6edcb2bd91de0af9820"),
}
SCHEMA_SHA = "32a1a53db52bb05b3679f71e590e9e50ca5d810682bd408e7da0de63e665bef1"
SCOPES = {1:"Peak2Peak", 2:"Peak2NonPeak", 3:"Peak2ALL", 4:"ALL2ALL"}


class Unavailable(Exception):
    pass


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)
    return h.hexdigest()


def stage_source(src,dst,release,schema):
    if not (src/"FitHiChIP_HiCPro.sh").is_file():
        raise Unavailable(f"Missing FitHiChIP_HiCPro.sh in {src}")
    dst.mkdir()
    files=[src/"FitHiChIP_HiCPro.sh"]
    for name in ("Analysis","src"):
        files.extend(p for p in (src/name).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    h=hashlib.sha256()
    for path in sorted(files,key=lambda p:p.relative_to(src).as_posix()):
        rel=path.relative_to(src)
        target=dst/rel
        target.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(path,target)
        h.update(f"{rel.as_posix()}\t{sha(target)}\n".encode())
    pin,expected=PINS[release]
    require(h.hexdigest()==expected,f"Unrecognized original scripts for {release}. Restore source revision {pin}")
    if not schema.is_file() or sha(schema)!=SCHEMA_SHA:
        raise Unavailable("Supply the pinned UCSC interact.as using --interact-schema or install it beside the launcher")
    shutil.copyfile(schema,dst/"interact.as")
    return {"release":release,"revision":pin,"runtime_files":len(files),"runtime_tree_sha256":expected,"interact_as_sha256":SCHEMA_SHA}


def lines(path):
    opener=gzip.open if path.suffix.lower()==".gz" else open
    with opener(path,"rt",encoding="utf-8-sig") as f:
        for n,line in enumerate(f,1):
            if line.strip() and not line.startswith(("#","track ","browser ")):
                yield n,line.rstrip("\r\n").split("\t")


def validate(a):
    sizes={}
    for n,r in lines(a.chrom_sizes):
        require(len(r)==2 and r[0] and r[0] not in sizes and int(r[1])>0,f"Invalid chromosome size row {n}")
        sizes[r[0]]=int(r[1])
    require(sizes,"Empty chromosome size table")
    peaks=matched=0
    for n,r in lines(a.peaks):
        require(len(r)>=3 and 0<=int(r[1])<int(r[2]),f"Invalid peak BED row {n}")
        peaks+=1
        if r[0] in sizes:
            require(int(r[2])<=sizes[r[0]],f"Peak exceeds chromosome length at row {n}")
            matched+=1
    require(matched,"No peak chromosome matches the supplied sizes")
    counts={"peak_records":peaks,"peaks_in_chromosome_sizes":matched}
    if a.contacts:
        kept=skipped=0
        for n,r in lines(a.contacts):
            if n==1 and len(r)>=7 and r[1].lower() in ("start1","s1","start"):
                continue
            require(len(r)>=7 and r[0] and r[3],f"Expected BEDPE plus contact count at row {n}")
            x,y,z,w,c=(int(r[k]) for k in (1,2,4,5,6))
            require(0<=x<y and 0<=z<w and c>=0,f"Invalid contact interval or count at row {n}")
            if r[0]!=r[3] or c==0:
                skipped+=1
                continue
            chrom="chr"+r[0] if r[0][0].isdigit() else r[0]
            require(chrom in sizes and max(y,w)<=sizes[chrom],f"Contact outside chromosome sizes at row {n}")
            require(x%a.resolution==z%a.resolution==0 and y==min(x+a.resolution,sizes[chrom]) and w==min(z+a.resolution,sizes[chrom]),f"Contact row {n} disagrees with --resolution")
            kept+=1
        require(kept,"No positive cis contact rows")
        counts.update(positive_cis_contact_rows=kept,excluded_zero_or_trans_rows=skipped)
    return counts


def command(cmd, env, cwd):
    r=subprocess.run(cmd,env=env,cwd=cwd,capture_output=True,text=True)
    if r.returncode:
        raise Unavailable(f"Prerequisite {cmd[0]} failed: {(r.stderr or r.stdout).strip()[-700:]}")
    return r.stdout.strip()


def runtime(a,work):
    env=os.environ.copy()
    if a.bin_dir:
        env["PATH"]=str(a.bin_dir)+os.pathsep+env.get("PATH","")
    if a.r_library:
        env["R_LIBS_USER"]=str(a.r_library)
    env.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    names=["bash","R","Rscript","python3","bedtools","samtools","tabix","bgzip","macs2","bedToBigBed"]
    if a.release=="publication-era":names.append("HiC-Pro")
    if a.map:names.append("cooler")
    for name in names:
        if not shutil.which(name,path=env["PATH"]):
            raise Unavailable(f"Missing original dependency {name}. Add it to PATH or --bin-dir")
    probe=('p<-c("optparse","data.table","splines","fdrtool","ggplot2","GenomicRanges","IRanges");'
           'stopifnot(all(vapply(p,requireNamespace,logical(1),quietly=TRUE)));'
           'ggplot2::ggsave("check.png",ggplot2::ggplot(),width=1,height=1,units="in");'
           'cat(R.version.string,"\\n");for(k in p)cat(k,as.character(packageVersion(k)),"\\n")')
    info=command(["Rscript","--vanilla","-e",probe],env,work)
    nx=command(["python3","-c","import networkx;print(networkx.__version__)"],env,work)
    return env,{"R_and_packages":info.splitlines(),"networkx":nx}


def link(path,root,name):
    alias=root/name
    alias.symlink_to(path)
    return alias

def regression_table(path,cutoff):
    total=finite=qualifying=0
    with path.open(encoding="utf-8") as stream:
        reader=csv.DictReader(stream,delimiter="\t")
        header=reader.fieldnames or []
        require(set(("chr1","s1","e1","chr2","s2","e2","cc","P-Value_Bias","Q-Value_Bias")).issubset(header),
                f"Unexpected original significance columns in {path.name}")
        for row in reader:
            total+=1
            p,q=row["P-Value_Bias"],row["Q-Value_Bias"]
            if p not in ("NA","NaN","") and q not in ("NA","NaN",""):
                require(0<=float(p)<=1 and 0<=float(q)<=1,"Upstream significance outside [0,1]")
                finite+=1
                if Decimal(q)<cutoff:
                    qualifying+=1
    return total,finite,qualifying


def publish(a,root,q,notices):
    types=(1,2,3,4) if a.interaction_type==5 else (a.interaction_type,)
    with open("products.tsv","w",encoding="utf-8",newline="") as output:
        tab=csv.writer(output,delimiter="\t",lineterminator="\n")
        tab.writerow(["type","foreground","tested_rows","finite_p_q_rows","significant_rows","merged_rows","full","significant","merged"])
        for i in types:
            scope=SCOPES[i]
            loc=root/f"FitHiChIP_{scope}_b{a.resolution}_L{a.min_distance}_U{a.max_distance}"
            if i==3:loc=loc/("P2PBckgr_1" if a.background=="strict" else "P2PBckgr_0")
            loc=loc/"Coverage_Bias"/"FitHiC_BiasCorr"
            stem="FitHiChIP.interactions_FitHiC"
            full=loc/(stem+".bed")
            selected=loc/(stem+"_Q"+q+".bed")
            merged=loc/"Merge_Nearby_Interactions"/(stem+"_Q"+q+"_MergeNearContacts.bed")
            require(full.is_file() and selected.is_file(),f"Missing original {scope} regression output; check depth and peak coverage")
            cutoff=Decimal(q)
            rows,finite,expected=regression_table(full,cutoff)
            require(finite>0,f"No finite original p/q estimates for {scope}. Supply sufficient contacts and peak coverage")
            n_sig,finite_sig,valid_sig=regression_table(selected,cutoff)
            require(n_sig==finite_sig==valid_sig==expected,
                    f"Original {scope} filter disagrees with numeric Q < {q}: "
                    f"{expected} eligible, {n_sig} retained, {valid_sig} retained pass")
            if finite<rows:notices.append(f"{scope}: {rows-finite} original significance estimates are missing.")
            if n_sig==0:notices.append(f"{scope}: zero interactions passed FDR.")
            dest=Path(scope)
            dest.mkdir()
            out_full=dest/"all.tsv";out_sig=dest/"significant.tsv"
            shutil.copyfile(full,out_full);shutil.copyfile(selected,out_sig)
            nm="NA";mpath=""
            if a.merge:
                if merged.is_file() and merged.stat().st_size:
                    with merged.open("rb") as f:nm=max(0,sum(1 for _ in f)-1)
                    mpath=dest/"merged.tsv";shutil.copyfile(merged,mpath)
                    require(nm<=n_sig,"Merged count exceeds original significant contacts")
                else:
                    require(n_sig==0,f"Original merge absent despite {n_sig} significant {scope} interactions")
                    nm=0
            tab.writerow([i,scope,rows,finite,n_sig,nm,out_full.as_posix(),out_sig.as_posix(),str(mpath)])


def main():
    parser=argparse.ArgumentParser()
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--map",type=Path);group.add_argument("--contacts",type=Path)
    for key in ("source-dir","peaks","chrom-sizes","scratch"):
        parser.add_argument("--"+key,type=Path,required=True)
    for key in ("bin-dir","r-library","interact-schema"):
        parser.add_argument("--"+key,type=Path)
    for key in ("resolution","min-distance","max-distance","interaction-type","merge"):
        parser.add_argument("--"+key,type=int,required=True)
    parser.add_argument("--background",choices=("loose","strict"),required=True)
    parser.add_argument("--fdr",required=True)
    parser.add_argument("--release",choices=PINS,required=True)
    a=parser.parse_args()
    work=a.scratch.resolve()
    require(work.is_dir() and not any(work.iterdir()) and re.fullmatch(r"[/A-Za-z0-9_.-]+",str(work)),
            "Expected a new plain-path private temporary directory")
    engine=work/"engine"
    record=stage_source(a.source_dir,engine,a.release,a.interact_schema or a.source_dir/"interact.as")
    env,versions=runtime(a,work)
    counts=validate(a)
    value=Decimal(a.fdr)
    require(value.is_finite() and 0<value<=1,"FDR must be finite and in (0,1]")
    q=format(value,"f")
    config={"PeakFile":link(a.peaks,work,"peaks.bed"+(".gz" if a.peaks.suffix.lower()==".gz" else "")),
            "ChrSizeFile":link(a.chrom_sizes,work,"chrom.sizes"),"OutDir":work/"results","BINSIZE":a.resolution,
            "LowDistThr":a.min_distance,"UppDistThr":a.max_distance,"IntType":a.interaction_type,"QVALUE":q,
            "UseP2PBackgrnd":int(a.background=="strict"),"BiasType":1,"MergeInt":a.merge,"PREFIX":"FitHiChIP","Draw":0}
    if a.map:
        suffix=a.map.suffix.lower()
        require(suffix in (".cool",".mcool"),"Expected a .cool or .mcool file")
        if suffix==".mcool" and a.release=="11.0":
            raise Unavailable("Tag 11.0 cannot select .mcool resolution groups. Select --release publication-era or supply a single-resolution .cool")
        alias=link(a.map,work,"contacts"+suffix)
        uri=str(alias)+(f"::/resolutions/{a.resolution}" if suffix==".mcool" else "")
        versions["cooler"]=command(["cooler","--version"],env,work)
        info=subprocess.run(["cooler","info","-f","bin-size",uri],env=env,cwd=work,capture_output=True,text=True)
        if info.returncode:
            detail=(info.stderr or info.stdout).strip().splitlines()
            raise ValueError(f"Cannot read the supplied Cooler matrix at resolution {a.resolution}. "
                             "Check the file and its resolution groups using cooler ls. "
                             +(detail[-1][:480] if detail else ""))
        actual=info.stdout.strip()
        require(actual==str(a.resolution),f"Cooler bin size {actual} differs from --resolution {a.resolution}")
        config["COOL"]=alias
    else:
        config["Bed"]=link(a.contacts,work,"contacts.bed"+(".gz" if a.contacts.suffix.lower()==".gz" else ""))
    conf=work/"run.conf"
    conf.write_text("".join(f"{k}={v}\n" for k,v in config.items()),encoding="utf-8")
    with open("run.log","w",encoding="utf-8") as log:
        status=subprocess.run(["bash",str(engine/"FitHiChIP_HiCPro.sh"),"-C",str(conf)],cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
    problems=[]
    with open("run.log",encoding="utf-8",errors="replace") as log:
        for ln in log:
            if ln.startswith(("Error in ","Error:","Traceback ","Execution halted","awk: fatal:")) and len(problems)<3:
                problems.append(ln.strip()[:320])
    if status or problems:
        detail=" ".join(problems or [f"Exit {status}; verify upstream dependencies and inputs"])
        if a.interaction_type==5:
            detail+=" Repeat in fresh output directories with --interaction-type 1, 2, 3 and 4 separately to identify the affected foreground."
        raise ValueError("Original FitHiChIP failed. "+detail)
    notices=[]
    publish(a,work/"results",q,notices)
    record.update(dependencies=versions,inputs=counts,settings={k:v for k,v in config.items() if not isinstance(v,Path)})
    Path("source.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    if notices:Path("upstream-warnings.txt").write_text("\n".join(notices)+"\n",encoding="utf-8")


if __name__=="__main__":
    try:
        main()
    except Unavailable as exc:
        print(f"Original FitHiChIP unavailable: {exc}",file=sys.stderr);sys.exit(3)
    except Exception as exc:
        print(f"Original FitHiChIP operation failed: {exc}",file=sys.stderr);sys.exit(2)
