# SPDX-License-Identifier: GPL-3.0-or-later
"""Execute the original Bowtie 1.3.1 applications, then validate their scientific products."""
import argparse
import bz2
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

PARTS=("1","2","3","4","rev.1","rev.2")
FIELDS=("processed","aligned","unaligned","suppressed","reported_templates","reported_alignments")


class Unavailable(Exception):
    pass


def require(ok,message):
    if not ok:raise ValueError(message)


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()


def binary(name,bindir,version):
    found=shutil.which(name,path=str(bindir) if bindir else None)
    if not found:raise Unavailable(f"Missing original {name}. Supply the Bowtie {version} binary directory.")
    exe=Path(found).resolve()
    try:r=subprocess.run([str(exe),"--version"],capture_output=True,text=True,timeout=30)
    except OSError as exc:raise Unavailable(f"Cannot start {name}: {exc}") from exc
    lines=(r.stdout+"\n"+r.stderr).splitlines()
    if r.returncode or not any(re.search(r"\bversion\s+"+re.escape(version)+r"(?:\s|$)",line) for line in lines):
        raise Unavailable(f"Expected {name} version {version}. Observed {lines[0][:200] if lines else 'no version'}")
    return str(exe),{"program":name,"version":version,"launcher_sha256":sha(exe),"version_line":lines[0]}


def invoke(cmd,output,log):
    with output.open("wb") as stdout,log.open("wb") as stderr:
        code=subprocess.run(list(map(str,cmd)),stdout=stdout,stderr=stderr).returncode
    if code:
        with log.open("rb") as f:
            f.seek(max(0,log.stat().st_size-5000));detail=f.read().decode("utf8","replace").strip().splitlines()
        raise ValueError(f"Original Bowtie returned {code}. "+" ".join(detail[-4:])[:1100])


def components(prefix,large=False):
    def files(ext):return [Path(str(prefix)+"."+n+"."+ext) for n in PARTS]
    small=files("ebwt");big=files("ebwtl")
    candidates=big if large or (not small[0].is_file() and big[0].is_file()) else small
    if all(p.is_file() and p.stat().st_size>0 for p in candidates):return candidates
    if any(p.is_file() for p in small+big):
        raise ValueError("Incomplete requested Bowtie 1 index. Restore all six .ebwt or .ebwtl files for this prefix or rerun build-original.")
    raise Unavailable(f"No Bowtie 1 index files found at {prefix}. Supply its prefix or use build-original.")


def sequence_file(source,dest):
    with source.open("rb") as f:magic=f.read(3)
    opener=gzip.open if magic.startswith(b"\x1f\x8b") else (bz2.open if magic==b"BZh" else None)
    if opener:
        # The 1.3.1 wrapper otherwise expands compressed inputs beside the user's file.
        with opener(source,"rb") as inp,dest.open("xb") as out:shutil.copyfileobj(inp,out,1024*1024)
    else:
        try:dest.symlink_to(source.resolve())
        except OSError:shutil.copyfile(source,dest)
    return dest


def sequence_count(path,fmt):
    with path.open("rb") as f:
        if fmt=="fasta":
            n=length=0
            for line in f:
                line=line.rstrip()
                if not line:continue
                if line.startswith(b">"):
                    require(n==0 or length>0,f"Empty FASTA sequence in {path.name}")
                    n+=1;length=0
                else:
                    require(n>0,f"Expected a FASTA header in {path.name}");length+=len(line)
            require(n==0 or length>0,f"Empty FASTA sequence in {path.name}")
            return n
        n=0
        for line in f:
            if not line.strip():continue
            require(line.startswith(b"@"),f"Expected FASTQ read header for record {n+1} in {path.name}")
            bases=0
            for seq in f:
                if seq.startswith(b"+"):break
                bases+=len(seq.rstrip(b"\r\n"))
            else:raise ValueError(f"Missing FASTQ quality header at record {n+1} in {path.name}")
            require(bases>0,f"Empty FASTQ read at record {n+1} in {path.name}")
            quality=0
            while quality<bases:
                line=f.readline()
                require(bool(line),f"Truncated FASTQ quality at record {n+1} in {path.name}")
                quality+=len(line.rstrip(b"\r\n"))
            require(quality==bases,f"FASTQ sequence and quality lengths differ at record {n+1} in {path.name}")
            n+=1
        return n


def inspect_index(a,provenance):
    parts=components(a.index,a.large_index)
    exe,meta=binary("bowtie-inspect",a.bin_dir,a.version)
    provenance.update(meta)
    flags=["--large-index"] if parts[0].suffix==".ebwtl" else []
    for mode,name in [([],"reference.fasta"),(["-n"],"names.txt"),(["-s"],"index-summary.tsv")]:
        invoke([exe,*flags,*mode,a.index],Path(name),Path("inspect-"+name+".log"))
    names=Path("names.txt").read_text().splitlines()
    require(bool(names) and sequence_count(Path("reference.fasta"),"fasta")==len(names),"Incomplete original index reconstruction")
    provenance.update(index_prefix=str(a.index),reference_count=len(names),index_sha256={p.name:sha(p) for p in parts})


def build(a,provenance,scratch):
    exe,meta=binary("bowtie-build",a.bin_dir,a.version);provenance.update(meta)
    files=[sequence_file(p,scratch/f"ref-{i}.fa") for i,p in enumerate(a.reference)]
    n=sum(sequence_count(p,"fasta") for p in files)
    require(n>0,"Reference FASTA contains no records")
    cmd=[exe,"--seed",str(a.seed)]
    if a.version=="1.3.1":cmd.extend(["--threads",str(a.threads)])
    else:require(a.threads==1,"Bowtie 1.0.0 builds indexes with one thread")
    if a.large_index:cmd.append("--large-index")
    invoke(cmd+[",".join(str(p) for p in files),"index"],Path("build.log"),Path("original.log"))
    parts=components(Path("index"),a.large_index)
    provenance.update(reference_count=n,threads=a.threads,seed=a.seed,reference_sha256={str(p):sha(p) for p in a.reference},
                      index_sha256={p.name:sha(p) for p in parts},index_extension=parts[0].suffix.lstrip("."))

def accounting(log,version):
    text=log.read_text(encoding="utf8",errors="replace")
    def count(label,optional=False):
        match=re.search(r"^# "+re.escape(label)+r":\s*(\d+)",text,re.MULTILINE)
        if match:return int(match.group(1))
        if optional:return 0
        raise ValueError(f"Original alignment summary omitted {label}")
    processed=count("reads processed")
    unaligned=count("reads that failed to align")
    suppressed=count("reads with alignments suppressed due to -m",True)
    sampled=count("reads with alignments sampled due to -M",True)
    original_aligned=count("reads with at least one reported alignment" if version=="1.0.0" else "reads with at least one alignment")
    # 1.0.0 omits both over-limit categories from this line, even when -M emits a mapped SAM record.
    aligned=original_aligned+(suppressed+sampled if version=="1.0.0" else 0)
    reported=re.search(r"^Reported (\d+) (?:paired-end )?alignments?\b",text,re.MULTILINE)
    require(reported or "No alignments" in text,"Missing original alignment count")
    require(processed==aligned+unaligned and aligned>=suppressed+sampled,"Inconsistent original template counts")
    raw_reported=int(reported.group(1)) if reported else 0
    adjusted=raw_reported+(sampled if version=="1.0.0" else 0)
    return (dict(processed=processed,aligned=aligned,unaligned=unaligned,suppressed=suppressed,
                 reported_templates=aligned-suppressed,reported_alignments=adjusted),sampled,
            {"original_alignment_count_line":original_aligned,"original_reported_alignments":raw_reported})


def align(a,provenance,scratch,notices):
    parts=components(a.index,a.large_index)
    exe,meta=binary("bowtie",a.bin_dir,a.version);provenance.update(meta)
    paired=a.mates is not None
    sources=[a.reads]+([a.mates] if paired else [])
    files=[sequence_file(p,scratch/f"reads-{i}.{a.format}") for i,p in enumerate(sources)]
    counts=[sequence_count(p,a.format) for p in files]
    require(len(set(counts))==1,"Paired input files have different numbers of records")
    require(paired or not (a.orientation or a.min_insert is not None or a.max_insert is not None),"Mate geometry requires --mates")
    require(a.mismatches is None or all(x is None for x in (a.seed_mismatches,a.seed_length,a.max_quality_sum)),
            "Choose end-to-end mismatch mode or seed mode")
    require(a.quality is None or a.format=="fastq","A quality encoding requires FASTQ input")
    fmt=a.format
    if counts[0]==0 and fmt=="fastq":
        fmt="fasta"
        notices.append("The supplied FASTQ has zero records. The original FASTA reader processed the same empty input and emitted the SAM header.")
    cmd=[exe,"-S","-p",str(a.threads),"--seed",str(a.seed)]
    if parts[0].suffix==".ebwtl":cmd.append("--large-index")
    if a.mismatches is not None:cmd.extend(["-v",str(a.mismatches)])
    else:
        for flag,v in [("-n",a.seed_mismatches),("-l",a.seed_length),("-e",a.max_quality_sum)]:
            if v is not None:cmd.extend([flag,str(v)])
    if a.report=="all":cmd.append("-a")
    else:
        require(a.report.isdigit() and 0<int(a.report)<=2147483647,"--report must be all or a positive integer")
        cmd.extend(["-k",a.report])
    for flag,v in [("-m",a.suppress_over),("-M",a.sample_over),("-I",a.min_insert),("-X",a.max_insert)]:
        if v is not None:cmd.extend([flag,str(v)])
    require(a.min_insert is None or a.max_insert is None or a.min_insert<=a.max_insert,"Minimum insert exceeds maximum insert")
    for enabled,flag in [(a.best,"--best"),(a.strata,"--strata"),(a.try_hard,"-y"),(a.no_unaligned_sam,"--no-unal"),
                         (a.strand=="forward","--norc"),(a.strand=="reverse","--nofw")]:
        if enabled:cmd.append(flag)
    if a.orientation:cmd.append("--"+a.orientation)
    if a.quality and fmt=="fastq":cmd.append("--"+a.quality+"-quals")
    sides=[(k,flag) for k,flag in [("unaligned","--un"),("suppressed","--max"),("aligned","--al")] if getattr(a,k)]
    for key,flag in sides:cmd.extend([flag,key+"."+a.format])
    cmd.extend(["-q" if fmt=="fastq" else "-f"])
    if a.version=="1.3.1":cmd.append("-x")
    cmd.append(str(a.index))
    cmd.extend(["-1",files[0],"-2",files[1]] if paired else [files[0]])
    invoke(cmd,Path("alignments.sam"),Path("original.log"))
    totals,sampled,raw_counts=accounting(Path("original.log"),a.version)
    require(totals["processed"]==counts[0],"Original processed count differs from supplied templates")
    with Path("alignments.sam").open("rb") as sam:
        mapped=unmapped=0
        for line in sam:
            if line.startswith((b"@HD\t",b"@SQ\t",b"@PG\t",b"@RG\t",b"@CO\t")):continue
            fields=line.split(b"\t",3)
            require(len(fields)>=3,"Invalid original SAM record")
            if int(fields[1])&4:unmapped+=1
            else:mapped+=1
    require(mapped==totals["reported_alignments"]*(2 if paired else 1),"Original SAM mapped records disagree with alignment report")
    require(not a.no_unaligned_sam or not unmapped,"Unexpected unmapped SAM records under --no-unaligned-sam")
    over=totals["suppressed"]+sampled
    expected={"unaligned":totals["unaligned"]+(0 if a.suppressed else over),
              "suppressed":over,"aligned":totals["aligned"]-over}
    side_info={}
    for key,flag in sides:
        names=[f"{key}_{mate}.{a.format}" for mate in (1,2)] if paired else [key+"."+a.format]
        for name in names:
            path=Path(name)
            supplied=path.exists()
            if not supplied:
                require(expected[key]==0,f"Original omitted {name} despite expected reads")
                path.touch()
            count=sequence_count(path,a.format)
            require(count==expected[key],f"Original {name} count {count} disagrees with expected {expected[key]}")
            side_info[name]={"records":count,"empty_file_added":not supplied}
    if a.unaligned and not a.suppressed and over:
        notices.append("Original --un includes over-limit reads when --max is absent. Add --suppressed to obtain an exclusive unaligned stream.")
    with Path("summary.tsv").open("w",encoding="utf8",newline="") as f:
        tab=csv.DictWriter(f,fieldnames=FIELDS,delimiter="\t",lineterminator="\n");tab.writeheader();tab.writerow(totals)
    provenance.update(arguments=[str(x) for x in cmd[1:]],input_format=a.format,original_input_mode=fmt,paired=paired,
                      reads_sha256={str(p):sha(p) for p in sources},index_prefix=str(a.index),index_sha256={p.name:sha(p) for p in parts},
                      template_counts=totals,original_log_counts=raw_counts,sampled_over_limit=sampled,mapped_sam_records=mapped,unmapped_sam_records=unmapped,side_files=side_info)


def main():
    parser=argparse.ArgumentParser()
    subs=parser.add_subparsers(dest="operation",required=True)
    b=subs.add_parser("build");b.add_argument("--reference",action="append",required=True,type=Path)
    h=subs.add_parser("inspect")
    p=subs.add_parser("align")
    for q in (b,h,p):
        q.add_argument("--version",choices=("1.0.0","1.3.1"),default="1.3.1")
        q.add_argument("--bin-dir",type=Path);q.add_argument("--large-index",action="store_true")
    for q in (h,p):q.add_argument("--index",type=Path,required=True)
    for q in (b,p):
        q.add_argument("--threads",type=int,default=1);q.add_argument("--seed",type=int,default=0)
    p.add_argument("--reads",type=Path,required=True);p.add_argument("--mates",type=Path)
    p.add_argument("--orientation",choices=("fr","rf","ff"))
    p.add_argument("--format",choices=("fastq","fasta"),default="fastq")
    p.add_argument("--quality",choices=("phred33","phred64","solexa"))
    p.add_argument("--strand",choices=("both","forward","reverse"),default="both")
    p.add_argument("--report",default="1")
    for opt in ("mismatches","seed-mismatches","seed-length","max-quality-sum","suppress-over","sample-over","min-insert","max-insert"):
        p.add_argument("--"+opt,type=int)
    for opt in ("best","strata","try-hard","unaligned","suppressed","aligned","no-unaligned-sam"):
        p.add_argument("--"+opt,action="store_true")
    a=parser.parse_args()
    limits={"threads":(1,1024),"seed":(0,2147483647),"mismatches":(0,3),"seed_mismatches":(0,3),
            "seed_length":(5,2147483647),"max_quality_sum":(0,2147483647),"suppress_over":(1,2147483647),
            "sample_over":(1,2147483647),"min_insert":(0,2147483647),"max_insert":(0,2147483647)}
    for key,(low,high) in limits.items():
        v=getattr(a,key,None)
        require(v is None or low<=v<=high,"--"+key.replace("_","-")+f" must lie in [{low}, {high}]")
    if a.version=="1.0.0" and getattr(a,"no_unaligned_sam",False):
        raise ValueError("Bowtie 1.0.0 lacks --no-unaligned-sam. Omit it to retain the historical SAM output.")
    if a.version=="1.0.0" and a.large_index:raise ValueError("Bowtie 1.0.0 supports its original small indexes; use 1.3.1 for large indexes")
    provenance={};notices=[]
    with tempfile.TemporaryDirectory(prefix="read-inputs-",dir=".") as folder:
        scratch=Path(folder)
        if a.operation=="build":build(a,provenance,scratch)
        elif a.operation=="align":align(a,provenance,scratch,notices)
        else:inspect_index(a,provenance)
    Path("source.json").write_text(json.dumps(provenance,indent=2)+"\n",encoding="utf8")
    if notices:Path("upstream-warnings.txt").write_text("\n".join(notices)+"\n",encoding="utf8")


if __name__=="__main__":
    try:main()
    except Unavailable as e:
        print("Original Bowtie unavailable.",e,file=sys.stderr);sys.exit(3)
    except Exception as e:
        print("Original Bowtie failed.",e,file=sys.stderr);sys.exit(2)
