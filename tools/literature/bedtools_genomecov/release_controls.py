"""Replay BEDTools 2.31.1's complete genomecov regression suite and additional option checks."""
import argparse
import base64
from contextlib import redirect_stdout
import hashlib
import json
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import tempfile
from urllib.request import urlopen

# (source filename, upstream options)
CASES=[
    ("three_blocks.bam","-bg"),("three_blocks.bam","-bg -split"),("three_blocks.bam","-bga -split"),
    ("merged.bam","-bga"),("merged.bam","-bga -split"),("three_blocks.bam","-dz -split"),
    ("sam-w-del.bam","-bg"),("y.bam",""),("y.bam","-bg"),("y.bam","-bga"),
    ("y.bed",""),("y.bed","-bg"),("y.bed","-bga"),("pair-chip.bam","-bg -pc"),("chip.bam","-bg -fs 100"),
    ("empty.bam",""),("empty.cram",""),("deep.sam","-d"),
    ("blocks.bed","-bga -split -scale 0.33333333"),
    ("blocks.bed","-dz -split -strand -"),("blocks.bed","-d -strand + -5"),
    ("blocks.bed","-bga -strand - -3"),("blocks.bed","-max 1"),("blocks.bed","-bga -max 1"),
    ("sam-w-del.bam","-bg -ignoreD"),("pair-chip.bam","-dz -du -strand -"),
    ("chip.bam","-bg -5"),("chip.bam","-bg -3"),("pair-chip.bam","-bg -pc -scale 1000000"),
    ("points.bed","-bga"),("blocks.bed","-d -scale 0.00000125"),
    ("aligned.cram","-bg"),("blocks.bed","-bga -scale -0.5"),("overlaps.bed","-bga"),
]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked(cmd,env=None):
    result=subprocess.run(list(map(str,cmd)),capture_output=True,env=env)
    if result.returncode:
        raise ValueError(result.stderr.decode(errors="replace")+result.stdout.decode(errors="replace"))
    return result.stdout


def fixtures(directory,manifest):
    for name,ref in manifest["files"].items():
        with urlopen(ref["source"],timeout=60) as stream:data=stream.read()
        if digest(data)!=ref["sha256"]:raise ValueError("Source checksum changed: "+name)
        (directory/name).write_bytes(data)
    (directory/"blocks.bed").write_bytes(
        b"2\t3\t13\tx\t0\t+\t3\t13\t0\t2\t3,2,\t0,8,\n"
        b"2\t1\t11\ty\t0\t-\t1\t11\t0\t2\t2,3,\t0,7,\n"
        b"1\t5\t100\tz\t0\t-\t5\t100\t0\t1\t95,\t0,\n"
        b"1\t0\t100\tw\t0\t+\t0\t100\t0\t1\t100,\t0,\n")
    (directory/"points.bed").write_bytes(b"1\t10\t10\n1\t98\t104\n")
    with (directory/"overlaps.bed").open("w",encoding="utf8",newline="\n") as output:
        for chrom in ("3","1","2"):
            for i in range(523):
                start=(37*i+i*i)%96
                output.write(f"{chrom}\t{start}\t{min(100,start+1+(i%29))}\n")
    with (directory/"deep.sam").open("w",encoding="utf8",newline="\n") as stream,redirect_stdout(stream):
        runpy.run_path(str(directory/"mk-deep.py"),run_name="__main__")


def native_options(flags):
    flags=iter(flags.split())
    opts=[]
    for flag in flags:
        if flag in ("-bg","-bga","-d","-dz"):opts+=["--report",flag[1:]]
        elif flag in ("-scale","-strand","-max","-fs"):
            opts+=[{"-scale":"--scale","-strand":"--strand","-max":"--max-depth","-fs":"--fragment-size"}[flag],next(flags)]
        elif flag in ("-3","-5"):opts+=["--end",flag[1:]]
        else:opts+=[{"-pc":"--paired-fragment","-split":"--split","-ignoreD":"--count-deletions","-du":"--flip-mate2-strand"}[flag],"true"]
    return opts


def upstream(directory,manifest):
    fixtures(directory,manifest)
    samtools=shutil.which("samtools")
    version=checked(["bedtools","--version"]).decode().strip()
    if version!="bedtools v2.31.1":raise ValueError(version)
    blocks=["one_block","three_blocks","two_blocks"]
    header=[line for line in (directory/"one_block.sam").read_bytes().splitlines() if line.startswith(b"@")]
    merged=header+[line for prefix in blocks for line in (directory/(prefix+".sam")).read_bytes().splitlines() if not line.startswith(b"@")]
    (directory/"merged.sam").write_bytes(b"\n".join(merged)+b"\n")
    transfers={}
    for stem in blocks+["sam-w-del","pair-chip","chip","merged"]:
        bam=checked([samtools,"view","--no-PG","-b",directory/(stem+".sam")])
        (directory/(stem+".bam")).write_bytes(bam)
        transfers[stem+".bam"]=base64.b64encode(bam).decode()
    sam=directory/"aligned.sam"
    sam.write_bytes(b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:50000\nr\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n")
    cram=checked([samtools,"view","--no-PG","-C","-T",directory/"test_ref.fa",sam])
    (directory/"aligned.cram").write_bytes(cram)
    transfers["aligned.cram"]=base64.b64encode(cram).decode()
    script=(directory/"test-genomecov.sh").read_text()
    expected=re.findall(r'echo\s+(?:\\\s*)?"([^"]+)"\s*>\s*exp',script)
    if len(expected)!=18:raise ValueError("Upstream oracle changed")
    cases=[]
    for i,(name,flags) in enumerate(CASES,1):
        src=directory/name
        cmd=["bedtools","genomecov"]
        cmd+=(["-i",src,"-g",directory/"genome.txt"] if name.endswith(".bed") else ["-ibam",src])
        env=dict(os.environ,CRAM_REFERENCE=str(directory/"test_ref.fa"),REF_PATH=str(directory))
        data=checked(cmd+flags.split(),env=env)
        if i<=18:
            selected=data.splitlines(keepends=True)[0] if i==18 else data
            if selected!=(expected[i-1]+"\n").encode():raise ValueError(f"Original regression {i} disagrees with upstream output")
        cases.append(dict(case=i,file=name,options=flags,output_sha256=digest(data),lines=len(data.splitlines()),bytes=len(data),
                          official_test=i if i<=18 else None))
    return dict(version=version,source_commit=manifest["source_commit"],samtools_version=checked([samtools,"--version"]).decode(errors="replace").splitlines()[0],
                cases=cases,generated_alignments=transfers)


def native(directory,manifest,oracle,java,jar):
    directory.mkdir(parents=True,exist_ok=False)
    fixtures(directory,manifest)
    for name,encoded in oracle["generated_alignments"].items():(directory/name).write_bytes(base64.b64decode(encoded,validate=True))
    results=[]
    if len(oracle["cases"])!=len(CASES):raise ValueError("Incomplete upstream results")
    for i,((name,flags),case) in enumerate(zip(CASES,oracle["cases"]),1):
        if (case["case"],case["file"],case["options"])!=(i,name,flags):raise ValueError("Upstream case mismatch")
        out=directory/f"case-{i:02}"
        cmd=[java,"-jar",jar,"intervals","--method","genomecov","--input",directory/name,"--genome-build","upstream-test","--out",out]
        if name.endswith(".bed"):cmd+=["--sizes",directory/"genome.txt"]
        if name.endswith(".cram"):cmd+=["--reference",directory/"test_ref.fa"]
        try:checked(cmd+native_options(flags))
        except ValueError as e:
            raise ValueError(str(e)+((out/"WARNINGS.md").read_text() if (out/"WARNINGS.md").exists() else "")) from e
        report=next(p for p in out.iterdir() if p.name in ("coverage.bedgraph","depth.tsv","histogram.tsv"))
        data=report.read_bytes()
        if digest(data)!=case["output_sha256"]:raise ValueError(f"Native case {i} differs; see {report}")
        results.append(dict(case,native_exact_match=True))
    with jar.open("rb") as file:jar_sha=hashlib.file_digest(file,"sha256").hexdigest()
    return dict(version=oracle["version"],samtools_version=oracle["samtools_version"],source_commit=oracle["source_commit"],
                source_sha256={n:r["sha256"] for n,r in manifest["files"].items()},cases=results,jar_sha256=jar_sha)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references",type=Path,required=True)
    p.add_argument("--oracle",type=Path,required=True)
    p.add_argument("--java",type=Path);p.add_argument("--jar",type=Path);p.add_argument("--out",type=Path)
    args=p.parse_args();manifest=json.loads(args.references.read_bytes())
    if args.java:
        result=native(args.out.resolve(),manifest,json.loads(args.oracle.read_bytes()),args.java.resolve(),args.jar.resolve())
        (args.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
        print("Matched",len(result["cases"]),"complete upstream outputs")
    else:
        with tempfile.TemporaryDirectory(prefix="omicsmatic-bedtools-regression-") as tmp:
            result=upstream(Path(tmp),manifest)
        with args.oracle.open("x") as f:json.dump(result,f)
