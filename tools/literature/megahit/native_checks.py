"""Compare Java with the two published MEGAHIT length filters, merge stages and read-stat executables."""
import argparse
import bz2
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

RELEASES = ("1.1.4", "1.2.9")
FILTERS = {"mixed": ("parts", 2), "all": ("parts", 0), "none": ("parts", 100000),
           "missing-comment": ("headers", 0), "compression": ("compressed", 1),
           "short-quality": ("truncated", 0), "half-boundary": ("half", 0), "empty-file": ("empty", 0)}
READS = ("parts", "headers", "compressed", "truncated", "half", "empty", "random", "split-record")
MERGES = {"stage-order": ("stages", 127, 2), "one-iteration": ("single-stage", 31, 0)}

def checksum(data):
    return hashlib.sha256(data).hexdigest()

def pack(work):
    files = {
        "first.fa": b">k31_0 keep me\nACG\nTA\n>ignored not retained\nC\n",
        "second.fq": b"@short lower\r\na\r\n+\r\nI\r\n@two  twice\nnN\ncc\n+two\n##\n$$\n",
        "headers.fa": b">initial\nA\n>with courtesy\nTT\n>without\nG\n>reset \nC\n>noagain\nT\n",
        "short.fq": b"@good alpha\nAAA\n+\nIII\n@bad beta\nTTT\n+\nII\n",
        "half.fa": b">long max\nAAAAA\n>three shorter\nCcC\n>two double\nTG\n",
        "empty.fa": b"", "part1.bin": b">split long\nAAC", "part2.bin": b"GT\n>next x\nACT\n",
        "first.magic": gzip.compress(b">alpha first\r\nAAA\r\n>beta second\r\nCC\r\n",mtime=0),
        "second.magic": bz2.compress(b"@gamma third\ncC\nTT\n+\n##\n!!\n"),
    }
    source = []
    for i in range(801):
        name = f"contig{i}"
        sequence = "acNtg" * ((i * 53) % 91) + "N" * (i % 5)
        source.append(f">{name} ordinal={i}\n{sequence}\n")
    files["random.fa"] = "".join(source).encode()
    lists = {"parts":["first.fa","second.fq"], "headers":["headers.fa"], "compressed":["first.magic","second.magic"],
             "truncated":["short.fq"], "half":["half.fa"], "empty":["empty.fa"], "random":["random.fa"],
             "split-record":["part1.bin","part2.bin"]}
    for name, data in files.items(): (work / name).write_bytes(data)
    for name, items in lists.items(): (work / (name + ".list")).write_text("\n".join(items) + "\n")
    for directory in ("stages","single-stage"):
        (work / directory).mkdir()
    for k in (21, 43, 99, 127):
        (work / "stages" / f"k{k}.final.contigs.fa").write_text(f">k{k}_7 init\nACG\n")
    (work / "stages/k127.contigs.fa").write_text(">k127_1 end\nACGT\n>short skipped\nA\n")
    (work / "stages/k99.contigs.fa").write_text(">not_final earlier\nTG\n")
    (work / "single-stage/k31.contigs.fa").write_text(">only\nCCCC\n")

def data(work, label):
    blocks = []
    for item in (work / (label + ".list")).read_text().splitlines():
        raw = (work / item).read_bytes()
        if raw.startswith(b"\x1f\x8b"): raw = gzip.decompress(raw)
        if raw.startswith(b"BZh"): raw = bz2.decompress(raw)
        blocks.append(raw)
    return b"".join(blocks)

def source(program, inputs, *args):
    r = subprocess.run([program,*map(str,args)],input=inputs,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
    return r.stdout,r.stderr

def reference(args):
    work = args.work
    work.mkdir(exist_ok=False)
    pack(work)
    for release, program in zip(RELEASES, (args.tool114,args.tool129)):
        control = work / release
        control.mkdir()
        for panel,(label,minimum) in FILTERS.items():
            fa, stats = source(program,data(work,label),"filterbylen",minimum)
            (control / (panel + ".fa")).write_bytes(fa)
            (control / (panel + ".stats")).write_bytes(stats)
        for label in READS:
            summary, _ = source(program,data(work,label),"readstat")
            (control / (label + ".reads")).write_bytes(summary)
        for panel,(directory,k,minimum) in MERGES.items():
            root = work / directory
            paths = sorted(root.glob("*.final.contigs.fa")) + [root / f"k{k}.contigs.fa"]
            fa, stats = source(program,b"".join(p.read_bytes() for p in paths),"filterbylen",minimum)
            (control / (panel + ".fa")).write_bytes(fa)
            (control / (panel + ".stats")).write_bytes(stats)

def compare(args):
    work = args.work
    args.out.mkdir(parents=True,exist_ok=False)
    checked = {}
    def verify(release,panel,route,flags,products):
        out = (args.out / (release + "-" + route + "-" + panel)).resolve()
        cmd = [args.java,"-jar",args.jar.resolve(),"megahit",route,"--release",release,"--out",out,*map(str,flags)]
        r = subprocess.run(cmd,cwd=work,capture_output=True)
        if r.returncode: raise ValueError(f"{route}/{panel}: {r.stderr.decode(errors='replace')}")
        assert (out/"analysis-status.json").is_file()
        values = {}
        for dest, original in products:
            a,b=(out/dest).read_bytes(),(work/release/original).read_bytes()
            if a != b: raise ValueError(f"{release}/{route}/{panel}/{dest}: {a[:500]!r} != {b[:500]!r}")
            values[dest]=checksum(b)
        if route == "read-stat":
            raw=(out/'read-stat.txt').read_text().splitlines()
            v=[x.split(": ",1)[1] for x in raw]
            assert (out/"read-stats.tsv").read_text().splitlines()[1].split("\t")==v
        else:
            v=re.fullmatch(r"(\d+) contigs, total (\d+) bp, min (\d+) bp, max (\d+) bp, avg (\d+) bp, N50 (\d+) bp\n",
                           (out/"contig-stats.txt").read_text()).groups()
            assert tuple((out/"contig-stats.tsv").read_text().splitlines()[1].split("\t"))==v
        if panel in ("short-quality","truncated"):
            assert "complete prefix" in (out/"WARNINGS.md").read_text()
        if panel in ("empty","empty-file","none"):
            assert (out/"WARNINGS.md").is_file()
        checked[f"{release}/{route}/{panel}"]=values
    for release in RELEASES:
        for panel,(label,minlen) in FILTERS.items():
            verify(release,panel,"filter-contigs",["--inputs",label+".list","--min-contig-len",minlen],
                   [("final.contigs.fa",panel+".fa"),("contig-stats.txt",panel+".stats")])
        for label in READS:
            verify(release,label,"read-stat",["--inputs",label+".list"],[("read-stat.txt",label+".reads")])
        for panel,(d,k,n) in MERGES.items():
            verify(release,panel,"finalize",["--intermediates",d,"--final-k",k,"--min-contig-len",n],
                   [("final.contigs.fa",panel+".fa"),("contig-stats.txt",panel+".stats")])
    result={"status":"PASS","jar_sha256":checksum(args.jar.read_bytes()),"panels":len(checked),
            "source_outputs_checked":sum(map(len,checked.values())),"exact_source_outputs":checked,
            "tsv_summary_rows_checked":len(checked)}
    args.summary.write_text(json.dumps(result,indent=2)+"\n")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["reference","compare"])
    for k in ("work","tool114","tool129","jar","out","summary"):p.add_argument("--"+k,type=Path)
    p.add_argument("--java",default="java")
    args=p.parse_args()
    if args.operation=="reference":reference(args)
    else:compare(args)

if __name__=="__main__":main()
