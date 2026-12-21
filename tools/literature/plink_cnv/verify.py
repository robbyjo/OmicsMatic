#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native per-gene exports with PLINK 1.07 and an independent annotation-scale control."""
import argparse
import csv
from collections import defaultdict, Counter
import hashlib
import io
import json
from pathlib import Path
import random
import subprocess
import sys
import urllib.error
from original import ANNOTATION, ARCHIVE, ARCHIVE_SHA256, HEADER, PINS, author, original

ZIP = "https://s3.amazonaws.com/plink1-assets/1.07/plink1_win32.zip"
ZIP_HASH = "50f2728de8154529d17fcca66c15ddeb4c25daff8ec4273830ddd6be4f111a2c"
EXE_HASH = "0fe96532d87217ae300a09cf0e03764512e2d10a3eb147c9a17b0dfba4a00dfe"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def write(path, data):
    with path.open("w", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(data)


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter="," if path.suffix == ".csv" else "\t"))[1:]


def panel(folder):
    folder.mkdir()
    people = [("F",f"I{i}",0,0,1+i%2,1+(i//2)%2) for i in range(40)]
    people += [("F","U",0,0,0,1),("F","M",0,0,1,-9),("F","Z",0,0,1,0)]
    write(folder/"sample.fam",people)
    ranges = [(1,100,199,"A"),(1,199,200,"B"),(1,200,310,"C"),(2,500,25000,"D"),
              (2,60000,62000,"E"),(3,450000,460000,"F"),(3,999998,1000001,"G")]
    write(folder/"genes.txt",ranges)
    data = [HEADER]
    rng = random.Random(107114)
    for chrom,left,right,label in ranges:
        for i in range(6):
            data.append(("F",f"I{i}",chrom,left,left+20000,i,10,10))
        for i in range(32):
            start = rng.randint(max(1,left-30000),right+5000)
            data.append(("F",f"I{rng.randrange(40)}",chrom,start,start+rng.randint(1,50000),
                         rng.randrange(6),rng.randint(1,300),rng.randint(1,19)))
    data += [("F",iid,1,100,199,1,15,8) for iid in ["I0","I0","U","M","Z","NONE"]]
    data += [("F","I2",1,100,299,3,10,10),("F","I2",1,100,20099,3,10,10),
             ("F","I2",1,100,20100,3,10,9)]
    for end in [999997,999999,2000000]:
        data.append(("F","I4",3,1,end,1,1,1))
    write(folder/"sample.cnv",data)
    return folder/"sample.cnv",folder/"sample.fam",folder/"genes.txt"


def scan(cmd, dest, inputs, kind="all", kb=0, sites=0):
    cnv, fam, genes = inputs
    subprocess.run([*cmd, "--cnv", cnv, "--fam", fam, "--regions", genes, "--out", dest,
                    "--cnv-type", kind, "--cnv-kb", str(kb), "--cnv-sites", str(sites)], check=True)
    require(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == 0, "Native exit")
    return {k: sha(dest/k) for k in ("events.tsv","map.tsv","regions.tsv","summary.csv","excluded.tsv")}


def compare(cmd, root, plink, inputs, kind, kb=0, sites=0):
    dest = root/"native"
    expected = original(plink,root/"reference",*inputs,kind,kb,sites)
    hashes = scan(cmd,dest,inputs,kind,kb,sites)
    events = table(dest/"events.tsv")
    counts = table(dest/"summary.csv")
    markers = table(dest/"map.tsv")
    carriers = table(dest/"regions.tsv")
    family = {tuple(r[:2]):r[-1] for r in map(str.split,inputs[1].read_text().splitlines())}
    source = [r.split() for r in inputs[0].read_text().splitlines()]
    for gene,report in expected.items():
        native = [r[2:] for r in events if r[0]==gene]
        require(native == report["events"],f"Event, type or frequency mismatch in {kind} {gene}")
        require([r[1:] for r in markers if r[0]==gene] == report["map"],f"Map {kind} {gene}")
        require([r for r in counts if r[0]==gene+".log"] == report["counts"],f"CopyN {kind} {gene}")
        ids = {tuple(r[:2]) for r in report["events"]}
        cases = sum(family[k]=="2" for k in ids)
        target = [gene,*map(str,(len(native),len(ids),cases,len(ids)-cases))]
        require([r for r in carriers if r[0]==gene] == [target],f"Distinct carriers {kind} {gene}")
    for r in events:
        require(source[int(r[1])-1]==r[2:-1],"Call row changed")
    require(len(carriers)==len(expected) and all(len(tab)==sum(len(s[key]) for s in expected.values())
            for tab,key in ((events,"events"),(counts,"counts"),(markers,"map"))),"Incomplete comparison")
    return dict(regions=len(expected),events=len(events),counts=len(counts),markers=len(markers),
                repeated=sum(int(e)>int(c) for _,e,c,*_ in carriers),hashes=hashes,
                reference=hashlib.sha256(json.dumps(expected,sort_keys=True).encode()).hexdigest())


def scale(cmd, root):
    # Exercise real published gene spans with artificial events only. These annotations
    # are a control, not the private per-job range files or an exon/complete-CDS filter.
    root.mkdir()
    with author() as z:
        fields = csv.DictReader(io.StringIO(z.read(ANNOTATION).decode("utf8")))
        ranges = [(r["seqname"],int(r["start"]),int(r["end"]),r["gene_id"])
                  for r in fields if r["gene_type"]=="protein_coding"]
    require(len(ranges)==len({r[3] for r in ranges})==20345,"GENCODE v19 inventory")
    write(root/"genes",ranges)
    write(root/"fam",(("F",f"I{i}",0,0,2-i%2,1+i%2) for i in range(100)))
    calls = []
    by_chr = defaultdict(list)
    for i,(chrom,start,end,_) in enumerate(ranges[::7]):
        a = max(1,start-200)
        b = end+200
        row = ("F",f"I{i%100}",chrom,a,b,1 if i%3 else 3,90,40)
        for _ in range(2 if i%17==0 else 1):
            calls.append(row)
            by_chr[chrom].append((len(calls)+1,a,b,i%100))
    write(root/"cnv",[HEADER,*calls])
    dest = root/"native"
    hashes = scan(cmd,dest,[root/"cnv",root/"fam",root/"genes"])
    totals = table(dest/"regions.tsv")
    events = table(dest/"events.tsv")
    groups = defaultdict(list)
    for gene,row,*_ in events:
        groups[gene].append(int(row))
    pairs = 0
    for (chrom,start,end,gene),r in zip(ranges,totals,strict=True):
        hits = [(row,i) for row,a,b,i in by_chr[chrom] if b>=start and a<=end]
        people = {i for row,i in hits}
        cases = sum(i%2 for i in people)
        require(groups.get(gene,[]) == [row for row,i in hits],f"Gene boundaries {gene}")
        require(r==[gene,*map(str,(len(hits),len(people),cases,len(people)-cases))],f"Carriers {gene}")
        pairs += len(hits)
    require(pairs==len(events) and pairs>=len(calls),"Incomplete scale control")
    return dict(genes=len(ranges),simulated=len(calls),pairs=pairs,nonempty=len(groups),hashes=hashes)


def main(args):
    root = args.out.resolve()
    root.mkdir(parents=True,exist_ok=False)
    plink = args.plink.resolve()
    require(sha(plink)==EXE_HASH,"Use the exact PLINK 1.07 Windows executable")
    cmd = [args.java,"-jar",args.jar.resolve(),"plink-tools","--task","cnv-genes"]
    controls = {}
    result = dict(jar_sha256=sha(args.jar),original=EXE_HASH,archive=ZIP,archive_sha256=ZIP_HASH,
                  verifier_sha256=sha(Path(__file__)),source_sha256=sha(Path(__file__).with_name("original.py")),
                  author_archive=ARCHIVE,author_sha256=ARCHIVE_SHA256,members=PINS,controls=controls)
    inputs = panel(root/"panel")
    result["inputs"] = {p.name:sha(p) for p in inputs}
    for kind in ("all","del","dup"):
        controls[kind] = compare(cmd,root/kind,plink,inputs,kind)
    controls["cutoffs"] = compare(cmd,root/"cutoffs",plink,inputs,"all",20,10)
    result["annotation"] = scale(cmd,root/"annotation")
    require(sha(args.jar)==result["jar_sha256"] and sha(plink)==EXE_HASH,"Software changed")
    (root/"comparison.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf8")
    print("Verified",sum(x["regions"] for x in controls.values()),"PLINK exports and 20,345 gene spans.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--plink",type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--out",type=Path,required=True)
    try:
        main(parser.parse_args())
    except (FileNotFoundError,PermissionError,urllib.error.URLError) as error:
        print(f"SKIP3. {error}. Restore the software and study archive access. Retry in a new directory.",file=sys.stderr)
        sys.exit(3)
    except Exception as error:
        print(f"FAIL2. {error}. Check executable digests, inputs and output comparisons. Discard partial results.",file=sys.stderr)
        sys.exit(2)
