"""Qualify the GERMLINE2 caller and decoder against the pinned upstream scientific fixture."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import urllib.request

from original_references import BASE, HASHES

PROFILES = {
    "diploid": (["-m","0.9"], ["--min-cm","0.9"]),
    "haploid": (["-m","0.9","-h"], ["--min-cm","0.9","--haploid","true"]),
    "strict": (["-m","2","-g","0"], ["--min-cm","2","--gaps","0"]),
    "frequency": (["-m","1","-f","0.1","-s","0.1"], ["--min-cm","1","--maf","0.1","--skip","0.1"]),
    "dynamic": (["-m","1","-d","50"], ["--min-cm","1","--dynamic","50"]),
    "binary": (["-m","0.9","-b"], ["--min-cm","0.9","--binary","true"]),
    "hapbinary": (["-m","0.9","-h","-b"], ["--min-cm","0.9","--haploid","true","--binary","true"]),
    "none": (["-m","1000"], ["--min-cm","1000"]),
}
SOURCES = {
    "accuracy.cpp":"c5f49f6aff69a5e3d9120b5a490850a04deb713d51be263c9e1ee83da067de54",
    "accuracy.sh":"12618e608d1f95b4b88b1288df0afaf649b1a00862b4bcf8e96ae429c5e91185",
    "avg.awk":"18429961932c4ad1a31d49484a774250f2a2ea72c2058d2620bcbcf8d9fd571e",
}


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)
    return h.hexdigest()


def run(command, log, stdout=None):
    with log.open("ab") as err:
        if stdout is None:
            subprocess.run(command,stdout=err,stderr=err,check=True)
        else:
            with stdout.open("wb") as output:
                subprocess.run(command,stdout=output,stderr=err,check=True)


def sections(path, binary=False):
    """Each record preserves orientation even for lexical sample IDs."""
    values=[]
    with path.open() as f:
        for row in csv.reader(f,delimiter="\t"):
            if binary:
                if len(row)!=9 or row[2] or row[5]:
                    raise ValueError("Unexpected decoded binary output")
                values.append((row[1],row[4],int(row[6]),int(row[7]),float(row[8])))
            else:
                if len(row)!=7:
                    raise ValueError("Unexpected text output")
                values.append((row[0],row[1],int(row[2]),int(row[3]),float(row[4]),int(row[5]),int(row[6])))
    return values


def compare_native(native,reference):
    def grouped(records):
        d=defaultdict(list)
        for i,j,start,end,cm,words,gaps in records:
            d[(i,j,start,end,words,gaps)].append(cm)
        return d
    expected, actual=grouped(reference),grouped(native)
    missing=extra=nonmatching=0
    worst=0.
    examples=[]
    for key in expected.keys() | actual.keys():
        a,b=sorted(expected.get(key,[])),sorted(actual.get(key,[]))
        missing+=max(len(a)-len(b),0)
        extra+=max(len(b)-len(a),0)
        if len(a)!=len(b) and len(examples)<3: examples.append([list(key),len(a),len(b)])
        for x,y in zip(a,b):
            worst=max(abs(x-y),worst)
            nonmatching+=int(not math.isclose(x,y,rel_tol=5.01e-6,abs_tol=1e-12))
    return dict(rows=len(native),missing=missing,extra=extra,cm_outside_six_significant_digit_tolerance=nonmatching,
                maximum_absolute_cm_difference=worst,example_key_differences=examples)


def inspect_named(path,reference,binary):
    with path.open() as f:
        reader=csv.DictReader(f,delimiter="\t")
        assert reader.fieldnames==["id1","id2","start_bp","end_bp","length_cm","words","gaps"]
        count=0
        for count,row in enumerate(reader,1):
            a=reference[count-1]
            assert [row["id1"],row["id2"],int(row["start_bp"]),int(row["end_bp"]),float(row["length_cm"])]==list(a[:5])
            assert (row["words"],row["gaps"])==(("NA","NA") if binary else (str(a[5]),str(a[6])))
        assert count==len(reference)


def truth_overlap(truth,called):
    groups=[defaultdict(list),defaultdict(list)]
    for side,records in enumerate((truth,called)):
        for i,j,start,end,cm,*_ in records:
            if i!=j and cm>0:
                groups[side][tuple(sorted((i,j)))].append((start,end,cm))
    summaries={}
    for side,table in enumerate(groups):
        results=[]
        for ids,records in table.items():
            for start,end,cm in records:
                overlap=sum(max(0,min(end,e)-max(start,s)) for s,e,_ in groups[1-side].get(ids,[]))
                ratio=overlap/(end-start)
                results.append((cm,ratio if side==0 else 1-ratio))
        summaries["TP" if side==0 else "FP"]={}
        for threshold in range(1,11):
            values=[ratio for cm,ratio in results if cm>threshold]
            summaries["TP" if side==0 else "FP"][str(threshold)]=dict(segments=len(values),mean=math.fsum(values)/len(values))
    return summaries


def verify_accuracy(args, diploid, truth):
    evaluator=args.work/"evaluator"
    evaluator.mkdir()
    for name,h in SOURCES.items():
        data=urllib.request.urlopen(BASE+name,timeout=90).read()
        assert hashlib.sha256(data).hexdigest()==h
        (evaluator/name).write_bytes(data)
    run(["g++","-O2","-std=c++11",str(evaluator/"accuracy.cpp"),"-o",str(evaluator/"accuracy")],evaluator/"compile.log")
    stdout=evaluator/"summary.tsv"
    run(["bash",str(evaluator/"accuracy.sh"),str(truth),str(diploid),str(evaluator/"control")],evaluator/"stderr.log",stdout)
    truth_rows=[]
    with truth.open() as f:
        for line in f:
            i,j,s,e,cm=line.split()
            truth_rows.append((i,j,int(s),int(e),float(cm)))
    results=truth_overlap(truth_rows,sections(diploid))
    rows=0
    for line in stdout.read_text().splitlines():
        if line.startswith(("FP","TP")):
            label,threshold,_,n,mean=line.split()
            a=results[label][threshold.split(">")[-1]]
            a["published_script_mean"]=float(mean)
            assert a["segments"]==int(n) and abs(a["mean"]-float(mean))<2e-6, (label,threshold,a,mean)
            rows+=1
    assert rows==20
    return dict(raw_truth_rows=len(truth_rows),thresholds=results,evaluator_source_sha256=SOURCES)


def verify(args):
    args.work.mkdir()
    for name,h in HASHES.items(): assert digest(args.reference/name)==h
    haps=args.reference/"SIM.NE_20000.MATCH_FREQ.SHAPEIT.haps"
    sample=args.reference/"SIM.NE_20000.MATCH_FREQ.SHAPEIT.sample"
    gmap=args.reference/"genMap.1KG.b37.chr1.map"
    original=[str(args.runtime/"g2")]
    parser=args.runtime/"parse_bmatch"
    jar=digest(args.jar)
    report=dict(status="PASS",jar_sha256=jar,release="v1.0",g2_sha256=digest(args.runtime/"g2"),
                parser_sha256=digest(parser),reference_sha256=HASHES,profiles={})
    native_pass=True
    for name,(flags,opts) in PROFILES.items():
        folder=args.work/name
        folder.mkdir()
        packaged=folder/"packaged"
        binary="-b" in flags
        direct=folder/"segments.match"
        prefix=folder/"segments" if binary else direct
        run(original+flags+[str(haps),str(sample),str(gmap),str(prefix)],folder/"direct.log")
        command=["java","-jar",str(args.jar),"germline2"]
        common=["--haps",str(haps),"--sample",str(sample),"--map",str(gmap)]
        if binary:
            run([str(parser),str(prefix)+".bmatch",str(prefix)+".bsid",str(prefix)+".bmid"],folder/"parse.log",direct)
        run(command+["original"]+common+opts+["--g2",original[0],"--out",str(packaged)]
            +(["--parser",str(parser)] if binary else []),folder/"packaged.log")
        products=["segments.match"] + (["segments.bmatch","segments.bsid","segments.bmid"] if binary else [])
        hashes={}
        for product in products:
            h=digest(folder/product)
            assert h==digest(packaged/product),(name,product)
            hashes[product]=h
        fields=sections(direct,binary)
        inspect_named(packaged/"segments.tsv",fields,binary)
        q=dict(rows=len(fields),original_options=flags,equal_direct_bytes=hashes,named_rows_verified=len(fields))
        if not binary:
            native=folder/"native"
            run(command+["call"]+common+opts+["--out",str(native)],folder/"native.log")
            q["native"]=compare_native(sections(native/"segments.match"),fields)
            n=q["native"]
            native_pass &= not(n["missing"] or n["extra"] or n["cm_outside_six_significant_digit_tolerance"])
        else:
            same=sections(args.work/("haploid" if name=="hapbinary" else "diploid")/"segments.match")
            assert len(fields)==len(same) and all(a[:4]==b[:4] for a,b in zip(fields,same))
            q["text_coordinates_and_pairs_equal"]=len(fields)
            q["max_binary_text_cm_difference"]=max((abs(a[4]-b[4]) for a,b in zip(fields,same)),default=0)
        report["profiles"][name]=q
        print(name,len(fields),q.get("native",{}),flush=True)
    diploid=args.work/"diploid/segments.match"
    assert digest(diploid)==HASHES["SIM.NE_20000.MATCH_FREQ.INFERRED.match.TESTED"]
    report["published_diploid_bytes_equal"]=True
    report["truth_overlap"]=verify_accuracy(args,diploid,args.reference/"SIM.NE_20000.TRUE.match")
    report["all_native_profiles_match"]=native_pass
    if not native_pass:report["status"]="NATIVE_DISCREPANCY"
    assert digest(args.jar)==jar
    with args.out.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
    return native_pass


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("work","runtime","reference","jar","out"):
        p.add_argument("--"+key,type=lambda s:Path(s).resolve(),required=True)
    raise SystemExit(0 if verify(p.parse_args()) else 2)
