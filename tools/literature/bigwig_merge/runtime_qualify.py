#!/usr/bin/env python3
"""Compare original UCSC binaries and the Java CLI on bounded genomic signal fixtures."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import pyBigWig
from runtime_install import PINS

def sha(file):
    with file.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def run(command,cwd,log):
    with log.open("wb") as stream:
        return subprocess.run([str(a) for a in command],cwd=cwd,stdout=stream,stderr=subprocess.STDOUT).returncode

def fixtures(w,converter):
    def track(name,sizes,rows):
        chrom=w/(name+".sizes");bg=w/(name+".bg")
        chrom.write_text("".join(f"{c}\t{n}\n" for c,n in sizes))
        bg.write_text("".join("\t".join(map(str,row))+"\n" for row in sorted(rows)))
        subprocess.run([converter,bg,chrom,w/(name+".bw")],check=True)
    chroms=[("chr1",25),("chr2",8),("chr10",9)]
    track("a",chroms,[("chr1",0,1,2),("chr1",1,5,-2),("chr1",6,10,3),("chr1",13,16,3),("chr1",24,25,1),
                       ("chr2",0,2,8),("chr10",3,6,0.125)])
    track("b",chroms+[("chr3",5)],[("chr1",0,2,2),("chr1",2,4,-7),("chr1",6,8,-1),("chr1",8,10,0),
                                  ("chr1",10,13,3),("chr2",7,8,-5),("chr3",1,2,-3)])
    track("other",[("chr1",26)],[("chr1",0,1,1)])
    for name,value in [("large",2**80),("small",1),("cancel",-(2**80))]:
        track(name,[("c",1)],[("c",0,1,value)])
    track("exponents",[("c",20)],[("c",i,i+1,v) for i,v in enumerate([
        0.0001,0.00001,0.9999999,999999.0,1000000,1.23456789,-1.23456789,1.234567e-25,124.125,124.875])])
    track("z",[("c",20)],[("c",15,16,0)])
    track("one",[("n",3)],[("n",0,1,1)])
    track("zero",[("n",3)],[("n",1,2,0)])
    track("chromOrder",[("chr10",3),("chr2",3),("chr02",3),("chr1",3)],
          [(c,0,1,1) for c in ("chr02","chr1","chr10","chr2")])
    with pyBigWig.open(str(w/"emptyChrom.bw"),"w") as out:
        out.addHeader([("chrNone",10),("chr1",25)],maxZooms=0)
        out.addEntries(["chr1"],[21],ends=[22],values=[2.0])
    with pyBigWig.open(str(w/"overlap.bw"),"w") as out:
        out.addHeader([("c",20)],maxZooms=0)
        out.addEntries(["c"]*4,[0,2,2,8],ends=[6,5,7,11],values=[2.,3.,-1.,5.],validate=False)
    with pyBigWig.open(str(w/"steps.bw"),"w") as out:
        out.addHeader([("c",20)],maxZooms=0)
        out.addEntries("c",0,values=[2.,3.,1.],span=2,step=3)
        out.addEntries("c",[10,14],values=[2.,4.],span=2)
    with pyBigWig.open(str(w/"nonfinite.bw"),"w") as out:
        out.addHeader([("c",20)],maxZooms=0)
        out.addEntries(["c"]*4,[0,1,2,3],ends=[1,2,3,4],values=[float("nan"),float("inf"),float("-inf"),1.])
    track("chunk",[("chrBoundary",65539)],[("chrBoundary",0,1,1),("chrBoundary",4095,4097,2),
             ("chrBoundary",8191,8193,3),("chrBoundary",65535,65537,2),("chrBoundary",65538,65539,1)])
    track("blocks",[("chrBoundary",65539)],[("chrBoundary",i,i+1,(i%5)-2) for i in range(2500)])
    (w/"lists").mkdir()
    (w/"lists"/"A").write_text("a.bw\t b.bw\n\n")
    (w/"lists"/"B").write_text("a.bw\n")
    (w/"lists"/"blank").write_text(" \n\t")
    (w/"lists"/"comment").write_text("#not-a-comment\na.bw\n")
    (w/"lists"/"missing").write_text("unavailable.bw\n")
    (w/"bad.bw").write_bytes(b"unrelated plain text\n")

def qualify(args):
    w=args.work.absolute();w.mkdir(exist_ok=False)
    tools=args.tools.resolve(strict=True)
    for v in PINS:
        for name,h in PINS[v].items():assert sha(tools/v/name)==h, (v,name)
    fixtures(w,tools/"v479"/"bedGraphToBigWig")
    cases=[
        ("sum",["a","b"],{}),("negative-and-zero",["a","b"],{"threshold":-30}),
        ("strict-equality",["a","b"],{"threshold":3}),("empty-output",["a","b"],{"threshold":100}),
        ("adjust-gaps",["a","b"],{"adjust":4}),("adjust-after-clipping",["a","b"],{"adjust":2,"clip":1.5,"threshold":-100}),
        ("negative-clip",["a","b"],{"clip":-1,"threshold":-50}),("maximum",["a","b"],{"max":True}),
        ("maximum-zero-floor",["a","b"],{"max":True,"threshold":-1}),
        ("maximum-negative-cap",["a","b"],{"max":True,"clip":-1,"threshold":-1}),
        ("duplicate-file",["a","a"],{}),("order-lost-unit",["large","small","cancel"],{"threshold":-1}),
        ("order-kept-unit",["large","cancel","small"],{"threshold":-1}),
        ("printf-six-digits",["exponents","z"],{"threshold":-10}),
        ("rounding-after-coalescing",["one","zero"],{"adjust":2**54}),
        ("natural-contig-order",["chromOrder","chromOrder"],{}),
        ("declared-empty-contig",["emptyChrom","a"],{"adjust":1}),
        ("overlap-within-input",["overlap","z"],{"threshold":-10}),
        ("overlap-within-input-max",["overlap","z"],{"max":True}),
        ("fixed-and-variable-step",["steps","overlap"],{}),
        ("nonfinite-sum",["nonfinite","z"],{}),("nonfinite-maximum",["nonfinite","z"],{"max":True,"threshold":-1}),
        ("block-and-coordinate-boundaries",["blocks","chunk"],{"threshold":-3}),
        ("list-whitespace",["lists/A"],{"lists":True}),("singleton-list",["lists/B"],{"lists":True}),
        ("empty-list",["lists/blank"],{"lists":True}),("multiple-lists",["lists/A","lists/B"],{"lists":True})]
    errors=[("direct-single-file",["a"],{}),("mismatched-length",["a","other"],{}),
        ("invalid-bigwig",["a","bad"],{}),("missing-bigwig",["a","unavailable"],{}),
        ("literal-list-comment",["lists/comment"],{"lists":True}),("missing-member",["lists/missing"],{"lists":True})]
    result={}; failures={}; raw={}
    jar=args.jar.resolve(strict=True) if args.jar else None
    success={case[0] for case in cases}
    for name,inputs,opts in cases+errors:
        lists=opts.get("lists",False)
        paths=inputs if lists else [p+".bw" for p in inputs]
        kent_opts=[]; native_opts=[]
        for k,v in opts.items():
            if k=="lists":kent_opts.append("-inList")
            elif k=="max":kent_opts.append("-max");native_opts.append("--max")
            else:kent_opts.append(f"-{k}={v}");native_opts.extend(["--"+k,str(v)])
        data=[]; upstream_codes={}
        for version in PINS:
            output=w/(version+"-"+name+".bedGraph")
            code=run([tools/version/"bigWigMerge",*kent_opts,*paths,output],w,w/(version+"-"+name+".log"))
            upstream_codes[version]=code
            if name in success:
                assert code==0,(name,version,code)
                data.append(output.read_bytes())
            else:assert code!=0,(name,version,code)
        if jar:
            out=w/("java-"+name+".bedGraph")
            mapped=[x for p in paths for x in ("--input-list" if lists else "--input",p)]
            rc=run(["java","-jar",jar,"bigwig-merge",*mapped,*native_opts,"--out",out],w,w/("java-"+name+".log"))
            if data:
                assert rc==0,(name,rc,(w/("java-"+name+".log")).read_text()[-1000:])
                data.append(out.read_bytes())
            else:assert rc!=0 and not out.exists(),(name,rc)
        if data:
            assert all(b==data[0] for b in data),name+" bedGraph coordinates, boundaries or formatting differed"
            raw[name]=data[0].decode()
            result[name]=dict(rows=len(raw[name].splitlines()),bytes=len(data[0]),sha256=hashlib.sha256(data[0]).hexdigest())
        else:failures[name]=dict(kent_exit=upstream_codes,native_exit=rc if jar else None)
    assert raw["order-lost-unit"]=="c\t0\t1\t0\n" and raw["order-kept-unit"]=="c\t0\t1\t1\n"
    assert raw["list-whitespace"]==raw["sum"] and not raw["empty-list"] and not raw["empty-output"]
    assert raw["natural-contig-order"].splitlines()[1].startswith("chr2\t")
    assert "chrNone\t0\t10\t1\n" in raw["declared-empty-contig"]
    assert len(raw["rounding-after-coalescing"].splitlines())==2
    assert all(float(r.split("\t")[3])==0 for r in raw["maximum-negative-cap"].splitlines())
    result_doc=dict(status="PASS",jar_sha256=sha(jar) if jar else None,utility="bigWigMerge v2",
                    source_commit="864846249d1323e9d51366ea37d6b3684b0abc9b",executables=PINS,
                    cases=result,failures=failures,successful_cases=len(result),failure_cases=len(failures),
                    casewise_bedgraph_bytes_identical=True,pyBigWig=pyBigWig.__version__)
    dest=w/("ORIGINAL-QUALIFICATION.json" if jar else "ORIGINAL-CONTROLS.json")
    dest.write_text(json.dumps(result_doc,indent=2)+"\n")
    print(dest)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",required=True,type=Path,help="New fixture and result directory")
    p.add_argument("--tools",required=True,type=Path,help="runtime_install.py prefix")
    p.add_argument("--jar",type=Path,help="Packaged Java CLI; omit to compare the two Kent binaries")
    qualify(p.parse_args())
