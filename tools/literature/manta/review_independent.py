"""Compare source breakpoints with the SEQC2 orthogonal truth table and BEDTools intervals."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

WORKBOOK_SHA="11e8d6393b83f0e0b7fdb0b13a57376663fc9662116d78c89a0d5fa530df096b"
FIELDS=("CHROM","POS","ID","REF","ALT","FILTER","INFO/SVTYPE","INFO/MATEID","INFO/END","INFO/CIPOS","INFO/CIEND")


def sha(f):
    with f.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


def read_truth(root,prior):
    sys.path.insert(0,str(prior))
    from study_seqc import truthrows
    x=root/"refs"/"SEQC2-S4.xlsx"
    assert sha(x)==WORKBOOK_SHA
    return truthrows(x)


def query(vcf):
    command=["bcftools","query","-f","\\t".join("%"+x for x in FIELDS)+"\\n",str(vcf)]
    r=subprocess.run(command,capture_output=True,text=True,check=True)
    bc=[l.split("\t") for l in r.stdout.splitlines()]
    py=[]
    for line in vcf.open():
        if line.startswith("#"):continue
        v=line.rstrip("\n").split("\t");assert len(v)==8
        info=dict(item.split("=",1) if "=" in item else (item,True) for item in v[7].split(";"))
        py.append([v[0],v[1],v[2],v[3],v[4],v[6]]+[info.get(k.split("/")[1],".") for k in FIELDS[6:]])
    assert bc==py and len({r[2] for r in bc})==len(bc)
    return bc


def anchor(c,p,ci):
    a,b=map(int,("0,0" if ci=="." else ci).split(","))
    return (c,int(p),max(1,int(p)+a),int(p)+b)


def parse(r):
    c,p,id,ref,alt,filt,kind,mate,end,ci,ciend=r
    first=anchor(c,p,ci)
    if kind=="BND":
        m=re.search(r"([\[\]])([^\[\]]+):(\d+)\1",alt)
        assert m and (m.start()==0)!=(m.end()==len(alt)),id
        local="right" if m.start()==0 else "left";remote="right" if m[1]=="[" else "left"
        return dict(id=id,mate=mate,first=first,remote=(m[2],int(m[3])),kind=kind,side=local,remote_side=remote,filter=filt)
    assert end!=".",id
    second=anchor(c,end,ciend)
    if kind in ("DEL","INS"):a,b="left","right"
    elif kind=="DUP" and alt=="<DUP:TANDEM>":a,b="right","left"
    else:a,b=".","."
    return dict(id=id,mate=".",first=first,second=second,kind=kind,side=a,side2=b,filter=filt)


def adjacencies(records):
    rows={r[2]:parse(r) for r in records};seen=set();out=[]
    for row in rows.values():
        if row["id"] in seen:continue
        ident=row["id"];seen.add(ident);pair=row["kind"]=="BND"
        if pair:
            mate=rows[row["mate"]]; assert mate["mate"]==ident
            assert (row["side"],row["remote_side"])==(mate["remote_side"],mate["side"])
            exact=True
            for a,b in [(row,mate),(mate,row)]:
                c,p=a["remote"];x,center,lo,hi=b["first"]
                assert c==x and lo<=p<=hi
                exact=exact and p==center
            seen.add(mate["id"])
            adjacent=dict(id1=ident,id2=mate["id"],svtype="BND",a=row["first"],b=mate["first"],side1=row["side"],side2=mate["side"],
                          filter1=row["filter"],filter2=mate["filter"],pair_status="reciprocal_exact" if exact else "reciprocal_confidence")
        else:
            adjacent=dict(id1=ident,id2=".",svtype=row["kind"],a=row["first"],b=row["second"],side1=row["side"],side2=row["side2"],
                          filter1=row["filter"],filter2=".",pair_status="single")
        out.append(adjacent)
    assert len(seen)==len(records)
    return out


def bedtools(adj,targets,folder,coordinates):
    query_bed=folder/(coordinates+"-regions.bed")
    with query_bed.open("w") as f:
        for j,a in enumerate(adj):
            spans=[]
            for label,key in (("end1","a"),("end2","b")):
                c,pos,lo,hi=a[key]
                if coordinates=="point":lo=hi=pos
                spans.append((c,lo,hi))
                f.write(f"{c}\t{lo-1}\t{hi}\t{j}\t{label}\n")
            if a["svtype"] in ("DEL","DUP","INV") and spans[0][0]==spans[1][0]:
                f.write(f"{spans[0][0]}\t{min(x[1] for x in spans)-1}\t{max(x[2] for x in spans)}\t{j}\tspan\n")
    r=subprocess.run(["bedtools","intersect","-wa","-wb","-a",str(query_bed),"-b",str(targets)],capture_output=True,text=True,check=True)
    hits=defaultdict(lambda:defaultdict(set))
    for l in r.stdout.splitlines():
        ac,al,ar,j,label,bc,bl,br,bname=l.split("\t")
        assert ac==bc and int(al)<int(br) and int(bl)<int(ar)
        hits[int(j)][bname].add(label)
    return hits


def assign(adj,targets,folder,coordinates):
    hits=bedtools(adj,targets,folder,coordinates)
    profiles={}
    for match in ("breakpoints","span"):
        for filtering in ("pass","all"):
            result={};counts=Counter()
            for j,a in enumerate(adj):
                m={}
                for name,labels in hits[j].items():
                    if "end1" in labels and "end2" in labels: label="both"
                    elif "end1" in labels:label="end1"
                    elif "end2" in labels:label="end2"
                    elif match=="span":label="span"
                    else:continue
                    m[name]=label
                if filtering=="pass" and (a["filter1"]!="PASS" or a["filter2"] not in (".","PASS")):decision="FILTERED"
                else:decision="SELECTED" if m else "OUTSIDE"
                result[a["id1"]]=(decision,m)
                counts[decision]+=1
            profiles[(match,filtering)]=(result,counts)
    return profiles


def one_to_one(adj,truth,tolerance):
    indexed=defaultdict(list)
    for name,(coords,illumina,n_external) in truth.items():
        typ,a,b,p,q=coords;indexed[typ,a,b].append((p,q,name))
    lookup={}
    for k,vs in indexed.items():
        vs.sort();lookup[k]=([x[0] for x in vs],vs)
    graph={}
    for row in adj:
        if row["filter1"]!="PASS" or row["filter2"] not in ("PASS","."):continue
        c,p,_,_=row["a"];d,q,_,_=row["b"];typ=row["svtype"]
        if (d,q)<(c,p):c,d,p,q=d,c,q,p
        if typ=="BND" and c!=d:typ="TRA"
        positions,items=lookup.get((typ,c,d),([],[]))
        graph[row["id1"]]=sorted((abs(x-p)+abs(y-q),name) for x,y,name in items[bisect_left(positions,p-tolerance):bisect_right(positions,p+tolerance)] if abs(y-q)<=tolerance)
    owner={}
    def augment(a,visited):
        for distance,target in graph[a]:
            if target in visited:continue
            visited.add(target)
            if target not in owner or augment(owner[target],visited):
                owner[target]=a;return True
        return False
    for ident in sorted(graph):augment(ident,set())
    return dict(eligible_pass_adjacencies=len(graph),truth_events=len(truth),maximum_one_to_one_matches=len(owner),
                calls_with_any_paired_match=sum(bool(v) for v in graph.values()))


def analyze(root,prior):
    t=read_truth(root,prior);results={}
    s=root/"independent";s.mkdir(exist_ok=True)
    for width in (0,500):
        with (root/"refs"/f"truth-w{width}.bed").open("w") as f:
            for name,(a,_,external) in t.items():
                typ,c1,c2,p,q=a
                for end,(c,pos) in enumerate([(c1,p),(c2,q)],1):
                    f.write(f"{c}\t{max(0,pos-width-1)}\t{pos+width}\t{name}:{end}\n")
    for vcf in sorted((root/"VCF").glob("*.sites.vcf")):
        rep=vcf.name.split(".")[3];folder=s/rep;folder.mkdir(exist_ok=True)
        source=query(vcf);adj=adjacencies(source);profiles={}
        with (folder/"adjacencies.json").open("w") as f:json.dump(adj,f,separators=(",",":"))
        for width in (0,500):
            target=root/"refs"/f"truth-w{width}.bed"
            for coordinates in ("point","confidence"):
                for (match,fil),(calls,counts) in assign(adj,target,folder,coordinates).items():
                    key=f"w{width}-{coordinates}-{match}-{fil}"
                    with gzip.open(folder/(key+".tsv.gz"),"wt") as f:
                        for a in adj:
                            ident=a["id1"];decision,ms=calls[ident]
                            f.write(ident+"\t"+decision+"\t"+json.dumps(ms,separators=(",",":"),sort_keys=True)+"\n")
                    profiles[key]=dict(decisions=dict(counts),overlap_records=sum(len(m) for d,m in calls.values() if d=="SELECTED"))
        results[rep]=dict(records=len(source),adjacencies=len(adj),pairing=dict(Counter(a["pair_status"] for a in adj)),
                          orthogonal_paired_matches={str(v):one_to_one(adj,t,v) for v in (0,100,500,1000)},profiles=profiles)
    b=subprocess.check_output(["bcftools","--version"],text=True).splitlines()[0];bt=subprocess.check_output(["bedtools","--version"],text=True).strip()
    (root/"REVIEW-INDEPENDENT.json").write_text(json.dumps(dict(status="PASS",source_field_comparator=b,interval_comparator=bt,
        truth_events=len(t),targets_per_panel=len(t)*2,truth_source_sha256=WORKBOOK_SHA,
        method="BED4 intervals centered on each source breakpoint at zero or 500 bp. Callset comparison also requires same normalized SV class and both reported endpoints within tolerance, with maximum-cardinality distinct matches. Only interchromosomal source BND is mapped to truth class TRA.",
        replicates=results),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--delly-source",type=Path,default=Path(__file__).resolve().parents[1]/"delly")
    a=p.parse_args();analyze(a.root,a.delly_source)
