"""Check the published Table S8 DMRs against historical target regions and bounded GRCh38 sequence."""
import argparse
from bisect import bisect_right
from collections import Counter,defaultdict
import gzip,hashlib,json,statistics,xml.etree.ElementTree as ET,zipfile
from pathlib import Path

NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def read(file):
    with zipfile.ZipFile(file) as z:
        shared=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        book=ET.fromstring(z.read("xl/workbook.xml"))
        sh=next(q for q in book.find(NS+"sheets") if q.get("name")=="S8_KDM2A_episignature")
        rels={q.get("Id"):q.get("Target") for q in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        target=rels[sh.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
        root=ET.fromstring(z.read(target.lstrip("/") if target.startswith("/") else "xl/"+target))
        result=[]
        for row in root.find(NS+"sheetData"):
            vals=[shared[int(c.findtext(NS+"v"))] if c.get("t")=="s" else c.findtext(NS+"v") for c in row]
            if row.get("r")=="1":
                assert vals==["chr","start","stop","q-value","mean methylation difference","#CpGs","p (MWU)","p (2D KS)","mean g1 cases","mean g2 controls"]
                continue
            c,s,e,q,d,n,pm,pk,a,b=vals
            result.append((c,int(s),int(e),float(q),float(d),int(n),float(pm),float(pk),float(a),float(b)))
        return result

def measure(rows,targets,windows):
    bounds=defaultdict(list);counts=Counter();ends=Counter()
    for line in targets.open():
        c,s,e,ann=line.rstrip().split("\t");s=int(s);e=int(e);assert e>s
        bounds[c].append((s,e));counts["target_records"]+=1
    for c,seg in bounds.items():
        merged=[]
        for s,e in sorted(seg):
            if merged and s<=merged[-1][1]:merged[-1][1]=max(e,merged[-1][1])
            else:merged.append([s,e])
        bounds[c]=merged
    starts={c:[s for s,e in regions] for c,regions in bounds.items()}
    keys=[(r[0],r[1],r[2]) for r in rows];assert len(keys)==len(set(keys))
    errs=[];spans=[];diffs=[];cpgs=[];qvals=[];total=0
    for c,s,e,q,d,n,pm,pk,a,b in rows:
        assert 0<=q<=1 and 0<=pm<=1 and 0<=pk<=1 and 0<=a<=100 and 0<=b<=100 and e>s
        counts["case_higher"]+=d>0;counts["case_lower"]+=d<0
        errs.append(abs((a-b)-d));spans.append(e-s);diffs.append(d);cpgs.append(n);qvals.append(q)
        counts["q_lt_0.01"]+=q<.01;counts["abs_diff_ge_10_percentage_points"]+=abs(d)>=10
        counts["abs_diff_gt_10_percentage_points"]+=abs(d)>10;counts["CpG_ge_10"]+=n>=10
        intervals=bounds[c];i=max(0,bisect_right(starts[c],s)-1);over=0
        while i<len(intervals) and intervals[i][0]<e:
            lo,hi=intervals[i];over+=max(0,min(e,hi)-max(s,lo));i+=1
        total+=over;counts["with_target_overlap"]+=over>0;counts["fully_targeted"]+=over==e-s
        seq=windows[f"{c}:{s-2}-{e+2}"];length=e-s
        for label,index in [("first",2),("last",1+length)]:
            ends[label+"_forward_C"]+=seq[index:index+2]=="CG"
            ends[label+"_reverse_G"]+=seq[index-1:index+1]=="CG"
        opportunities=sum((seq[i:i+2]=="CG")+(seq[i-1:i+1]=="CG") for i in range(2,2+length))
        ends["both_strands_at_least_reported_sites"]+=opportunities>=n
        ends["both_strands_exactly_reported_sites"]+=opportunities==n
        for label,offset in [("zero_based",2),("one_based",1)]:
            ends[label+"_start_is_CpG"]+=seq[offset:offset+2]=="CG"
            ends[label+"_stop_is_CpG"]+=seq[offset+length:offset+length+2]=="CG"
            available=seq[offset:offset+length+2].count("CG")
            ends[label+"_at_least_n_CpGs"]+=available>=n
            ends[label+"_exact_n_CpGs"]+=available==n
    return dict(regions=len(rows),chromosomes=len(set(r[0] for r in rows)),counts=dict(counts),reference_CpG_checks=dict(ends),
                median_stop_minus_start_bp=statistics.median(spans),median_inclusive_bp=statistics.median(spans)+1,median_CpGs=statistics.median(cpgs),
                median_signed_percentage_point_difference=statistics.median(diffs),median_absolute_percentage_point_difference=statistics.median(map(abs,diffs)),
                maximum_error_against_group_means_percentage_points=max(errs),total_reported_CpGs=sum(cpgs),
                min_q=min(qvals),max_q=max(qvals),target_overlap_bp=total,total_stop_minus_start_bp=sum(spans))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);r=p.parse_args().root
    vals=read(r/"mmc2.xlsx");windows=json.loads(gzip.decompress((r/"GRCh38-S8-windows.json.gz").read_bytes()))
    report=measure(vals,r/"target.bed",windows)
    report.update(status="PASS",scope="Published aggregate Table S8 and historical GRCh38 target intervals. Target overlap uses reported [start,stop).",
                  workbook_sha256=hashlib.sha256((r/"mmc2.xlsx").read_bytes()).hexdigest(),target_bed_sha256=hashlib.sha256((r/"target.bed").read_bytes()).hexdigest())
    (r/"STUDY-DMR.json").write_text(json.dumps(report,indent=2)+"\n")
