"""Independently enumerate same-motif matches and compare the released and recomputed SynDip benchmarks."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path

from review_acquire import LEVELS


def rows(path):
    with (gzip.open(path,"rt") if str(path).endswith(".gz") else path.open()) as f:
        yield from csv.DictReader(f,delimiter="\t")


def dump(path,report):
    path.write_text(json.dumps(report,indent=2)+"\n")


@lru_cache(maxsize=300000)
def motif(unit):
    a=unit.upper()
    rev=a.translate(str.maketrans("ACGTNRYSWKMBDHV","TGCANYRSWMKVHDB"))[::-1]
    return min(s[i:]+s[:i] for s in (a,rev) for i in range(len(s)))


class Index:
    """Interval candidates by start and cumulative maximum end, including nested records."""
    def __init__(self,groups):
        self.groups={}
        for key,data in groups.items():
            data.sort()
            starts=[]; ends=[]; mx=-1
            for a,b,i in data:
                starts.append(a);mx=max(mx,b);ends.append(mx)
            self.groups[key]=(starts,ends,data)

    def hits(self,key,lo,hi):
        if hi<=lo or key not in self.groups: return
        starts,ends,data=self.groups[key];i=bisect_left(starts,hi)-1
        while i>=0 and ends[i]>lo:
            if data[i][1]>lo:yield data[i][2]
            i-=1


def setup(root):
    confident=defaultdict(list)
    with gzip.open(root/"confidence.bed.gz","rt") as src,(root/"confidence.bed").open("w") as dst:
        for i,line in enumerate(src):
            c,a,b,*_=line.rstrip().split("\t");confident[c].append((int(a),int(b),i));dst.write(line)
    truth={}
    with (root/"truth.bed").open("w") as out:
        for r in rows(root/"truth.tsv.gz"):
            if "INS" not in r["INS_or_DEL"] or int(r["MotifSize"])>50:continue
            k=r["LocusId"];assert k not in truth and motif(r["Motif"])==r["CanonicalMotif"]
            a,b=int(r["Start1Based"])-1,int(r["End1Based"]);assert a<=b
            truth[k]=(r["Chrom"],a,b,r["Motif"],r["CanonicalMotif"],int(r["RepeatSizeLongAllele (bp)"]),
                      r["IsPureRepeat"]=="True",r["IsFoundInReference"]=="True",float(r["NumRepeatsLongAllele"]))
            out.write("\t".join(map(str,(r["Chrom"],a,b,r["Motif"],k)))+"\n")
    return Index(confident),truth


def excluded(chrom):
    return chrom.startswith("chrUn_") or chrom.endswith(("_random","_alt","chrM","chrY"))


def compare(root,confidence,truth,label,window,apply_conf=True):
    calls={};groups=defaultdict(list);statuses={}; evidence=Counter()
    for i,r in enumerate(rows(root/label/"locus.tsv"),1):
        c,a,b,m=r["contig"],int(r["start"]),int(r["end"]),r["motif"];assert a<b
        canonical=motif(m);calls[i]=(c,a,b,m,canonical)
        evidence["call_N_motif"]+=("N" in m)
        if excluded(c):
            statuses[i]="EXCLUDED_CONTIG";continue
        if apply_conf:
            assert c in confidence.groups
            if next(confidence.hits(c,a-window,b+window),None) is None:
                statuses[i]="OUTSIDE_CONFIDENCE";continue
        groups[c,canonical].append((a,b+1,i));statuses[i]="UNMATCHED"
    idx=Index(groups);per_call=defaultdict(list);per_truth={}; strata=defaultdict(Counter)
    for k,(c,a,b,unit,canonical,length,pure,inref,copies) in truth.items():
        found=tuple(sorted(idx.hits((c,canonical),a+1-window,b+window)))
        per_truth[k]=found
        for i in found:
            per_call[i].append(k);statuses[i]="MATCHED"
        for bucket in ("all", "pure" if pure else "interrupted", "in_reference" if inref else "absent_from_reference",
                       "long_allele_ge150" if length>=150 else "long_allele_lt150",
                       ("pure" if pure else "interrupted")+("_ge150" if length>=150 else "_lt150"),
                       "motif_2_6" if len(unit)<=6 else "motif_7_24" if len(unit)<25 else "motif_25_50"):
            strata[bucket]["truth"]+=1;strata[bucket]["matched"]+=bool(found)
    tag=f"{label}-{window}-"+("hc" if apply_conf else "all")
    e=root/"comparisons";e.mkdir(exist_ok=True)
    with gzip.open(e/(tag+".calls.tsv.gz"),"wt") as out:
        out.write("call_id\tstatus\tmatched_truth\n")
        for k in calls:out.write(f"{k}\t{statuses[k]}\t{len(per_call[k])}\n")
    with gzip.open(e/(tag+".truth.tsv.gz"),"wt") as out:
        out.write("truth_id\tstatus\tmatched_calls\n")
        for k,v in per_truth.items():out.write(f"{k}\t{'MATCHED' if v else 'UNMATCHED'}\t{len(v)}\n")
    with gzip.open(e/(tag+".matches.tsv.gz"),"wt") as out:
        out.write("call_id\ttruth_id\tcontig\tcall_start\tcall_end\ttruth_start0\ttruth_end0\tcall_motif\ttruth_motif\tdistance\n")
        for i,ks in per_call.items():
            c,a,b,m,_=calls[i]
            for k in ks:
                _,t,z,tm,*_=truth[k]
                out.write("\t".join(map(str,(i,k,c,a,b,t,z,m,tm,max(0,t+1-b,a-z))))+"\n")
    bymotif=defaultdict(Counter)
    for i,(c,a,b,m,can) in calls.items():
        bucket="2_6" if len(m)<=6 else "7_24" if len(m)<25 else "25_50"
        bymotif[bucket][statuses[i]]+=1
    report=dict(input_calls=len(calls),calls=dict(Counter(statuses.values())),truth_records=len(truth),
                matched_pairs=sum(map(len,per_truth.values())),truth_with_multiple_calls=sum(len(v)>1 for v in per_truth.values()),
                calls_with_multiple_truth_loci=sum(len(v)>1 for v in per_call.values()),strata=dict(strata),call_motif_sizes=dict(bymotif),**evidence)
    if window==600 and apply_conf and label!="exome":
        by_id={k:{f"{calls[i][0]}:{calls[i][1]+1}-{calls[i][2]}" for i in found} for k,found in per_truth.items()}
        check={}; selected=0
        for q in rows(root/"published.tsv.gz"):
            if q["Coverage"]!=dict(zip(LEVELS,("40x","30x","20x","10x","05x","exome")))[label]: continue
            k=q["LocusId"];assert k in truth and k not in check
            found=by_id[k];state=(q["EHdn Concordance"]=="Matching EHdn Call");assert bool(found)==state,(label,k)
            if found:
                assert q["EHdn ReferenceRegion"] in found
                selected+=1
            else: assert not q["EHdn ReferenceRegion"]
            check[k]=state
        assert set(check)==set(truth), (label,len(check))
        report["published_truth_decisions_equal"]=len(check);report["published_selected_region_in_matches"]=selected
    return report


def main(root):
    c,t=setup(root)
    profiles={label:compare(root,c,t,label,600) for label in LEVELS}
    sensitivity={str(w):compare(root,c,t,"40x",w) for w in (0,300,1000)}
    sensitivity["600_without_confidence"]=compare(root,c,t,"40x",600,False)
    r=profiles["30x"];assert (r["strata"]["pure_ge150"]["matched"],r["strata"]["pure_ge150"]["truth"])==(321,361)
    assert (r["calls"]["UNMATCHED"],r["calls"]["UNMATCHED"]+r["calls"]["MATCHED"])==(44158,45071)
    dump(root/"REVIEW-BENCHMARK.json",dict(status="PASS",biological_genomes=1,profiles=profiles,sensitivity_40x=sensitivity,
         zero_length_truth=sum(a==b for _,a,b,*_ in t.values()),source_paper_headline="30x: 321/361 pure expansions with long allele >=150 bp, 44,158/45,071 profile calls without a matching high-confidence assembly expansion.",
         scope="Technical depths and exome assays of the same human CHM1/CHM13 synthetic diploid. Eligibility is source-specific. An unmatched interval alone does not establish biological absence or clinical specificity."))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("root",type=Path);main(parser.parse_args().root)
