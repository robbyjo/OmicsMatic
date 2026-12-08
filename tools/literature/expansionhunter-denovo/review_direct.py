"""Check the unchanged Broad comparator's two tables and the longest same-motif reference repeat choice."""
import argparse
import csv
from collections import Counter,defaultdict
import gzip
import json
import math
from pathlib import Path

from review_acquire import LEVELS
from review_benchmark import rows, Index, motif, dump


def expected(root,label,kind):
    return root/"comparisons"/f"{label}-600-hc.{kind}.tsv.gz"


def reference(root):
    groups=defaultdict(list)
    best={}
    calls={}
    for label in LEVELS:
        for c,d in zip(rows(root/label/"locus.tsv"),rows(expected(root,label,"calls")),strict=True):
            if d["status"]!="UNMATCHED":continue
            k=label,int(d["call_id"]);best[k]=(0,set())
            key=(c["contig"],motif(c["motif"]))
            groups[key].append((int(c["start"])+1-600,int(c["end"])+600,k))
    idx=Index(groups)
    lengths={len(k[1]) for k in groups}
    seen=0
    with gzip.open(root/"reference.bed.gz","rt") as f:
        for line in f:
            c,s,e,m,*_=line.rstrip().split("\t");seen+=1
            if len(m) not in lengths:continue
            k=c,motif(m)
            if k not in groups:continue
            a,b=int(s),int(e);n=b-a
            for ci in idx.hits(k,a,b):
                prev,locs=best[ci]
                if n<prev:continue
                locus=f"{c}:{a}-{b}"
                if prev<n:best[ci]=(n,{locus})
                else:locs.add(locus)
    for label in LEVELS:
        with gzip.open(root/"comparisons"/f"{label}.best-refs.tsv.gz","wt") as f:
            f.write("id\tsize\tregions\n")
            for (name,i),(size,locs) in best.items():
                if name==label:f.write(f"{i}\t{size}\t{','.join(sorted(locs))}\n")
    dump(root/"reference-scan.json",dict(reference_intervals=seen,unmatched_calls=len(best),with_reference=sum(n>0 for n,_ in best.values())))


def validate(root):
    truth={r["LocusId"]:r for r in rows(root/"truth.tsv.gz")}
    results={}
    for label in LEVELS:
        status=list(rows(expected(root,label,"calls")));truth_status={r["truth_id"]:r["status"] for r in rows(expected(root,label,"truth"))}
        candidates=defaultdict(list);per_truth=defaultdict(set)
        for q in rows(expected(root,label,"matches")):
            candidates[int(q["call_id"])].append(q["truth_id"])
            per_truth[q["truth_id"]].add(f"{q['contig']}:{int(q['call_start'])+1}-{q['call_end']}")
        by_key={}; eligible=set()
        for i,(c,s) in enumerate(zip(rows(root/label/"locus.tsv"),status,strict=True),1):
            if s["status"] in ("MATCHED","UNMATCHED"):
                eligible.add(i);key=(c["contig"],int(c["start"])+1,int(c["end"]),c["motif"])
                assert key not in by_key
                by_key[key]=(i,c)
        assert len(by_key)==len(eligible)
        ref={int(v["id"]):v for v in rows(root/"comparisons"/f"{label}.best-refs.tsv.gz")}
        out={};stats=Counter()
        for q in rows(root/"direct"/(label+".EHdn_results_table.with_truth_set_concordance.tsv")):
            key=q["Chrom"],int(q["Start1Based"]),int(q["End1Based"]),q["Motif"]
            i,c=by_key[key];assert i not in out
            assert (q["EHdn Concordance With Truth Set"]=="Matching Expansion In Truth Set")==bool(candidates[i])
            assert int(q["EHdn LocusSize (bp)"])==key[2]-key[1]+1 and q['CanonicalMotif']==motif(c['motif'])
            assert float(q['EHdn NumAnchoredIRRs'])==float(c["num_anc_irrs"])
            assert float(q['EHdn NumAnchoredIRRsNormalized'])==float(c["norm_num_anc_irrs"])
            assert float(q['EHdn NumRepeats'])==float(c["het_str_size"])
            assert math.isclose(float(q['EHdn RepeatSize (bp)']),len(c["motif"])*float(c["het_str_size"]),abs_tol=1e-10)
            if candidates[i]:
                t=max((truth[k] for k in candidates[i]),key=lambda x:float(x["NumRepeatsLongAllele"]))
                assert q["MatchingReferenceLocus"]==t["Locus"] and float(q["TruthSet NumRepeats"])==float(t["NumRepeatsLongAllele"])
                assert float(q["TruthSet RepeatSize (bp)"])==float(t["RepeatSizeLongAllele (bp)"])
                assert abs(float(q["MatchingReferenceLocusSize (bp)"])-float(t["NumRepeatsInReference"])*len(t["Motif"]))<1e-9
                assert q["TruthSet IsPureRepeat"]==t["IsPureRepeat"]
                stats['matching_truth']+=1
            else:
                r=ref[i];locs={v for v in r["regions"].split(',') if v};size=int(r["size"])
                if size:assert q['MatchingReferenceLocus'] in locs
                else:assert q['MatchingReferenceLocus']==''
                assert int(float(q["MatchingReferenceLocusSize (bp)"]))==size and (q['HasMatchingReferenceLocus']=="True")==bool(locs)
                stats['unmatched_with_reference' if size else 'unmatched_without_reference']+=1
            out[i]=q["EHdn Concordance With Truth Set"]
        assert set(out)==eligible
        seen=set()
        for q in rows(root/"direct"/(label+".truth_set_EHdn_comparison_table.tsv")):
            k=q["LocusId"];assert k not in seen
            found=truth_status[k]=="MATCHED"
            assert (q["EHdn Concordance"]=="Matching EHdn Call")==found
            if found:assert q["EHdn ReferenceRegion"] in per_truth[k]
            else:assert q["EHdn ReferenceRegion"]==""
            seen.add(k)
        assert seen==set(truth_status)
        results[label]=dict(call_rows=len(out),truth_rows=len(seen),source_counts_and_repeat_sizes_checked=len(out),**stats)
    dump(root/"REVIEW-DIRECT.json",dict(status="PASS",profiles=results,reference_scan=json.loads((root/"reference-scan.json").read_bytes()),
         source="https://github.com/broadinstitute/str-truth-set/blob/972275cc5eb30c897806b022c412ea880ec11ce2/tool_comparison/scripts/intersect_expansion_hunter_denovo_results_with_truth_set.py",
         scope="All 6 full original script products in both directions. When multiple source matches tie, compare every representative with the full eligible set."))


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("operation",choices=["reference","validate"]);a.add_argument("root",type=Path);o=a.parse_args()
    (reference if o.operation=="reference" else validate)(o.root)
