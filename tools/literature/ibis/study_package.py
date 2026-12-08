"""Run and check IBIS on the named paper cohort controls and measured Hazelton release.

Keep every input/output containing sample identifiers in the private working directory.
Emit aggregate counts, group metrics and software comparisons only.
"""
import argparse
import collections
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess

def table(file):
    with file.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def run(args,destination):
    with destination.open("x") as log:subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def pairkeys(row):
    return tuple(sorted(row[:2]))+(row[2],)

def rows(file,ancibd=False):
    if ancibd:return [(r["iid1"],r["iid2"],r["ch"],100*float(r["StartM"]),100*float(r["EndM"])) for r in table(file)]
    return [(r["iid1"],r["iid2"],r["chromosome"],float(r["start_cm"]),float(r["end_cm"])) for r in table(file)]

def compare_metrics(folder,truth,calls):
    metrics=table(folder/"metrics.tsv");matching=table(folder/"matches.tsv")
    sums=[]
    for metric,queries,refs in [("precision",calls,truth),("recall",truth,calls)]:
        want=[x for x in matching if x["metric"]==metric]
        eligible=[x for x in queries if x[4]-x[3]>=5]
        assert len(want)==len(eligible)
        bins=[("[5,6)",5,6),("[6,8)",6,8),("[8,12)",8,12),("[12,inf)",12,math.inf)]
        tally=collections.defaultdict(list)
        for r,q in zip(want,eligible):
            size=q[4]-q[3]
            best=max((max(0,min(q[4],t[4])-max(q[3],t[3])) for t in refs if pairkeys(t)==pairkeys(q)),default=0.)
            frac=best/size
            passes=frac>=.5
            assert math.isclose(float(r["overlap_cm"]),best,abs_tol=1e-9)
            assert math.isclose(float(r["fraction_of_query"]),frac,abs_tol=1e-10)
            assert (r["matched"]=="true")==passes
            category=next(key for key,lo,hi in bins if lo<=size<hi)
            assert category==r["bin_cm"]
            tally[category].append((size,passes))
        combined=[]
        for key,_,_ in bins:
            group=tally[key];combined.extend(group)
            sr=next(x for x in metrics if x["metric"]==metric and x["bin_cm"]==key)
            total=sum(k for k,_ in group);matched=sum(k for k,b in group if b)
            assert int(sr["segments"])==len(group) and int(sr["matched"])==sum(b for _,b in group)
            assert math.isclose(float(sr["total_cm"]),total,abs_tol=1e-9) and math.isclose(float(sr["matched_segment_cm"]),matched,abs_tol=1e-9)
            for field,num,den in [("segment_fraction",sum(b for _,b in group),len(group)),("length_weighted_fraction",matched,total)]:
                assert (sr[field]=="NA" if den==0 else math.isclose(float(sr[field]),num/den,abs_tol=1e-12))
        sums.append(dict(metric=metric,eligible=len(combined),matched=sum(b for _,b in combined),all_queries=len(queries),
                         bins_checked=len(bins),eligible_cm=sum(k for k,_ in combined),matched_full_segment_cm=sum(k for k,b in combined if b)))
    return sums

def content_check(direct,native,fam):
    ref={}
    for line in fam.open():
        fid,iid,*_=line.split()
        assert iid not in ref
        ref[fid+":"+iid]=iid
    def key(x):
        return tuple(sorted(x[:2]))+tuple(x[2:])
    original=collections.Counter()
    for line in direct.open():
        v=line.split()
        assert len(v)==12 and v[0] in ref and v[1] in ref
        original[key([ref[v[0]],ref[v[1]],*v[2:]])]+=1
    with native.open() as handle:
        reader=csv.reader(handle,delimiter="\t");header=next(reader)
        assert len(header)==12
        rewritten=collections.Counter(key(row) for row in reader)
    assert original==rewritten
    return sum(original.values())

def main(root,jar,installed,out):
    assert root.is_dir() and installed.is_file()
    out.mkdir(exist_ok=False)
    empty=out/"empty-truth.tsv"
    empty.write_text("iid1\tiid2\tchromosome\tstart_cm\tend_cm\n")
    jarhash=sha(jar)
    java=["java","-Xmx512m","-jar",str(jar),"ibis"]
    reported=[]
    ancfile=root/"ancibd-measured.tsv"
    anc=rows(ancfile,True)
    for name in ["negative-diploid","hazelton-gt","hazelton-gp99"]:
        panel=root/name
        n=len(panel.with_suffix(".fam").read_text().splitlines())
        truthfile=empty if name=="negative-diploid" else ancfile
        reference=[] if name=="negative-diploid" else anc
        for cm in [4,7]:
            case=out/(name+"-"+str(cm));case.mkdir()
            direct=case/"direct"
            run([str(installed),"-bfile",str(panel),"-mL",str(cm),"-t","1","-o",str(direct)],case/"direct.log")
            run([*java,"original","--bfile",str(panel),"--min-length",str(cm),"--executable",str(installed),"--out",str(case/"original")],case/"original.log")
            run([*java,"detect","--bfile",str(panel),"--min-cm",str(cm),"--out",str(case/"native")],case/"native.log")
            refseg=direct.with_suffix(".seg");actual=case/"native/segments.tsv"
            assert refseg.read_bytes()==(case/"original/original/ibis.seg").read_bytes()
            pilot=root/f"direct-{name}-{cm}.seg"
            if pilot.exists():
                assert refseg.read_bytes()==pilot.read_bytes()
            nseg=content_check(refseg,actual,panel.with_suffix(".fam"))
            calls=rows(actual)
            evaluate=[*java,"evaluate","--truth",str(truthfile)]
            run([*evaluate,"--calls",str(actual),"--out",str(case/"eval-iid")],case/"eval-iid.log")
            calc=compare_metrics(case/"eval-iid",reference,calls)
            # Both genuine formats are deliberately compared. Only unambiguous aliases from the
            # supplied FAM are eligible for joins. Never split participant identifiers on punctuation.
            run([*evaluate,"--calls",str(refseg),"--fam",str(panel.with_suffix(".fam")),"--out",str(case/"eval-fam")],case/"eval-fam.log")
            calc2=compare_metrics(case/"eval-fam",reference,calls)
            assert calc==calc2 and (case/"eval-iid/metrics.tsv").read_bytes()==(case/"eval-fam/metrics.tsv").read_bytes()
            warning=None
            if calls and reference:
                run([*evaluate,"--calls",str(refseg),"--out",str(case/"eval-disjoint")],case/"eval-disjoint.log")
                raw=table(case/"eval-disjoint/metrics.tsv")
                assert all(int(r["matched"])==0 for r in raw)
                warnings=[x for x in (case/"eval-disjoint").glob("*") if "warning" in x.name.lower()]
                warning=any("pair" in x.read_text().lower() for x in warnings)
                assert warning
            reported.append(dict(panel=name,samples=n,pair_comparisons=n*(n-1)//2,minimum_cm=cm,segments=nseg,
                                 direct_original_vs_packaged_original_bytes_identical=True,native_compared_columns=12,
                                 native_full_row_multisets_agree=True,metrics=calc,raw_fam_disjoint_warning=warning,
                                 fam_crosswalk_metrics_byte_identical=True))
    result=dict(status="PASS",jar_sha256=jarhash,original_binary_sha256=sha(installed),original_version="1.20.9",
                genotype_preparation={n:json.loads((root/("prepared-"+n+".json")).read_text()) for n in ["hazelton","aadr","references"]},
                studies=reported,remaining_empirical_limits="Exact curated truth and 50 downsampled genotype replicates unavailable. The release-data comparison uses ancIBD as a comparator; it does not establish truth.",
                original_ancibd_comparator=dict(version="0.5",bcftools="1.14",pairs=15,segments=len(anc),
                 positive_pairs=len({pairkeys(x) for x in anc}),minimum_cm=6,unit_test_target_longest_cm=65.8,
                 segment_lengths_cm=sorted(round(x[4]-x[3],4) for x in anc)))
    (root/"public/STUDY-NATIVE.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["root","jar","installed","out"]:p.add_argument(name,type=Path)
    a=p.parse_args()
    main(*(v.resolve() for v in [a.root,a.jar,a.installed,a.out]))
