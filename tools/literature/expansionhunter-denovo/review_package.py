"""Compare every Java match-loci decision, coordinate, motif and match against independently checked tables."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

from review_acquire import LEVELS
from review_benchmark import dump, motif, rows
from review_custody import sha


def profile(root,jar,label,window,confidence):
    name=f"{label}-{window}-"+("hc" if confidence else "all")
    dest=root/"packaged"/name;dest.parent.mkdir(exist_ok=True)
    if not dest.exists():
        cmd=["java","-Xmx512m","-jar",str(jar),"expansionhunter-denovo","match-loci","--loci",str(root/label/"locus.tsv"),
             "--truth",str(root/"truth.bed"),"--window",str(window),"--out",str(dest)]
        if confidence:cmd.extend(["--confidence",str(root/"confidence.bed")])
        got=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (dest.parent/(name+".log")).write_bytes(got.stdout)
        if got.returncode:raise RuntimeError(f"{name}: exit {got.returncode}; see {name}.log")
    expected=root/"comparisons";counts=Counter();records=Counter()
    source=list(rows(root/label/"locus.tsv"))
    gold=list(rows(expected/(name+".calls.tsv.gz")))
    audit=set()
    for q in rows(dest/"calls.tsv"):
        i=int(q["call_id"]);assert 1<=i<=len(source) and i not in audit
        original=source[i-1];ref=gold[i-1];assert ref["call_id"]==str(i)
        for k in ("contig","motif"):assert q[k]==original[k]
        for k in ("start","end","num_anc_irrs"):assert int(q[k])==int(original[k])
        for k in ("norm_num_anc_irrs","het_str_size"):assert float(q[k])==float(original[k])
        assert q["canonical_motif"]==motif(original["motif"]) and q["status"]==ref["status"] and q["matched_truth"]==ref["matched_truth"]
        counts["calls"]+=1;records[q["status"]]+=1;audit.add(i)
    assert len(audit)==len(gold)==len(source)
    expected_truth={q["truth_id"]:q for q in rows(expected/(name+".truth.tsv.gz"))}
    truth={}
    with (root/"truth.bed").open() as f:
        for line in f:
            c,a,b,m,k=line.rstrip().split("\t");truth[k]=(c,a,b,m)
    seen=set()
    for q in rows(dest/"truth.tsv"):
        k=q["truth_id"];assert k not in seen;seen.add(k)
        r=expected_truth[k];c,a,b,m=truth[k]
        assert (q["contig"],q["start0"],q["end0"],q["motif"],q["canonical_motif"])==(c,a,b,m,motif(m))
        assert q["status"]==r["status"] and q["matched_calls"]==r["matched_calls"]
        counts["truth"]+=1
    assert seen==set(truth)==set(expected_truth)
    columns=("call_id","truth_id","contig","call_start","call_end","truth_start0","truth_end0","call_motif","truth_motif","distance")
    def keys(path):return Counter(tuple(r[k] for k in columns) for r in rows(path))
    pairs=keys(dest/"matches.tsv");assert pairs==keys(expected/(name+".matches.tsv.gz"))
    assert all(n==1 for n in pairs.values());counts["matched_pairs"]=len(pairs)
    return name,dict(status="PASS",compared=dict(counts),source_call_status=dict(records))


def main(root,jar,jar_hash):
    assert sha(jar)==jar_hash and json.loads((root/"REVIEW-BENCHMARK.json").read_bytes())["status"]=="PASS"
    output=root/"packaged";stamp=output/".jar-sha256"
    output.mkdir(exist_ok=True)
    if stamp.exists():
        if stamp.read_text().strip()!=jar_hash:raise ValueError("Use a fresh packaged output directory for a different JAR")
    elif any(output.iterdir()):
        existing=root/"REVIEW-PACKAGE.json"
        if not existing.is_file() or json.loads(existing.read_bytes()).get("jar_sha256")!=jar_hash:
            raise ValueError("The existing packaged results have no completed matching artifact receipt; use a fresh directory")
    stamp.write_text(jar_hash+"\n")
    configs=[(g,600,True) for g in LEVELS]+[("40x",w,True) for w in (0,300,1000)]+[("40x",600,False)]
    with ThreadPoolExecutor(max_workers=2) as e:results=dict(e.map(lambda q:profile(root,jar,*q),configs))
    totals=Counter()
    for r in results.values():totals.update(r["compared"])
    dump(root/"REVIEW-PACKAGE.json",dict(status="PASS",jar_sha256=jar_hash,profiles=results,totals=totals,
         biological_genomes=1,study_scope="Six coverage and platform profiles of CHM1/CHM13, plus three window sensitivity runs and one unmasked control. Every native input row, output count, pair and distance was rechecked."))


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("root",type=Path);a.add_argument("jar",type=Path);a.add_argument("sha256")
    p=a.parse_args();main(p.root.resolve(),p.jar.resolve(),p.sha256)
