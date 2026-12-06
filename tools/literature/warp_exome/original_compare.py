"""Compare whole WARP task outputs on human data and retain aggregate-only qualification evidence."""
import argparse
import bisect
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def read(path):
    return json.loads(path.read_text())


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def full_vcf(path):
    """Force independent indexed parsing of all chr20 records and compare exact scientific columns."""
    allrows = subprocess.check_output(["bcftools", "view", "-H", str(path)])
    indexed = subprocess.check_output(["bcftools", "view", "-H", "-r", "chr20", str(path)])
    assert indexed == allrows and allrows
    return allrows


def intervals(path, bed):
    rows = []
    with path.open() as f:
        for line in f:
            if line.startswith(("@","#")): continue
            a = line.split()
            if a[0]=="chr20": rows.append((int(a[1])+(1 if bed else 0),int(a[2])))
    rows.sort()
    merged = []
    for a,b in rows:
        if merged and a<=merged[-1][1]+1: merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else: merged.append((a,b))
    return merged


def contains(ranges, pos, end):
    i=bisect.bisect_right(ranges,(pos,10**12))-1
    return i>=0 and pos>=ranges[i][0] and end<=ranges[i][1]


def genotypes(raw, targets, confident):
    calls = {}
    for line in raw.decode().splitlines():
        chrom, p, _, ref, alt, _, filt, _, fmt, data = line.split("\t")
        pos=int(p); end=pos+len(ref)-1
        if chrom!="chr20" or filt not in (".","PASS") or not contains(targets,pos,end) or not contains(confident,pos,end): continue
        alts=[ref]+alt.split(",")
        gt=data.split(":")[fmt.split(":").index("GT")].replace("|","/").split("/")
        if any(x=="." for x in gt):continue
        alleles=sorted(alts[int(x)] for x in gt)
        if any(x in (".","*","<NON_REF>") for x in alleles) or all(x==ref for x in alleles):continue
        key=(pos,ref)
        if key in calls:raise ValueError("Unresolved multiple unphased genotype records at one coordinate and reference")
        calls[key]=alleles
    return calls


def benchmark(root, path):
    public=root/"refs/public"
    truth=subprocess.check_output(["bcftools","view","-H","-r","chr20:1-2000000",str(public/"HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz")])
    reg=intervals(root/"work/benchmark/chr20-first2Mb-exome.interval_list",False)
    conf=intervals(public/"HG001_GRCh38_1_22_v4.2.1_benchmark.bed",True)
    obs=genotypes(full_vcf(path),reg,conf)
    expected=genotypes(truth,reg,conf)
    common=set(obs)&set(expected)
    return dict(truth_nonreference_genotypes=len(expected),observed_nonreference_genotypes=len(obs),
                common_position_reference=len(common),same_unphased_genotype=sum(obs[k]==expected[k] for k in common),
                discordant_unphased_genotype=sum(obs[k]!=expected[k] for k in common),truth_only=len(expected.keys()-obs.keys()),
                observed_only=len(obs.keys()-expected.keys()),target_intervals_after_merging=len(reg),
                scope="PASS or unfiltered diploid nonreference calls fully inside a Broad target and the GIAB high-confidence BED. Exact coordinate, REF and unordered allele genotypes. Complex-allele representation can differ.")


def peaks(sc):
    return {Path(p).name:Path(p) for p in sc}


def shard_content(path):
    rows=path.read_text().splitlines()
    return [r for r in rows if not r.startswith("@PG")]


def measure(root, version, key, label="pack"):
    work=root/"work"; direct=work/("direct-"+version)/("c-"+key); pm=work/(label+"-"+version+"-"+key)
    dm=read(direct/"metadata.json"); m=read(pm/"cromwell-metadata.json"); status=read(pm/"analysis-status.json")
    assert m["status"]==dm["status"] and dm["status"]=="Succeeded" and status["exit_code"]==0
    d=dm["outputs"]; p=read(pm/"outputs.json")
    names=sorted(d)
    assert names==sorted(p)
    def dp(k): return Path(d[k])
    def pp(k): return pm/p[k]
    tasks=lambda md: sorted((k,n.get("shardIndex"),n["executionStatus"],n["returnCode"]) for k,val in md["calls"].items() for n in val)
    assert tasks(dm)==tasks(m)
    assert all(x[2:] in [("Done",0)] for x in tasks(m))
    facts=dict(release=version,entry=key,direct_status=dm["status"],packaged_status=m["status"],
               task_trace=[dict(task=x[0],shard=x[1],status=x[2],exit=x[3]) for x in tasks(m)])
    if key=="scatter":
        a=peaks(d["WarpTask.out"]); b=peaks([pm/x for x in p["WarpTask.out"]])
        c=peaks((work/("native-final-scatter/out" if label=="contract" else "native-scatter/out")).glob("*/*scattered.interval_list"))
        assert a.keys()==b.keys()==c.keys() and len(a)==50==d["WarpTask.interval_count"]==p["WarpTask.interval_count"]
        nr=nb=0
        for n in a:
            source=shard_content(a[n]);assert source==shard_content(b[n])==shard_content(c[n])
            raw=[x.split("\t") for x in source if not x.startswith("@")];nr+=len(raw);nb+=sum(int(x[2])-int(x[1])+1 for x in raw)
        facts.update(shards=len(a),all_shard_records_and_dictionaries_equal=True,intervals=nr,interval_bases=nb)
    elif key=="contamination-resources":
        ns={}
        for n in names:
            f=dp(n); raw=f.read_bytes(); native_dir=work/("native-final-subset" if label=="contract" else "native-subset");assert raw == pp(n).read_bytes()==(native_dir/f.name).read_bytes()
            ns[n]=len(raw.splitlines())
        raw=next(direct.rglob("execution/target_overlap_counts.txt")).read_bytes()
        assert raw==(native_dir/"target_overlap_counts.txt").read_bytes()
        facts.update(complete_retained_row_counts=ns,total_queried_sites=len(raw.splitlines()),all_source_and_native_bytes_equal=True)
    elif key=="check-contamination-all":
        x="WarpTask.selfSM"; r=list(csv.DictReader(dp(x).open(),delimiter="\t")); q=list(csv.DictReader(pp(x).open(),delimiter="\t"))
        assert len(r)==len(q)==1
        # Rounded original VerifyBamID may choose a different numerical optimum; retain actual deviations.
        for k in ["FREEMIX","FREELK0","FREELK1"]:assert k in r[0] and k in q[0]
        assert r[0].keys()==q[0].keys()
        assert float(r[0]["FREELK0"]) or float(r[0]["FREELK1"])
        xv="WarpTask.contamination"; orig=float(d[xv]); pkg=float(p[xv]);assert orig==float(r[0]["FREEMIX"])/.75 and pkg==float(q[0]["FREEMIX"])/.75
        ctl=work/("native-contamination-"+version); native=float((ctl/"contamination.txt").read_text());assert orig==native
        changes=[col for col in r[0] if r[0][col]!=q[0][col]]
        if changes or dp(x).read_bytes()!=pp(x).read_bytes() or orig!=pkg:
            raise ValueError("Direct and packaged original VerifyBamID differ for "+version+" in columns "+str(changes))
        facts.update(direct_and_packaged_selfsm_bytes_identical=dp(x).read_bytes()==pp(x).read_bytes(),selfsm_columns=len(r[0]),
                     differing_selfsm_columns=changes,
                     adjusted_direct_vs_packaged_absolute_difference=abs(orig-pkg),adjusted_direct_vs_native_absolute_difference=abs(orig-native),
                     nonzero_likelihoods=True)
    elif key in ("haplotype-caller","bam-to-gvcf","merge-vcfs"):
        pre="VariantCalling." if key=="bam-to-gvcf" else "WarpTask."
        a,b=dp(pre+"output_vcf"),pp(pre+"output_vcf")
        raw=full_vcf(a); other=full_vcf(b);assert raw==other
        facts.update(vcf_records=len(raw.splitlines()),all_indexed_vcf_records_equal=True,
                     empty_bamout_placeholder=(dp("WarpTask.bamout").stat().st_size==pp("WarpTask.bamout").stat().st_size==0) if key=="haplotype-caller" else None)
        if key!="merge-vcfs":facts["giab"]=benchmark(root,a);assert facts["giab"]["same_unphased_genotype"]>0
        if key=="bam-to-gvcf":
            metrics={}
            for n in [pre+"vcf_detail_metrics",pre+"vcf_summary_metrics"]:
                lines=lambda p:[ln for ln in p.read_text().splitlines() if ln and not ln.startswith("#")]
                assert lines(dp(n))==lines(pp(n))
                metrics[n]=len(lines(dp(n)))
            facts["matching_picard_metric_table_lines"]=metrics
    return facts


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--jar",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--entries",default="scatter,contamination-resources,haplotype-caller,check-contamination-all,bam-to-gvcf,merge-vcfs")
    ap.add_argument("--packaged-label",default="pack");ap.add_argument("--version",choices=["3.0.0","3.0.4"],action="append")
    a=ap.parse_args()
    cases=[measure(a.root,v,k,a.packaged_label) for v in (a.version or ["3.0.0","3.0.4"]) for k in a.entries.split(",")]
    a.out.write_text(json.dumps(dict(status="PASS",jar_sha256=digest(a.jar),controls=cases),indent=2)+"\n")


if __name__=="__main__":main()
