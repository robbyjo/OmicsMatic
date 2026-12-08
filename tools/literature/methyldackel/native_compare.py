"""Check the packaged native count operations against MethylDackel 0.5.2 and BEDTools on two human datasets."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def calls(path):
    with path.open() as f:
        return [line.rstrip().split("\t") for line in f if line.strip() and not line.startswith("track ")]


def write(path,rows):
    with path.open("w") as f:
        for row in rows:
            f.write("\t".join(map(str,row))+"\n")


def original(root,bin):
    for chrom in ["chr1","chr21"]:
        inputs=root/"inputs"/chrom
        measured=[row for context in ["CpG","CHG","CHH"] for row in calls(inputs/("calls_"+context+".bedGraph"))]
        measured.sort(key=lambda row:(row[0],int(row[1]),int(row[2])))
        parsed=collections.defaultdict(list)
        for row in measured:
            parsed[row[0]].append(int(row[1]))
        mixed=inputs/"calls_mixed.bedGraph"
        write(mixed,measured)
        merged=inputs/"observed-mixed.bedGraph"
        subprocess.run([bin,"mergeContext","-o",str(merged),str(inputs/(chrom+".fa")),str(mixed)],check=True)
        intervals=[]
        for contig,positions in parsed.items():
            a,b=positions[0],positions[-1]
            intervals+=[[contig,a,b+1,contig+"_whole"]]
            for i in range(9):
                pos=positions[(len(positions)-1)*i//8]
                intervals.append([contig,max(0,pos-60),pos+61,contig+"_window_"+str(i)])
            intervals.extend([[contig,a,a+1,contig+"_base"],[contig,a+1,a+2,contig+"_next_base"]])
        intervals.append(["unobserved_region",0,100,"empty"])
        write(inputs/"intervals.bed",intervals)
        for kind,source in [("single",mixed),("merged",merged)]:
            sorted_calls=sorted(calls(source),key=lambda row:(row[0],int(row[1]),int(row[2])))
            clean=inputs/("eligible-"+kind+".bed")
            write(clean,sorted_calls)
            pairs=inputs/("bedtools-"+kind+".tsv")
            with pairs.open("wb") as out:
                subprocess.run(["bedtools","intersect","-a",str(inputs/"intervals.bed"),"-b",str(clean),"-wa","-wb"],stdout=out,check=True)
    sample=root/"inputs"/"chr1";source=sample/"calls_CpG.bedGraph"
    invalid=root/"unknown-contig-control.bedGraph";partial=root/"unknown-contig-original.bedGraph"
    write(invalid,[calls(source)[0],["absent-contig",10,11,50,1,1]])
    bad=subprocess.run([bin,"mergeContext","-o",str(partial),str(sample/"chr1.fa"),str(invalid)],text=True,capture_output=True)
    assert bad.returncode==0 and "unknown chromosome" in bad.stderr and len(calls(partial))==1
    return {"source":subprocess.check_output([bin,"--version"],text=True,stderr=subprocess.STDOUT).strip(),
            "bedtools":subprocess.check_output(["bedtools","--version"],text=True).strip(),
            "standalone_merge_source_release":"8d1a77e2200807e4f8306fd89f70b2367d5789f1",
            "standalone_merge_source_sha256":"70dd9fe6d6dd6ce6c05f1e5aafc88c4dfc0da76fc78c1eaf382fa8c29ab5a460",
            "unknown_chromosome_control":{"upstream_exit_code":bad.returncode,"partial_rows":len(calls(partial)),
                 "diagnostic_present":True,"partial_file_sha256":sha(partial)}}


def aggregate(path,regions,min_depth):
    counts={r[3]:[0,0,0,0,[],[]] for r in regions}
    with path.open() as f:
        for line in f:
            r=line.rstrip().split("\t")
            state=counts[r[3]];state[0]+=1
            reported,m,u=map(int,r[-3:])
            if m+u>=min_depth:
                state[1]+=1;state[2]+=m;state[3]+=u;state[4].append(m/(m+u));state[5].append(reported)
    result={}
    for name,(over,n,m,u,signals,pcts) in counts.items():
        result[name]=[over,n,m,u,m+u,m/(m+u) if n else None,sum(signals)/n if n else None,sum(pcts)/n if n else None]
    return result


def verify(root,jar,outname):
    out=root/outname;out.mkdir()
    merges={};regional={};diagnostics={}
    def launch(op,label,flags,code=0):
        dest=out/label
        p=subprocess.run(["java","-jar",str(jar),"methyldackel",op,"--out",str(dest),*map(str,flags)],capture_output=True,text=True)
        assert p.returncode==code,(label,p.stdout,p.stderr)
        assert json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==code
        return dest
    for chrom in ["chr1","chr21"]:
        inputs=root/"inputs"/chrom;ref=inputs/(chrom+".fa")
        for context in ["CpG","CHG","CHH","mixed"]:
            source=inputs/("calls_"+context+".bedGraph");ideal=inputs/("observed-"+context+".bedGraph")
            dest=launch("merge-context",chrom+"-"+context,["--calls",source,"--reference",ref]);data=dest/"merged.bedGraph"
            assert ideal.read_bytes()==data.read_bytes(),(chrom,context)
            a=calls(source);b=calls(data)
            def counts_sum(x):
                return [sum(int(r[i]) for r in x) for i in (4,5)]
            assert counts_sum(a)==counts_sum(b)
            merges[chrom+"-"+context]=dict(input_rows=len(a),output_rows=len(b),identical_bytes=data.stat().st_size,
                   methylated_and_unmethylated=counts_sum(b),sha256=sha(data),source_sha256=sha(source),reference_sha256=sha(ref),
                   source_order_warning=(dest/"WARNINGS.md").exists())
        bed=inputs/"intervals.bed";intervals=calls(bed)
        for kind,inputfile in [("single",inputs/"calls_mixed.bedGraph"),("merged",inputs/"observed-mixed.bedGraph")]:
            for depth in (1,3,31):
                label=chrom+"-"+kind+"-d"+str(depth)
                dest=launch("regions",label,["--calls",inputfile,"--regions",bed,"--min-depth",depth])
                expected=aggregate(inputs/("bedtools-"+kind+".tsv"),intervals,depth)
                with (dest/"regions.tsv").open() as f:
                    rows=list(csv.DictReader(f,delimiter="\t"))
                assert len(rows)==len(intervals)
                maximum=0;n_finite=0;unequal_means=0
                for r,by in zip(rows,intervals,strict=True):
                    assert [r[k] for k in ("chrom","start","end","region")]==by
                    e=expected[by[3]]
                    assert [int(r[k]) for k in ("overlapping_calls","eligible_calls","methylated","unmethylated","depth")]==e[:5]
                    for k,v in zip(("pooled_fraction","mean_site_fraction","mean_reported_percent"),e[5:],strict=True):
                        if v is None: assert r[k]=="NA"
                        else:maximum=max(maximum,abs(float(r[k])-v));n_finite+=1
                    unequal_means+=e[5] is not None and abs(e[5]-e[6])>1e-10
                assert maximum<1e-12,(label,maximum)
                regional[label]=dict(bed_intervals=len(rows),finite_rates=n_finite,empty_regions=sum(r["depth"]=="0" for r in rows),
                    regions_with_different_pooled_and_site_means=unequal_means,max_absolute_difference=maximum,
                    source_overlaps=sum(e[0] for e in expected.values()),region_results_sha256=sha(dest/"regions.tsv"))
    chrom="chr1";inputs=root/"inputs"/chrom
    ref=inputs/"chr1.fa";real=calls(inputs/"calls_CpG.bedGraph")
    bad=root/"bad-contig.bedGraph";write(bad,[real[0],["absent-contig","10","11","50","1","1"]])
    invalid=launch("merge-context","bad-contig",["--calls",bad,"--reference",ref],2)
    assert not (invalid/"merged.bedGraph").exists() and "Unknown FASTA contig" in (invalid/"WARNINGS.md").read_text()
    missing=launch("merge-context","missing-reference",["--calls",inputs/"calls_CpG.bedGraph","--reference",root/"unavailable.fa"],3)
    assert not (missing/"merged.bedGraph").exists() and "Restore" in (missing/"WARNINGS.md").read_text()
    badsort=root/"reversed.bedGraph";write(badsort,list(reversed(real[:3])))
    r=launch("merge-context","order",["--calls",badsort,"--reference",ref],2)
    assert not (r/"merged.bedGraph").exists() and "order" in (r/"WARNINGS.md").read_text()
    diagnostics.update(unavailable_reference=3,unknown_contig=2,unsorted_single_base_calls=2,no_partial_results=True)
    return dict(status="PASS",jar_sha256=sha(jar),merge_profiles=merges,regional_profiles=regional,diagnostics=diagnostics)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["original","verify"]);p.add_argument("root",type=Path)
    p.add_argument("--bin",type=Path);p.add_argument("--jar",type=Path);p.add_argument("--out",default="qualified")
    a=p.parse_args()
    if a.stage=="original": result=original(a.root,a.bin)
    else: result=verify(a.root,a.jar,a.out)
    name="NATIVE-SOURCES.json" if a.stage=="original" else "NATIVE-COMPARISON.json"
    (a.root/name).write_text(json.dumps(result,indent=2)+"\n")
