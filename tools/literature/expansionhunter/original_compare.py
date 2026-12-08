"""Compare the actual original v5 genotype outputs, raw VCF fields and graph-aligned BAM records."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess as sp
from original_setup import CALLER, sha, save

def profiles(root):
    ex=root/"example/input";h=root/"human";ref=root/"references/genome.fa"
    return {
        "release-example":(ex/"variants.bam",ex/"reference.fa",ex/"variants.json",{}),
        "HG002-seeking":(h/"HG002.bam",ref,h/"catalog.json",{"sex":"male"}),
        "HG002-streaming":(h/"HG002.bam",ref,h/"catalog.json",{"sex":"male","analysis-mode":"streaming","threads":"2"}),
        "HG002-cram":(h/"HG002.cram",ref,h/"catalog.json",{"sex":"male"}),
        "HG002-path":(h/"HG002.bam",ref,h/"catalog.json",{"sex":"male","aligner":"path-aligner","region-extension-length":"750"}),
        "HG002-sex-default-control":(h/"HG002.bam",ref,h/"catalog.json",{}),
        "empty-alignment-control":(h/"empty.bam",ref,h/"catalog.json",{"sex":"male"}),
    }

def upstream(root,name,inputs):
    reads,ref,cat,opts=inputs
    out=root/"direct"/name;out.mkdir(parents=True,exist_ok=True)
    args=[CALLER,"--reads",reads,"--reference",ref,"--variant-catalog",cat,"--output-prefix",out/"genotypes"]
    for k,v in opts.items():args+=["--"+k,v]
    with (out/"caller.log").open("wb") as log:
        sp.run(args,stdout=log,stderr=sp.STDOUT,check=True)
    return out

def variants(data):
    return {vid:v for l in data["LocusResults"].values() for vid,v in l.get("Variants",{}).items()}

def vcf_records(p):
    text=p.read_text().splitlines()
    headers=[l for l in text if l.startswith("#")]
    variants=[l for l in text if not l.startswith("#")]
    assert all(len(l.split("\t"))==10 for l in variants)
    return headers,variants

def bam(p):
    sp.run(["samtools","quickcheck",p],check=True)
    records=Counter(sp.check_output(["samtools","view","--no-PG",p]).splitlines())
    header=sp.check_output(["samtools","view","-H","--no-PG",p]).splitlines()
    return header,records

def compare(src,dst):
    js=json.loads((src/"genotypes.json").read_text());assert js==json.loads((dst/"genotypes.json").read_text())
    vh,v=vcf_records(src/"genotypes.vcf");hh,vv=vcf_records(dst/"genotypes.vcf")
    assert vh==hh and v==vv
    ah,a=bam(src/"genotypes_realigned.bam");bh,b=bam(dst/"genotypes_realigned.bam");assert ah==bh and a==b
    gen=[x.get("Genotype") for x in variants(js).values()]
    return dict(loci=len(js["LocusResults"]),variants=len(v),called=sum(x is not None for x in gen),no_call=gen.count(None),
                vcf_filters=dict(Counter(l.split("\t")[6] for l in v)),vcf_all_headers_fields_order_identical=True,
                original_json_identical=True,graph_bam_header_identical=True,graph_bam_sam_records=sum(a.values()),
                graph_bam_all_fields_and_multiplicities_identical=True)

def truth_report(root):
    direct=root/"direct"
    human=json.loads((direct/"HG002-seeking/genotypes.json").read_text());v=variants(human)
    truth=json.loads((root/"human/truth-small.json").read_text())
    snv_counts=Counter()
    for k,x in truth.items():
        expected=x["genotype"].replace("|","/").split("/")
        observed=v[k].get("Genotype")
        cls="no_call" if observed is None else "matched" if sorted(observed.replace("|","/").split("/"))==sorted(expected) else "discordant"
        snv_counts[cls]+=1
    original=json.loads((root/"example/output/repeats.json").read_text())
    demo=json.loads((direct/"release-example/genotypes.json").read_text())
    shipped=variants(original);demo_v=variants(demo)
    assert set(shipped)==set(demo_v)
    for vid in shipped:
        assert shipped[vid]["Genotype"]==demo_v[vid]["Genotype"]
    multi={}
    for k in ["HG002-streaming","HG002-cram","HG002-path","HG002-sex-default-control"]:
        others=variants(json.loads((direct/k/"genotypes.json").read_text()))
        multi[k]=dict(genotypes_matched=sum(x.get("Genotype")==others[id].get("Genotype") for id,x in v.items()),variants=len(v))
    return dict(giab_small_variant_v421_counts=dict(snv_counts),assembly_tier1_repeat_concordance=repeat_truth(root,v),panel_records=len(v),official_example_deposited_genotype_matches=len(shipped),
                official_example_shipped_coverage_and_evidence_revisited=True,official_example_variant_fields_completely_equal=shipped==demo_v,
                assay_mode_sensitivities=multi)

def repeat_truth(root, observed):
    """Rebuild two haplotypes from phased GIABTR v1.0.1 records within each callable single-repeat region."""
    h=root/"human";tier=[l.split("\t") for l in (h/"truth-tier1.bed.rows").read_text().splitlines() if l]
    variants=[l.split("\t") for l in (h/"truth-repeat.vcf.rows").read_text().splitlines() if l]
    results=[];excluded=[]
    for locus in json.loads((h/"catalog.json").read_text()):
        if locus["VariantType"]=="SmallVariant":continue
        id=locus["LocusId"];region=locus["ReferenceRegion"]
        if not isinstance(region,str):
            excluded.append({"locus":id,"reason":"Compound repeat graph; its full span lacks a single Tier 1 interval."});continue
        chrom,start,end=re.split("[:-]",region);start=int(start)-20;end=int(end)+20
        if not any(l[0]==chrom and int(l[1])<=start and int(l[2])>=end for l in tier):
            excluded.append({"locus":id,"reason":"The repeat and 20-bp flanks lack complete Tier 1 coverage."});continue
        bases="".join(sp.check_output(["samtools","faidx",root/"references/genome.fa",f"{chrom}:{start+1}-{end}"],text=True).splitlines()[1:]).upper()
        motif=observed[id]["RepeatUnit"];copies=[]
        for phase in [0,1]:
            edits=[]
            for f in variants:
                pos=int(f[1])-1
                if f[0]!=chrom or pos<start or pos+len(f[3])>end:continue
                gt=dict(zip(f[8].split(":"),f[9].split(":")))
                assert gt["FT"]=="PASS" and "|" in gt["GT"]
                index=int(gt["GT"].split("|")[phase])
                if index:edits.append((pos-start,f[3],f[4].split(",")[index-1]))
            hap=bases
            for offset,ref,alt in sorted(edits,reverse=True):
                assert hap[offset:offset+len(ref)]==ref
                hap=hap[:offset]+alt+hap[offset+len(ref):]
            copies.append(max(len(s) for s in re.findall("(?:"+motif+")+",hap))//len(motif))
        call=sorted(map(int,observed[id]["Genotype"].split("/")))
        results.append(dict(locus=id,concordant=sorted(copies)==call,alleles_compared=2))
    assert results and all(x["concordant"] for x in results)
    return dict(loci=results,excluded=excluded,method="Complete Tier 1 single-repeat intervals with 20 bp flanks. Apply phased PASS HG002 v1.0.1 edits on each GRCh38 haplotype, then count the longest contiguous run of the catalog motif independent of the original caller.")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);ap.add_argument("--jar",type=Path);args=ap.parse_args()
    r=args.root.resolve();os.umask(0o077)
    rows={}
    for n,profile in profiles(r).items():
        if args.jar is None:
            upstream(r,n,profile);continue
        reads,ref,cat,opts=profile;out=r/"packaged"/n;out.parent.mkdir(exist_ok=True)
        cmd=["java","-jar",args.jar,"expansionhunter","original-genotype","--reads",reads,"--reference",ref,"--catalog",cat,"--out",out]
        for k,v in opts.items():cmd+=["--"+k,v]
        with (r/"packaged"/(n+".log")).open("wb") as log:
            sp.run(cmd,stdout=log,stderr=sp.STDOUT,check=True)
        rows[n]=compare(r/"direct"/n,out/"original")
        directlog=(r/"direct"/n/"caller.log").read_text();local=(out/"caller.log").read_text()
        markers={"missing_mates":"Could not recover the mate of ","unpaired_reads":"because it is unpaired]","clipped_alignment":"[Cannot summarize ","htslib":"[W::"}
        counts={k:sum(m in line for line in directlog.splitlines()) for k,m in markers.items()}
        assert counts=={k:sum(m in line for line in local.splitlines()) for k,m in markers.items()}
        if any(counts.values()):
            message=f"{counts['missing_mates']} missing-mate, {counts['unpaired_reads']} unpaired-read, {counts['clipped_alignment']} unsummarized STR alignment and {counts['htslib']} HTSlib warnings"
            assert message in (out/"WARNINGS.md").read_text() and message in (r/"packaged"/(n+".log")).read_text()
        rows[n]["source_warnings"]=counts
        assert len((out/"summary.tsv").read_text().splitlines())==rows[n]["variants"]+1
        rows[n]["packaged_status"]=json.loads((out/"analysis-status.json").read_text())["status"]
    if args.jar is not None:
        save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=sha(args.jar),profiles=rows,
             independent_checks=truth_report(r),scope="Shipped release synthetic SNV/repeat positive, one independently measured HG002 human 2x250 assay and deliberate sex, aligner and zero-depth controls. Regional tests do not estimate clinical performance."))
if __name__=="__main__":main()
