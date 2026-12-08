"""Recalculate depth from primary BAM records and support counts from the upstream read-pair logs."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv
import json
import os
import re
import statistics
import subprocess as sp
import sys
from original_setup import SAMPLES,save,source

def bam_stats(bam):
    awk='BEGIN{FS="\\t"}{n++;q+=($10=="*"?0:length($10));if($3=="20")a++;else if($3!="*")other++}END{print n,q,a,other+0}'
    with sp.Popen(["samtools","view","-F","2304",bam],stdout=sp.PIPE) as p:
        n,q,c,other=map(int,sp.check_output(["awk",awk],stdin=p.stdout).split());assert p.wait()==0 and other==0
    return n,q//n,c*(q//n)/63025520
def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def validate(r,s):
    n,length,depth=bam_stats(r/"human"/source(s).split("/")[-1])
    result=Counter(primary_records=n)
    for family in ["human","sensitive"]+(["mapq100"] if s=="HG00096" else []):
        d=r/"direct"/(family+"_"+s);profile=json.loads((d/"sample.str_profile.json").read_text())
        assert length==profile["ReadLength"] and abs(profile["Depth"]-depth)<1e-10
        result["length_depth_comparisons"]+=2
        lo,hi=(3,3) if family=="mapq100" else (2,20)
        data={k:v for k,v in profile.items() if isinstance(v,dict)}
        loci=rows(d/"sample.locus.tsv");motifs=rows(d/"sample.motif.tsv")
        pairs=Counter();anchors=Counter();observed=Counter()
        for x in rows(d/"sample.reads.tsv"):
            motif=x["motif"]
            if "_" in motif:result["mixed_motif_pairs_logged_and_excluded"]+=1;continue
            if not lo<=len(motif)<=hi:continue
            if x["pair_type"]=="irr_pair":pairs[motif]+=1
            else:
                assert x["pair_type"]=="anchored_irr"
                anchors[motif]+=1
                coord=x["read_pos"] if x["read_type"]=="anchor" else x["mate_pos"]
                ref,begin,end=re.match(r"(.+):(\d+)-(\d+)$",coord).groups()
                match=[(y["start"],y["end"]) for y in loci if y["motif"]==motif and y["contig"]==ref and int(y["start"])<=int(begin) and int(y["end"])>=int(end)]
                assert len(match)==1,(s,family,motif,coord,match)
                observed[motif,*match[0]]+=1
        assert set(pairs)|set(anchors)==set(data)
        for motif,v in data.items():
            assert pairs[motif]==v["IrrPairCount"] and anchors[motif]==v["AnchoredIrrCount"]
            result["motif_support_comparisons"]+=2
        for x in loci:
            k=x["motif"];c=int(x["num_anc_irrs"]);assert c==observed[k,x["start"],x["end"]]
            assert abs(float(x["norm_num_anc_irrs"])-c*30/depth)<=.005000001
            assert int(x["het_str_size"])==int((length+c*length/(depth/2))/len(k))
            result["locus_count_normalization_length_comparisons"]+=3
        for x in motifs:
            c=pairs[x["motif"]]
            assert int(x["num_paired_irrs"])==c and abs(float(x["norm_num_paired_irrs"])-c*30/depth)<=.005000001
            result["motif_count_normalization_comparisons"]+=2
        result["profiles"]+=1
    return result
def main(r):
    with ThreadPoolExecutor(3) as pool:data=list(pool.map(lambda s:validate(r,s),SAMPLES))
    total=sum(data,Counter())
    save(r/"ORIGINAL-COUNTS.json",dict(status="PASS",people=len(data),**total,observations="Primary BAM record lengths and chr20 record totals were counted with samtools and awk. Individual read-pair logs were recounted locally. Each anchor was assigned by its coordinate to exactly one original motif-specific region. Counts, two-decimal 30x normalization and truncated heterozygous length-in-units estimates were checked independently."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
