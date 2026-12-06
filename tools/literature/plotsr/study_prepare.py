"""Build the complete natural chromosomes used for comparing published plotsr panels."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys

import openpyxl

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from validate_syri import direct


def fasta(source, dest, locus, rename, expected):
    opener=gzip.open if source.suffix==".gz" else open
    data=[]
    hits=0
    with opener(source,"rb") as stream:
        selected=False
        for line in stream:
            if line.startswith(b">"):
                head=line.strip().decode().split()[0].lstrip(">")
                selected=locus in head.split("|")
                hits+=int(selected)
            elif selected:
                data.append(line.strip())
    seq=b"".join(data).upper()
    if hits!=1 or len(seq)!=expected:
        raise ValueError("Reference identity or length mismatch: "+locus)
    dest.write_bytes((">"+rename+"\n").encode()+b"\n".join(seq[i:i+80] for i in range(0,len(seq),80))+b"\n")


def bat_workbook(path, out):
    w=openpyxl.load_workbook(path,read_only=True,data_only=True)
    expected={}
    for i,r in enumerate(w["SyRI Summary Autosomes"].values):
        if i>=2 and r and r[0] and isinstance(r[2],(int,float)):
            key=(r[0],r[1])
            assert key not in expected
            expected[key]=(int(r[2]),int(r[3]))
    counts=Counter()
    sizes=Counter()
    coordinate_sizes=Counter()
    span_mismatches=0
    subgroup=Counter()
    chromosome=Counter()
    for i,r in enumerate(w["SyRI Events Relative to mMyoMyo"].values):
        if i==0 or not r or not r[0]:
            continue
        assert r[0]=="mMyoMyo"
        a,b,c,d=map(int,(r[3],r[4],r[7],r[8]))
        l1,l2=abs(b-a),abs(d-c)
        tabulated=(abs(int(r[5])),abs(int(r[10])))
        span_mismatches+=int((l1,l2)!=tabulated)
        key=(r[1],r[9])
        counts[key]+=1
        sizes[key]+=max(tabulated)>10000
        coordinate_sizes[key]+=max(l1,l2)>10000
        chromosome[r[2]]+=1
        if r[2]==r[6]=="SUPER__22" and r[1]=="mMyoAui":
            subgroup[r[9]]+=1
    assert len(expected)==45 and sum(counts.values())==64852
    assert expected=={k:(counts[k],sizes[k]) for k in counts}
    result={"source":"SupplementaryDataTable_3-StructuralVariation.xlsx",
            "source_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"outgroup":"mMyoMyo",
            "nearctic_queries":len({k[0] for k in counts}),"reference_scaffold_labels":len(chromosome),
            "event_rows":sum(counts.values()),"species_type_strata":len(counts),
            "all_autosomal_count_strata_exact":True,"all_larger_than_10kb_strata_exact":True,
            "size_rule":"Maximum absolute released Reference_size or Query_Size strictly greater than 10000 bp.",
            "endpoint_spans_different_from_reported_size_rows":span_mismatches,
            "coordinate_derived_10kb_strata_exact":sum(coordinate_sizes[k]==b for k,(a,b) in expected.items()),
            "coordinate_derived_strata_discrepancies":[{"query":k[0],"type":k[1],"published":b,"from_coordinates":coordinate_sizes[k]}
                                                     for k,(a,b) in sorted(expected.items()) if coordinate_sizes[k]!=b],
            "event_classes":dict(sorted(sum((Counter({k[1]:n}) for k,n in counts.items()),Counter()).items())),
            "same_scaffold_outgroup_and_mMyoAui_events":dict(sorted(subgroup.items())),
            "scope":"The released event table covers the outgroup comparisons. The paper's Figure 1e draws adjacent Nearctic comparisons. The separate chromosome-X summary has no corresponding event-detail sheet."}
    out.write_text(json.dumps(result,indent=2)+"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references",type=Path,required=True);p.add_argument("--syri-runtime",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--threads",type=int,default=8)
    a=p.parse_args();o=a.out.resolve();o.mkdir()
    # Chr19 is an independent complete-chromosome control from the earlier SyRI qualification.
    for side in ("ref","query"):
        with gzip.open(a.references/("grape-"+side+".fa.gz"),"rb") as src,(o/("grape-"+side+".fa")).open("xb") as dest:
            shutil.copyfileobj(src,dest)
    for hap,side,size in ((1,"ref",26563097),(2,"query",26238467)):
        fasta(a.references/("WGT2T_hap%d.fa.gz"%hap),o/("grape1-"+side+".fa"),"WGT2T_hap%d_chr01"%hap,"chr01",size)
    for side,file,accession,length in (("ref","CM150199.1.ncbi.fa","CM150199.1",17873087),
                                         ("query","CM150153.1.fa","CM150153.1",18281028)):
        fasta(a.references/file,o/("bat-nearctic-"+side+".fa"),accession,"V25",length)
    for label in ("grape","grape1","bat-nearctic"):
        direct(label,o,a.syri_runtime.resolve(),a.threads)
    bat_workbook(a.references/"SupplementaryDataTable_3-StructuralVariation.xlsx",o/"bat-workbook.json")


if __name__=="__main__":
    main()
