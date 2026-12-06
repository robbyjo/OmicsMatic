"""Compare aggregate read evidence with two authors' complete available SNV tables."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import re
import subprocess

from openpyxl import load_workbook


def original(study, source):
    counts = {}
    w=load_workbook(source / ("P025-table6.xlsx" if study=="P025" else "P045-table.xlsx"),
                    read_only=True,data_only=True)
    rows=list(w.worksheets[1 if study=="P025" else 6].values)
    if study=="P025":
        for row in rows:
            if not isinstance(row[2],(int,float)):
                continue
            chrom=str(int(row[1])) if isinstance(row[1],(int,float)) else str(row[1])
            for sample,column in [("RNI013",6),("ZKU002",8)]:
                counts[sample,chrom,int(row[2])]={row[4]:int(row[column]),row[5]:int(row[column+1])}
    else:
        names=[re.search(r"\((flo\d+)\)",name).group(1) for name in rows[0][6:]]
        for row in rows[1:]:
            if not re.fullmatch(r"\d+",str(row[3])):
                continue
            for sample,display in zip(names,row[6:]):
                key=sample,str(row[2]),int(row[3])
                if display=="..":
                    counts[key]=None
                    continue
                entries=re.findall(r"([ACGT])\s*\((\d+)\)",display)
                assert entries and len(entries)==len(dict(entries))
                counts[key]={k:int(v) for k,v in entries}
    w.close()
    assert len(counts)==(86 if study=="P025" else 84)
    return counts


def alignments(path,positions,counts,minlen,mq,bq):
    reference_pos={}
    for chrom,pos in positions:
        reference_pos.setdefault(chrom,set()).add(pos)
    positions={c:sorted(s) for c,s in reference_pos.items()}
    with subprocess.Popen(["samtools","view",str(path)],text=True,stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            f=line.rstrip().split("\t")
            if int(f[1]) & 3844 or int(f[4])<mq or len(f[9])<minlen or f[2] not in positions or f[10]=="*":
                continue
            pos,query=int(f[3]),0
            sites=positions[f[2]]
            idx=bisect_left(sites,pos)
            for length,op in re.findall(r"(\d+)([MIDNSHP=X])",f[5]):
                if idx>=len(sites): break
                n=int(length)
                if op in "M=X":
                    while idx<len(sites) and sites[idx]<pos+n:
                        off=query+sites[idx]-pos
                        base=f[9][off].upper()
                        if base in "ACGT" and ord(f[10][off])-33>=bq:
                            counts[f[2],sites[idx]][base]+=1
                        idx+=1
                if op in "MDN=X":
                    pos+=n
                    while idx<len(sites) and sites[idx]<pos: idx+=1
                if op in "MIS=X": query+=n
        assert proc.wait()==0


def compare(study,source,selected):
    expected=original(study,source)
    groups=defaultdict(list)
    with (source/(study+"-runs.tsv")).open() as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            sample=row["sample_alias"].split(".")[0]
            if not any(s==sample for s,c,p in expected): continue
            base=selected/row["run_accession"]
            if (base/"ranges.json").is_file():
                groups[sample].append(base/"selected.bam")
    assert sorted(map(len,groups.values()))==([4,5] if study=="P025" else [1]*6)
    stats=Counter()
    for sample,files in groups.items():
        sites={(c,p) for s,c,p in expected if s==sample}
        obs=defaultdict(Counter)
        for file in files:
            alignments(file,sites,obs,35 if study=="P025" else 0,25,30)
        for chrom,pos in sorted(sites):
            exp=expected[sample,chrom,pos]
            stats["workbook_sample_sites"]+=1
            counts=obs[chrom,pos]
            if exp is None:
                stats["publisher_no_numeric_entry"]+=1
                stats["unreported_with_independent_reads"]+=bool(counts)
                continue
            stats["assessed"]+=1
            stats["at_least_one_read"]+=bool(counts)
            target=Counter({k:v for k,v in exp.items() if v})
            observed=(Counter({k:counts[k] for k in exp if counts[k]}) if study=="P025" else counts)
            stats["all_reported_base_counts_exact"]+=target==observed
            stats["identified_positive_alleles_exact"]+=set(target)==set(observed)
            major=lambda c:{k for k in c if c[k]==max(c.values())} if c else set()
            stats["most_supported_allele_set_exact"]+=major(target)==major(observed)
            stats["read_depth_exact"]+=sum(target.values())==sum(observed.values())
            stats["publisher_read_count"]+=sum(target.values())
            stats["observed_read_count"]+=sum(observed.values())
            stats["bases_outside_author_list"]+=sum(counts[k] for k in counts if k not in exp)
    return {**stats,"source_runs":sum(map(len,groups.values())),"samples":len(groups),
            "sites":len({(c,p) for s,c,p in expected}),"point_quality":30,"mapping_quality":25,
            "min_read_length":35 if study=="P025" else 0,"exclude_flags":3844,
            "comparison_scope":"The two specified alleles per P025 row; all observed A/C/G/T counts for P045."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("source","selected","out"):
        p.add_argument("--"+arg,required=True,type=Path)
    p.add_argument("--study",choices=["P025","P045"],required=True)
    args=p.parse_args()
    result=compare(args.study,args.source,args.selected)
    with args.out.open("x") as stream: json.dump(result,stream,indent=2); stream.write("\n")


if __name__=="__main__":
    main()
