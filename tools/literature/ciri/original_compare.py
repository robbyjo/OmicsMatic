"""Compare every genuine output field, preserving raw products and ordered transcript coordinates."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import sys
from original_profiles import PROFILES,RUNS
from original_resources import sha,save


def detector(a,b):
    def load(path):
        lines=path.read_text().splitlines();h=lines[0].split("\t")
        assert h[:5]==["circRNA_ID","chr","circRNA_start","circRNA_end","#junction_reads"] and h[-1]=="junction_reads_ID"
        result=[]
        for row in lines[1:]:
            f=row.split("\t");assert len(f)==len(h)
            for key in ("gene_id","junction_reads_ID"):
                i=h.index(key);f[i]=",".join(sorted(f[i].split(",")))
            result.append(tuple(f))
        return h,Counter(result)
    lh,x=load(a);rh,y=load(b);assert lh==rh and x==y,(a.name,b.name,len(x),len(y))
    return dict(rows=sum(x.values()),columns=len(lh),scientific_rows_equal=True,byte_identical=sha(a)==sha(b),
                bsj_read_support=sum(int(row[4])*n for row,n in x.items()))


def quant(a,b):
    def load(file):
        header={};rows={}
        for s in file.read_text().splitlines():
            if s.startswith("##"):
                k,v=s[2:].split(": ",1);header[k]=v
            else:
                f=s.split("\t");assert len(f)==9
                at={k:v.strip('"') for k,v in re.findall(r'([^ ;]+) (".*?"|[^;]+);',f[8])}
                key=at["circ_id"];assert key not in rows
                rows[key]=(f[:8],at)
        assert header["version"]=="1.1.3"
        return header,rows
    h,x=load(a);j,y=load(b);assert set(x)==set(y),(a.name,len(x),len(y))
    changed_headers=[k for k in set(h)|set(j) if h.get(k)!=j.get(k)]
    changes=Counter();maximum={}
    for key in x:
        f,at=x[key];g,bt=y[key];assert set(at)==set(bt)
        for k,v,w in list(zip(["chrom","source","feature","start","end","score","strand","frame"],f,g))+[(k,at[k],bt[k]) for k in at]:
            if v==w:continue
            if k in ("gene_id","gene_name","gene_type") and sorted(v.split(","))==sorted(w.split(",")):continue
            changes[k]+=1
            try:maximum[k]=max(maximum.get(k,0),abs(float(v)-float(w)))
            except ValueError:pass
    return dict(rows=len(x),raw_equal=sha(a)==sha(b),same_reported_loci=True,header_difference_fields=sorted(changed_headers),
                changed_fields=dict(changes),max_numeric_difference=maximum,source_total_reads=int(h["Total_Reads"]),source_mapped_reads=int(h["Mapped_Reads"]),
                source_circular_reads=int(h["Circular_Reads"]),all_reported_fields_equal=not changes and not changed_headers)


def gene_abundance(a,b):
    def load(p):
        lines=p.read_text().splitlines();header=lines[0].split("\t")
        assert header==["Gene ID","Gene Name","Reference","Strand","Start","End","Coverage","FPKM","TPM"]
        records={}
        for row in lines[1:]:
            values=row.split("\t");key=tuple(values[:6]);assert key not in records and len(values)==9
            records[key]=[float(v) for v in values[6:]]
        return records
    one,two=load(a),load(b)
    assert one.keys()==two.keys()
    maximum=max((abs(v-w) for k in one for v,w in zip(one[k],two[k])),default=0)
    return dict(genes=len(one),numerical_fields_per_gene=3,matching_identity_columns=6,max_absolute_difference=maximum,
                all_reported_fields_equal=maximum==0)


def main(d,jar):
    profiles=[];j=sha(jar)
    for name in PROFILES:
        s=RUNS[1] if name in ("untreated","correction") else RUNS[0]
        direct=d/"independent"/name if name not in ("treated","untreated") else d/"direct"/s
        p=d/"packaged"/name;status=json.loads((p/"analysis-status.json").read_text())
        if name not in ("treated","untreated"):
            upstream=int((d/"independent"/(name+".exit")).read_text())
        else:upstream=0
        if upstream or status["exit_code"]:
            assert upstream!=0 and status["exit_code"]==2 and name=="correction",(name,upstream,status)
            profiles.append(dict(profile=name,direct_returncode=upstream,packaged_returncode=2,status="unreportable-source",reportable=False))
            continue
        if name.startswith(("standalone-","bundled-")):
            r=detector(direct/"calls.ciri",p/"original/calls.ciri")
        else:
            r=quant(direct/(s+".gtf"),p/"original"/(s+".gtf"))
            if name!="correction":assert r["all_reported_fields_equal"],(name,r)
            if name!="no-fsj":
                r["stringtie"]=gene_abundance(direct/"gene"/(s+"_genes.list"),p/"original/gene"/(s+"_genes.list"))
                assert r["stringtie"]["all_reported_fields_equal"],(name,r["stringtie"])
            else:
                assert not (p/"original/gene"/(s+"_genes.list")).is_file()
        count=int((p/"summary.tsv").read_text().splitlines()[1].split("\t")[2]);assert count==r["rows"]
        if count==0:
            assert name=="strand1" and "zero" in (p/"WARNINGS.md").read_text().lower()
        else:assert count>0
        profiles.append(dict(profile=name,status="completed" if count else "completed-zero-calls",**r))
    save(d/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=j,ciri2_release="2.0.6",ciriquant_release="1.1.3",
         scope="Two published human HEK293 libraries, first 750,000 paired observations per library; human hg19 chr1 reference. This regional sequencing comparison has a different mapped-read denominator from a whole-genome analysis.",
         detected_profiles=[p for p in profiles if p["profile"].startswith(("standalone-","bundled-"))],
         quantified_profiles=[p for p in profiles if not p["profile"].startswith(("standalone-","bundled-"))]))
if __name__=="__main__":main(*[Path(a).resolve() for a in sys.argv[1:]])
