"""Independently check measured external host intron-chain corrections, models and support denominators."""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
from xml.etree import ElementTree as E
from zipfile import ZipFile

from study_inputs import RUNS


def spreadsheet(path):
    with ZipFile(path) as z:
        names=["".join(s.itertext()) for s in E.fromstring(z.read("xl/sharedStrings.xml"))]
        rows=[]
        for row in E.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            out={}
            for c in row:
                v=c.findtext("{*}v")
                if v is not None:out[re.sub(r"\d","",c.get("r"))]=names[int(v)] if c.get("t")=="s" else v
            rows.append(out)
    return rows


def features(gtf):
    out=defaultdict(list)
    for line in gtf.open():
        if line.startswith("#"):continue
        chrom,_,kind,start,end,_,strand,_,attributes=line.rstrip().split("\t")
        if kind!="exon":continue
        ident=re.search(r'transcript_id "([^"]+)"',attributes).group(1)
        out[ident].append((chrom,strand,int(start),int(end)))
    return {k:tuple(sorted(v)) for k,v in out.items()}


def introns(blocks):
    return tuple((left[3]+1,right[2]-1) for left,right in zip(blocks,blocks[1:]))


def counts(path):
    return {k:float(v) for k,v in csv.reader(path.read_text().splitlines()[1:],delimiter="\t")}


def run(stage):
    a=stage/"analysis";refs=stage/"refs"
    tables=[spreadsheet(refs/f"supp_gr.251314.119_Supplemental_Table_S{i}.xlsx") for i in (1,2,3)]
    assert tables[0][1]["B"]==tables[1][0]["B"]=="Technical replicate"
    source_samples=[]
    for i,acc in enumerate(RUNS):
        s1,s2=tables[0][10+i],tables[1][9+i]
        assert s1["B"]==s2["B"]==str(i+1) and s1["D"]==s2["C"]
        source_samples.append(dict(run=acc,technical_replicate=i+1,passing_basecalled_reads=int(s1["D"]),genome_aligned=int(s2["D"]),quality_alignment=int(s2["E"])))
    s3=next(r for r in tables[2] if r.get("A")=="young adult");assert int(s3["B"])==int(s3["D"])+int(s3["F"])
    corpus={k:int(s3[k]) for k in ["B","C","D","F","K"]}
    fit=[];all_models=[]
    ann=features(a/"host-panel.gtf");annotated_chains={(v[0][:2],introns(v)) for v in ann.values()}
    for acc in RUNS:
        d=a/("direct-"+acc)/acc
        models=features(d/(acc+".transcript_models.gtf"));all_models.append(models)
        sm=counts(d/(acc+".transcript_model_counts.tsv"))
        stpm=counts(d/(acc+".transcript_model_tpm.tsv"))
        raw={}
        with (a/(acc+".raw-host-chains.tsv")).open() as f:
            for r in csv.DictReader(f,delimiter="\t"):
                assert r["read"] not in raw
                raw[r["read"]]=tuple(tuple(map(int,v.split("-"))) for v in r["introns"].split(";") if v)
        corrected={}
        with gzip.open(d/(acc+".corrected_reads.bed.gz"),"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                pos=int(r["chromStart"]);sizes=list(map(int,r["blockSizes"].strip(",").split(",")));starts=list(map(int,r["blockStarts"].strip(",").split(",")))
                assert len(sizes)==len(starts)==int(r["blockCount"])
                blocks=[(r["#chrom"],r["strand"],pos+b+1,pos+b+s) for b,s in zip(starts,sizes)]
                assert r["name"] not in corrected and blocks[-1][3]==int(r["chromEnd"])
                corrected[r["name"]]=introns(blocks)
        assert corrected.keys()==raw.keys()
        evidence=defaultdict(list)
        with gzip.open(d/(acc+".transcript_model_reads.tsv.gz"),"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):evidence[r["#read_id"]].append(r["transcript_id"])
        assert evidence.keys()==raw.keys()
        support=Counter(single[0] for single in evidence.values() if len(single)==1 and single!=["*"])
        ambiguous=sum(len(s)>1 for s in evidence.values());unassigned=sum(s==["*"] for s in evidence.values())
        reported={k:v for k,v in sm.items() if not k.startswith("__")}
        assert support==reported
        assert sm["__ambiguous"]==ambiguous and sm["__no_feature"]==unassigned and sm["__not_aligned"]==0
        assert set(models)==set(reported)==(set(stpm)-{"__unassigned"}) and stpm["__unassigned"]==0
        err=max(abs(stpm[k]-v*1e6/sum(support.values())) for k,v in support.items())
        assert err<=0.00000051
        by_type=Counter()
        with gzip.open(d/(acc+".read_assignments.tsv.gz"),"rt") as f:
            rr=csv.DictReader((line for line in f if not line.startswith("# ")),delimiter="\t")
            for r in rr:by_type[r["assignment_type"]]+=1
        fit.append(dict(run=acc,reads=len(raw),annotation_assignment_rows_by_type=dict(by_type),model_count=len(models),
                model_ids_in_annotation=len(set(models)&set(ann)),full_model_chains_in_annotation=sum((v[0][:2],introns(v)) in annotated_chains for v in models.values()),
                singularly_attributed_reads=sum(support.values()),multiple_model_reads=ambiguous,unassigned_model_reads=unassigned,
                raw_spliced=sum(bool(v) for v in raw.values()),corrected_bed_spliced=sum(bool(v) for v in corrected.values()),
                reads_with_unchanged_intron_chain=sum(v==corrected[k] for k,v in raw.items()),
                reads_with_changed_intron_chain=sum(v!=corrected[k] for k,v in raw.items()),
                control_usable_reads=len(raw),direct_tpm_max_printing_error=err))
    c1,c2=({(v[0][:2],introns(v)) for v in m.values()} for m in all_models)
    i1,i2=all_models
    overlap=set(i1)&set(i2)
    report=dict(status="PASS",published_whole_genome=dict(technical_replicates=source_samples,splice_isoforms=corpus["B"],genes=corpus["C"],
               previously_annotated_isoforms=corpus["D"],novel_isoforms=corpus["F"],full_length_isoforms=corpus["K"]),
               external_host_panel=fit,replicate_comparison=dict(shared_model_ids=len(overlap),
               shared_model_ids_with_identical_outer_ends_and_exons=sum(i1[k]==i2[k] for k in overlap),
               shared_model_ids_with_identical_intron_chain=sum(i1[k][0][:2]==i2[k][0][:2] and introns(i1[k])==introns(i2[k]) for k in overlap),
               distinct_coordinate_chains=[len(c1),len(c2)],shared_coordinate_chains=len(c1&c2)),
               interpretation="The full published young-adult totals use whole-transcriptome reads and author criteria. The external IsoQuant panel uses thirteen exact ordinary host gene symbols from fifteen prespecified names; chain conservation is evaluated by genomic coordinates and strand. Technical replicates do not support independent biological variability estimates.")
    (stage/"STUDY-SCIENCE.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
