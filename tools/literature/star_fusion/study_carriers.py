"""Compare observed public breast cell-line RNA call tables against Edgren Table 1 and P227 reporting keys."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

STAGES={"discovery":("STAR_FUSION_1.9.1","STAR-Fusion"),"validation":("FI2.4.0postSTARF1.9.1","FusionInspector")}
SAMPLES=["BT474","KPL4","MCF7","SKBR3"]


def tables(path):
    op=gzip.open if path.suffix==".gz" else open
    with op(path,"rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def write(path,header,rows):
    with path.open("w",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows([header,*rows])


def observations(stage):
    rows=ET.parse(stage/"refs/edgren.xml").find(".//table-wrap[@id='T1']").findall(".//tbody/tr")
    records=[]
    for tr in rows:
        a=["".join(c.itertext()).strip() for c in tr]
        records.append((a[0].replace("-",""),a[1],a[3],a[-1] or "blank"))
    assert len(records)==27 and {r[0] for r in records}==set(SAMPLES)
    return records


def prepare(stage,archive=None):
    work=stage/"analysis"
    root=work/"assays"
    root.mkdir(parents=True,exist_ok=True)
    assays=[]
    for sample in SAMPLES:
        for stage_name,(dirname,suffix) in STAGES.items():
            path=root/f"{sample}.{stage_name}.tsv.gz"
            if archive:
                with ZipFile(archive) as z:
                    path.write_bytes(z.read(f"samples/{sample}/{dirname}/{sample}.{suffix}.tsv.gz"))
            assays.append((sample,stage_name,"complete",path.relative_to(work).as_posix()))
    write(work/"assays.tsv",["sample","stage","status","file"],assays)
    associations=[]
    for i,(sample,gene,partner,_) in enumerate(observations(stage),1):
        # Published symbol followed by the separator in these SYMBOL^ENSG call files.
        associations.append((f"reported_{i}",gene+"^",sample))
        for comparator in SAMPLES:
            associations.append((f"all_four_{i}",gene+"^",comparator))
    # Both gene sides occur for this measured Table 1 partner in the MCF-7 library.
    associations.append(("left_preference_control","SULF2^","MCF7"))
    write(work/"associations.tsv",["variant_id","misexpressed_gene","sample"],associations)


def expected(stage):
    work=stage/"analysis"
    hypotheses=defaultdict(list)
    for row in tables(work/"associations.tsv"):
        hypotheses[row["variant_id"]].append((row["sample"],row["misexpressed_gene"]))
    events,variants,pairs,external=[],[],[],[]
    for name in STAGES:
        calls={s:tables(work/f"assays/{s}.{name}.tsv.gz") for s in SAMPLES}
        evidence=defaultdict(set)
        for var,assocs in hypotheses.items():
            for sample,gene in assocs:
                left=[c for c in calls[sample] if gene in c["LeftGene"]]
                chosen=left if left else [c for c in calls[sample] if gene in c["RightGene"]]
                for c in chosen:
                    event=(c["#FusionName"],c["LeftBreakpoint"],c["RightBreakpoint"])
                    evidence[var,event].add(sample)
        full={(v,e) for (v,e),sam in evidence.items() if len(sam)==len({s for s,g in hypotheses[v]})}
        keep_events={e for _,e in full}
        keep_vars={v for v,_ in full}
        name_counts=defaultdict(lambda:[0,0,0])
        for (v,e),sup in evidence.items():
            n=len({s for s,g in hypotheses[v]})
            all_present=(v,e) in full
            included=e in keep_events if name=="discovery" else v in keep_vars
            events.append([name,v,*e,n,n,len(sup),"all_carriers_supported" if all_present else "observed_absence",str(included).lower()])
            counts=name_counts[e[0]]
            counts[0]+=1
            counts[1]+=all_present
            counts[2]+=included
        for var,obs in hypotheses.items():
            n=len({s for s,g in obs})
            all_count=sum(v==var for v,e in full)
            variants.append([name,var,n,n,sum(v==var for v,e in evidence),all_count,"supported" if all_count else "no_fully_supported_event"])
        pairs.extend([name,p,*n] for p,n in name_counts.items())
        for i,(s,left,right,genomic_status) in enumerate(observations(stage),1):
            hits={e for v,e in full if v==f"reported_{i}" and e[0]==left+"--"+right}
            rev={e for v,e in full if v==f"reported_{i}" and e[0]==right+"--"+left}
            external.append([name,s,left,right,genomic_status,len(hits),len(rev)])
    write(work/"edgren-comparison.tsv",["stage","cell_line","published_left","published_right","published_dna_validation","exact_directional_events","reverse_events"],external)
    return {"events":events,"variants":variants,"pairs":pairs},external

def check(stage,jar):
    work=stage/"analysis"
    out=work/"package"
    subprocess.run(["java","-jar",str(jar.resolve()),"star-fusion","carriers","--associations","associations.tsv","--assays","assays.tsv","--out","package"],cwd=work,check=True)
    oracle,external=expected(stage)
    totals={}
    for name,rows in oracle.items():
        observed=tables(out/f"{name}.tsv")
        ordered=lambda xs:sorted(tuple(map(str,r)) for r in xs)
        assert ordered(rows)==ordered(row.values() for row in observed),name
        totals[name]=len(rows)
    summary={}
    for name in STAGES:
        data=[r for r in external if r[0]==name]
        summary[name]=dict(table1_rows=len(data),exact_directional_pairs=sum(r[-2]>0 for r in data),exact_breakpoint_events=sum(r[-2] for r in data),
                           reverse_only=sum(r[-1]>0 and not r[-2] for r in data),
                           published_DNA_validation_distribution=dict(Counter(r[4] for r in data)),
                           call_rows=sum(len(tables(work/f"assays/{s}.{name}.tsv.gz")) for s in SAMPLES))
    with jar.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    aliases = tables(stage/"refs/hgnc_complete_set.txt")
    approved = {r["symbol"]:r["symbol"] for r in aliases}
    old=defaultdict(set)
    for r in aliases:
        for alt in filter(None,r["prev_symbol"].split("|")):
            old[alt].add(r["symbol"])
    def canon(s):
        if s in approved: return s
        return next(iter(old[s])) if len(old[s])==1 else s
    for name in STAGES:
        count=0
        for sample,left,right,_ in observations(stage):
            names={tuple(canon(x) for x in r["#FusionName"].split("--")) for r in tables(work/f"assays/{sample}.{name}.tsv.gz")}
            count+=(canon(left),canon(right)) in names
        summary[name]["HGNC_unique_previous_symbol_sensitivity_pairs"]=count
        raw=tables(work/f"assays/MCF7.{name}.tsv.gz")
        sides={s:[r for r in raw if "SULF2^" in r[s+"Gene"]] for s in ("Left","Right")}
        assert sides["Left"] and sides["Right"]
        kept={tuple(r[2:5]) for r in oracle["events"] if r[0]==name and r[1]=="left_preference_control"}
        assert kept=={(r["#FusionName"],r["LeftBreakpoint"],r["RightBreakpoint"]) for r in sides["Left"]}
        summary[name]["MCF7_SULF2_side_preference"]={s:len(rows) for s,rows in sides.items()}
    return dict(status="PASS_EXTERNAL_OBSERVED_CALL_TABLES",jar_sha256=digest,matched_output_rows=totals,external=summary,
                study="Edgren et al. DOI 10.1186/gb-2011-12-1-r6 Table 1, containing 27 expressed pairs.",
                calls="Zenodo 13363154. STAR-Fusion 1.9.1 and corresponding downstream FusionInspector 2.4.0 measured cell-line calls.",
                comparison="Both gene symbols and direction as published. Table 1 lists gene pairs without RNA junction coordinates. Singleton reported cell lines and prespecified four-line comparison groups. Differences in samples, sequencing and naming affect cross-study recovery.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    p.add_argument("--archive",type=Path)
    p.add_argument("--jar",type=Path)
    args=p.parse_args()
    prepare(args.stage,args.archive)
    if args.jar:
        result=check(args.stage,args.jar)
        (args.stage/"STUDY-CARRIERS.json").write_text(json.dumps(result,indent=2)+"\n")
    else:
        expected(args.stage)
