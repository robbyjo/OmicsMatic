"""Compare experimentally validated gene pairs, reported RNA calls and independent WGS junction support."""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
import io
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile


def sheet(z,number,strings):
    ns="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with z.open("xl/worksheets/sheet%d.xml"%number) as fp:
        for _,row in ET.iterparse(fp,events=("end",)):
            if row.tag!=ns+"row":continue
            data={}
            for cell in row:
                v=cell.find(ns+"v")
                if v is None:continue
                k=re.sub(r"\d+","",cell.get("r"));data[k]=strings[int(v.text)] if cell.get("t")=="s" else v.text
            yield data
            row.clear()


def source_tables(ref):
    with zipfile.ZipFile(ref/"13059_2019_1842_MOESM1_ESM.xlsx") as z:
        strings=["".join(node.itertext()) for node in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        truth=set()
        for row in sheet(z,3,strings):
            if row.get("A","").isdigit() and "|" in row.get("B",""):
                truth.add(tuple(row["B"].strip().split("|")))
        assert len(truth)==53
        reported=Counter();other=defaultdict(set);raw=Counter();samples=set()
        for row in sheet(z,4,strings):
            if row.get("A") in (None,"sample"):continue
            sample,method,fusion=row["A"],row["B"],row["C"]
            samples.add(sample);raw[method]+=1
            if method=="STAR_FUSION_v1.5":
                reported[(sample,fusion,int(row["D"]),int(row["E"]))]+=1
            else:
                # Treat repeated configurations of a single caller as one source of support.
                family=method
                if method.startswith("ARRIBA"):family="ARRIBA"
                if method.upper().replace("_","").startswith("FUSIONCATCHER"):family="FusionCatcher"
                if method.startswith("TrinityFusion"):family="TrinityFusion"
                if method.startswith("JAFFA-"):family="JAFFA"
                other[(sample,fusion)].add(family)
    return truth,reported,other,raw,samples


def norm_cell(s):
    m=re.fullmatch(r"G\d+\.(.+)\.\d+",s)
    if m:s=m[1]
    return re.sub(r"[^A-Z0-9]","",s.upper())


def calls(ref):
    profiles={"1.5":{},"1.9.1":{}}
    with zipfile.ZipFile(ref/"cancer_cell_line_fusion_preds.zip") as z:
        for f in z.namelist():
            if f.endswith("/"):continue
            parts=f.split("/")
            if len(parts)!=4:continue
            sample=parts[1]
            if parts[2]=="STAR_FUSION_1.9.1":version="1.9.1"
            elif parts[2]=="STAR_FUSION_v1.5_hg19_Apr042019":version="1.5"
            else:continue
            content=z.read(f)
            if f.endswith(".gz"):content=gzip.decompress(content)
            assert sample not in profiles[version]
            rows=list(csv.DictReader(io.StringIO(content.decode()),delimiter="\t"))
            profiles[version][sample]=(content,rows)
    assert len(profiles["1.5"])==len(profiles["1.9.1"])==60 and profiles["1.5"].keys()==profiles["1.9.1"].keys()
    return profiles


def dna_table(ref):
    with (ref/"12885_2025_15441_MOESM1_ESM.tsv").open() as f:data=list(csv.DictReader(f,delimiter="\t"))
    programs=Counter(r["program"] for r in data);samples={r["sampleID"] for r in data}
    assert all(r["discordant_read_support"]=="TRUE" for r in data)
    confidence=Counter((r["program"],r["breakpoint_support"]) for r in data)
    twins=Counter(r["program"] for r in data if r["twin"]=="TRUE")
    assert programs=={"arriba":8753,"star-fusion":2244} and twins=={"arriba":1596,"star-fusion":1596}
    assert confidence["star-fusion","TRUE"]==2045 and confidence["arriba","TRUE"]==7428
    # Secondary, experimentally measured denominator from the paper; S1 includes only DNA-supported rows.
    denominators={"arriba":27258,"star-fusion":5774}
    text=" ".join(" ".join(ET.parse(ref/"PMC12752044.1.xml").getroot().itertext()).split())
    assert all(n in text for n in ("27,258","5,774","2,592","2,244","1,596"))
    results=dict(published_cohort_size=328,S1_observed_samples=len(samples),S1_observed_rows=len(data),
        programs={k:dict(validated=programs[k],breakpoint_identified=confidence[k,"TRUE"],
        discordant_only=confidence[k,"FALSE"],matched_locus_in_both=twins[k],
        initial_filtered_denominator_from_article=denominators[k],validated_fraction=programs[k]/denominators[k],
        cell_lines_with_validated_row=len({x["sampleID"] for x in data if x["program"]==k})) for k in programs},
        shared_annotated_predictions_from_article=2592,shared_validated=1596)
    return data,results

def compare(root):
    ref=root/"refs";truth,historical,other,methods,sample_axis=source_tables(ref);profiles=calls(ref)
    ds,orthogonal=dna_table(ref)
    assert sample_axis==set(profiles["1.5"])
    key=lambda r:(r["#FusionName"],int(r["JunctionReadCount"]),int(r["SpanningFragCount"]))
    deposited=Counter((sample,*key(r)) for sample,(_,rr) in profiles["1.5"].items() for r in rr)
    diffs={k:sum(v.values()) for k,v in [("table_only",historical-deposited),("archive_only",deposited-historical)]}
    all_samples={v["sampleID"] for v in ds};normalized={s:norm_cell(s) for s in sample_axis}
    assert len(set(normalized.values()))==len(normalized)
    index={}
    for tag in ("hg19","hg38"):
        pairs=set();coordinates=set();stable=set()
        for d in ds:
            s=d["sampleID"];pairs.add((s,d["fiveprime_gene_name"],d["threeprime_gene_name"]))
            stable.add((s,d["fiveprime_geneID"].split(".")[0],d["threeprime_geneID"].split(".")[0]))
            coordinates.add((s,d[tag+"_fiveprime_junction_coordinate"],d[tag+"_threeprime_junction_coordinate"]))
        index[tag]=(pairs,stable,coordinates)
    versions={}
    for v,files in profiles.items():
        rows=[];same_sample=set();ordered=set()
        for s,(_,rr) in files.items():
            for r in rr:
                rows.append((s,r));ordered.add((s,r["#FusionName"]))
                if normalized[s] in all_samples:same_sample.add(s)
        truth_profiles={}
        for cut in [0,.1,.5,1]:
            chosen={(s,r["#FusionName"]) for s,r in rows if float(r["FFPM"])>=cut}
            bycell={s:dict(known=len([q for q in truth if q[0]==s]),recovered=len([q for q in truth&chosen if q[0]==s]))
                    for s in sorted({q[0] for q in truth})}
            truth_profiles[str(cut)]=dict(exact_directional_recovered=len(truth&chosen),experimentally_validated=len(truth),by_cell=bycell,
                observations=len(chosen),calls=len([r for s,r in rows if float(r["FFPM"])>=cut]))
        # This new benchmark counts exact symbols and removes STAR-Fusion from its reference.
        # Its definition allows missing source evidence and does not estimate biological specificity.
        consensus={}
        for threshold in [3,5,10]:
            known={p for p,callers in other.items() if len(callers)>=threshold}
            consensus[str(threshold)]=dict(other_tool_supported=len(known),recovered=len(known&ordered),
                                          star_pairs=len(ordered),other_programs_only=True)
        def evidence(tag):
            pairs,stable,coords=index[tag];ac=Counter();unique=set()
            for s,r in rows:
                norm=normalized[s]
                if norm not in all_samples:continue
                a,b=r["#FusionName"].split("--");gid=lambda h:r[h].split("^")[-1].split(".")[0]
                coord=(norm,r["LeftBreakpoint"],r["RightBreakpoint"])
                p=(norm,a,b);g=(norm,gid("LeftGene"),gid("RightGene"));ac["eligible_rna_rows"]+=1
                ac["ordered_gene_symbols"]+=p in pairs;ac["ordered_ensembl_ids"]+=g in stable;ac["both_oriented_junctions"]+=coord in coords
                if coord in coords:unique.add(coord)
            return dict(ac,distinct_matched_junctions=len(unique))
        versions[v]=dict(samples=len(files),emitted_rows=len(rows),distinct_sample_directional_pairs=len(ordered),
            experimental=truth_profiles,other_caller_sensitivity=consensus,
            independently_measured_DNA=dict(shared_normalized_sample_names=len(same_sample),hg19=evidence("hg19"),hg38=evidence("hg38")))
    out=dict(status="PASS",source_dois=["10.1186/s13059-019-1842-9","10.5281/zenodo.13363154","10.1186/s12885-025-15441-w"],
        published_2019_table_S3_pairs=len(truth),published_table_S4_method_rows=dict(methods),
        S4_to_deposited_1p5_exact_row_differences=diffs,versions=versions,Fusions4U=orthogonal,
        limits=["Experimental evidence is a positive-only list of 53 directed gene pairs across four lines.",
        "Exact other-caller thresholding excludes STAR-Fusion and is an independent sensitivity analysis. Authors additionally used gene synonyms, polymorphic and recurrent-artifact filters.",
        "The S1 file includes DNA-supported transcripts only. Shared samples are matched by source cell-line name after punctuation removal. Different RNA library depth and assembly can affect cross-study concordance."])
    (root/"REVIEW-PUBLISHED.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);compare(p.parse_args().root.resolve())
