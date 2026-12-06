#!/usr/bin/env python3
"""Recover published P169 gene/TF inputs and compare native tables with the pinned original R functions."""
import argparse
import collections
import csv
import hashlib
import json
import subprocess
from pathlib import Path

FIG4 = "41588_2024_1900_MOESM7_ESM.txt"
WORKBOOK = "41588_2024_1900_MOESM4_ESM.xlsx"
PINS = {FIG4: "ead10881d28842330ab264161fc5ad4433df91cea8e2fef1362d490f5aa9cf2d",
        WORKBOOK: "47517ece44bcb4c055e07716d3db323935a22f75420b495ed44bb7f37c6a2602"}
# Visually transcribed labels from the original image objects on supplementary PDF page 11.
FIG7_NODES = {
    "pancancer": set("SH2B3 RREB1 RIPOR3 CALML4 MYNN FADS1 LAMA5 LPCAT1 TBCD ZNF263 TNS3 WNT4 CD9 EGR1 TGFB1 SP1 CEBPB DIP2B INSM1 CDH3 TERT CTCF KLF1 TFAP2A ADM CDH1 SFMBT1 TFAP2C MAZ PITX1 MYC".split()),
    "global": set("CDH1 SRMS TFAP2A KLF12 WNT4 ADM CEBPB ZNF263 RREB1 LPCAT1 LAMA5 RFX2 ATXN2 ARFRP1 FADS1 CHRDL2 GNA12 RIPOR3 TFAP2C TNS3 DIP2B STK39 TMBIM1 CTCF SH2B3 PREX1 LRP1 NR2F1 TBCD TERT MYC SOX9 BCKDHA CLDN4 MZF1 CDH3 DUSP1 KLF5 CD9 SP1 TGFB1 INSM1 KLF1 SFMBT1 MAZ SENP8 EGR1 FAM118A ARHGAP42 ZBTB14".split())
}
# Visually unambiguous groups of arrows, independently read before testing their presence.
FIG7_EDGES = {
    "pancancer": [("MYNN", t, "Stimulation") for t in "RREB1 SH2B3 RIPOR3 CALML4 FADS1 LAMA5".split()] +
                 [("ZNF263", t, "Repression") for t in "LPCAT1 TBCD TNS3 LAMA5 WNT4".split()] +
                 [("CTCF","DIP2B","Stimulation"),("CTCF","TERT","Repression"),("PITX1","TERT","Repression"),("CEBPB","ADM","Stimulation")],
    "global": [("CTCF", t, "NA") for t in "STK39 DIP2B TMBIM1 SH2B3".split()] +
              [("NR2F1","LRP1","NA"),("SOX9","CLDN4","NA"),("MZF1","TERT","NA")] +
              [("MYC",t,"NA") for t in "DUSP1 INSM1 KLF1 SFMBT1".split()] +
              [("EGR1",t,"NA") for t in "FAM118A ZBTB14 ARHGAP42".split()]
}
FILES = ("tf-targets.tsv","one-endpoint.tsv","network-edges.tsv","network-nodes.tsv")


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def prepare(refs, out):
    import openpyxl
    for name, fingerprint in PINS.items():
        if sha(refs/name) != fingerprint:
            raise ValueError("Unexpected public input: "+name)
    with (refs/FIG4).open() as f:
        prioritized=[r["genename"] for r in csv.DictReader(f,delimiter="\t")]
    book=openpyxl.load_workbook(refs/WORKBOOK,read_only=True,data_only=True)
    rows=iter(book["ST6 - SNP-gene associations"].values)
    header=next(row for row in rows if "Transcription Factor" in row)
    field=header.index("Transcription Factor")
    annotated=[tf.strip() for r in rows if r[field] is not None for tf in r[field].split(",")]
    if len(set(prioritized))!=208 or len(annotated)!=407 or len(set(annotated))!=202:
        raise ValueError("Published study input coverage differs")
    with out.open("x",encoding="utf8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(("gene","in_figure4","in_supplementary_table6_TFs"))
        p,t=set(prioritized),set(annotated)
        for gene in dict.fromkeys(prioritized+annotated):
            w.writerow((gene,int(gene in p),int(gene in t)))


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def run(original, collection, jar, out):
    log=out.with_suffix(".log")
    record=out.with_suffix(".run.json")
    if out.exists() or record.exists() or log.exists():
        raise FileExistsError("Choose a fresh native output and run-log destination")
    sources={"interactions":original/(collection+"-source.tsv.gz"),"genes":original/"genes.tsv","genedb":original/"gene-db.tsv.gz"}
    command=["java","-Xmx1500m","-jar",str(jar),"omnipath","tf-target"]
    for name,path in sources.items():command.extend(["--"+name,str(path)])
    command.extend(["--collection",collection,"--min-confidence","D","--out",str(out)])
    with log.open("xb") as f:
        result=subprocess.run(command,stdout=f,stderr=subprocess.STDOUT)
    evidence=dict(exit=result.returncode,jar_sha256=sha(jar),input_sha256={k:sha(p)for k,p in sources.items()})
    with record.open("x") as f:json.dump(evidence,f,indent=2);f.write("\n")
    result.check_returncode()


def compare(original, native, collection, jar, out):
    result={"status":"PASS","collection":collection,"jar_sha256":sha(jar),"tables":{}}
    producer=json.loads(native.with_suffix(".run.json").read_text())
    if producer["exit"] != 0 or producer["jar_sha256"] != result["jar_sha256"]:
        raise ValueError("Unexpected producer identity or exit code")
    result["execution"]=producer
    for name in FILES:
        expected=read(original/(collection+"-"+name))
        actual=read(native/name)
        if actual!=expected:
            for i,(a,b) in enumerate(zip(actual,expected)):
                if a!=b:
                    different=[j for j in range(min(len(a),len(b))) if a[j]!=b[j]]
                    raise ValueError(f"{name} row {i} mismatch in columns {different}")
            raise ValueError(f"{name} row totals {len(actual)} vs {len(expected)}")
        result["tables"][name]={"rows":len(actual)-1,"fields":len(actual[0]),"ordered_exact":True,
            "original_file_sha256":sha(original/(collection+"-"+name)),"native_file_sha256":sha(native/name)}
    def native_dicts(name):
        with (native/name).open(encoding="utf8",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
    report=native_dicts("tf-targets.tsv")
    both=[r for r in report if str(r["queryset_overlap"]).startswith("TF_TARGET_")]
    original_nodes=FIG7_NODES[collection]
    for label,edges in [("complete_both_endpoint_annotation",both),
                        ("bounded_display_network",native_dicts("network-edges.tsv"))]:
        observed={(r["regulator"] if "regulator" in r else r["from"],
                   r["target"] if "target" in r else r["to"],r["mode_of_regulation"]) for r in edges}
        nodes={g for s,t,_ in observed for g in (s,t)}
        chosen=set(FIG7_EDGES[collection])
        result[label]={"candidate_edges":len(edges),"candidate_unique_nodes":len(nodes),
            "published_readable_node_labels":len(original_nodes),"matching_published_node_labels":len(original_nodes&nodes),
            "visible_labels_absent_from_candidate":sorted(original_nodes-nodes),
            "additional_candidate_nodes":len(nodes-original_nodes),
            "independently_read_figure_edge_directions_and_modes":len(chosen),"matching_selected_figure_edges":len(chosen&observed),
            "selected_figure_edges_absent_from_candidate":sorted(chosen-observed)}
    result["queryset_overlap_counts"]=dict(collections.Counter(x["queryset_overlap"] for x in report))
    with out.open("x",encoding="utf8") as f:json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest="mode",required=True)
    q=modes.add_parser("prepare")
    q.add_argument("refs",type=Path);q.add_argument("out",type=Path)
    runner=modes.add_parser("run")
    for key in ("original","jar","out"):runner.add_argument("--"+key,type=Path,required=True)
    runner.add_argument("--collection",choices=("pancancer","global"),required=True)
    c=modes.add_parser("compare")
    for key in ("original","native","jar","out"):c.add_argument("--"+key,type=Path,required=True)
    c.add_argument("--collection",choices=("pancancer","global"),required=True)
    args=parser.parse_args()
    if args.mode=="prepare":prepare(args.refs,args.out)
    elif args.mode=="run":run(args.original,args.collection,args.jar,args.out)
    else:compare(args.original,args.native,args.collection,args.jar,args.out)
