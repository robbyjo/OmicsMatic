"""Verify deposited P201 transcript fractions, switch calls and exon annotations using the authors' Ensembl release."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path

import io
import re
import zipfile
import xml.etree.ElementTree as ET


def worksheets(data):
    """Read OOXML scalar cell values without resaving the original workbooks."""
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            for element in ET.fromstring(book.read("xl/sharedStrings.xml")):
                strings.append("".join(node.text or "" for node in element.iter() if node.tag.endswith("}t")))
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        relationships = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        targets = {node.get("Id"): node.get("Target") for node in relationships}
        for sheet in sheets:
            rid = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            target = targets[rid]
            target = target.lstrip("/") if target.startswith("/") else "xl/" + target
            rows = []
            for row in ET.fromstring(book.read(target)).findall(".//{*}sheetData/{*}row"):
                cells = {}
                for cell in row.findall("{*}c"):
                    col = re.match(r"[A-Z]+",cell.get("r")).group()
                    v = cell.findtext("{*}v")
                    if cell.get("t") == "s":
                        v = strings[int(v)]
                    if v is not None:
                        cells[col] = v
                if cells:
                    rows.append(cells)
            yield sheet.get("name"), rows


CONTRASTS = {"ISA_KORvMTW": ("KOR", "MTW"), "ISA_KORvSMB": ("KOR", "SMB"), "ISA_MTWvSMB": ("MTW", "SMB")}
PUBLISHED = {"ISA_KORvMTW": (165, 110, 77), "ISA_KORvSMB": (244, 158, 106), "ISA_MTWvSMB": (100, 66, 36)}
S9_COLS = ["Isoform ID","Gene name","Condition 1","Condition 2","IF1","IF2","dIF","Isoform switch q-value","Switch consequence gene","Rank (significance)"]
S10_COLS = ["Chr","Start","End","Width","Strand","Isoform ID","Gene name"]
GTF_SHA256 = "507f418e7cb1cf8e10ecb6d35597a84a767f35cf7ad9236c81ec567055b0180f"
DATA_SHA256 = "2bb0b719299b77e864a0589e0065d5191968c6a7cc2f626a2611326a784ce565"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def read_workbook(archive, prefix, columns):
    name, = [n for n in archive.namelist() if n.startswith("Supplementary_Tables_and_Files/Supplementary_Tables/"+prefix)]
    for sheet, rows in worksheets(archive.read(name)):
        header, = [i for i,r in enumerate(rows) if list(r.values())==columns]
        result = []
        for r in rows[header+1:]:
            if not r:
                continue
            if len(r)!=len(columns):
                raise ValueError("Unexpected row in "+sheet)
            result.append(dict(zip(columns,r.values())))
        yield sheet,result


def projection(gtf, needed):
    """Use complete versioned transcript IDs, 1-based closed coordinates and source gene metadata."""
    exon_sets = defaultdict(set)
    genes = {}
    attrs = re.compile(r'(\w+) "([^"]+)"')
    with gzip.open(gtf,"rt") as source:
        for line in source:
            if line.startswith("#"):
                continue
            chrom,_,kind,start,end,_,strand,_,record = line.rstrip("\n").split("\t")
            if kind!="exon":
                continue
            transcript = re.search(r'transcript_id "([^"]+)"',record)
            if not transcript or transcript[1] not in needed:
                continue
            a = dict(attrs.findall(record))
            tid = a["transcript_id"]+"."+a["transcript_version"]
            gid = a["gene_id"]
            if tid in genes and genes[tid][0]!=gid:
                raise ValueError("Ambiguous stable gene assignment for "+tid)
            genes[tid] = (gid,a.get("gene_name","NA"))
            exon_sets[tid].add((chrom,int(start),int(end),strand))
    return genes,exon_sets


def write_tsv(path, fields, rows):
    with path.open("w",newline="") as f:
        out = csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def main(args):
    if sha(args.data_s1)!=DATA_SHA256 or sha(args.gtf)!=GTF_SHA256:
        raise ValueError("Source bytes differ from the checked paper release")
    args.out.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(args.data_s1) as z:
        s9 = dict(read_workbook(z,"TableS9_",S9_COLS))
        (_,s10), = list(read_workbook(z,"TableS10_",S10_COLS))
    assert set(s9)==set(CONTRASTS)
    all_ids = {r["Isoform ID"] for r in s10}
    selected_ids = {r["Isoform ID"] for rows in s9.values() for r in rows}
    genes,exons = projection(args.gtf,{t.split(".")[0] for t in all_ids|selected_ids})
    missing = (all_ids|selected_ids)-genes.keys()
    if missing:
        raise ValueError("Missing versioned transcripts: "+", ".join(sorted(missing)))
    table_exons = defaultdict(set)
    counts = Counter()
    for r in s10:
        tid = r["Isoform ID"]; position=(r["Chr"],int(r["Start"]),int(r["End"]),r["Strand"])
        counts["width_exact"] += position[2]-position[1]+1==int(r["Width"])
        counts["gene_label_exact"] += r["Gene name"]==genes[tid][1]
        counts["coordinates_match_reference"] += position in exons[tid]
        table_exons[tid].add(position)
    counts.update(dict(rows=len(s10),distinct_exon_transcript_records=sum(map(len,table_exons.values())),
                       transcripts=len(all_ids),stable_genes=len({genes[t][0] for t in all_ids}),
                       transcripts_with_exact_full_exon_set=sum(table_exons[t]==exons[t] for t in all_ids),
                       significant_transcripts_with_exon_coordinates=len(selected_ids&all_ids)))
    if counts["rows"]!=9639 or any(counts[k]!=counts["rows"] for k in ["width_exact","gene_label_exact","coordinates_match_reference","distinct_exon_transcript_records"]):
        raise ValueError("Reported exon coordinates or widths do not reconcile")
    if counts["transcripts_with_exact_full_exon_set"]!=counts["transcripts"] or counts["significant_transcripts_with_exon_coordinates"]!=len(selected_ids):
        raise ValueError("Reported isoforms missing from Ensembl validation")
    report={"status":"PASS","reference_build":"GRCh38 Ensembl release 110 chr_patch_hapl_scaff",
            "references_sha256":{"Data S1":DATA_SHA256,"Ensembl GTF":GTF_SHA256},"Table_S10":counts,"contrasts":{}}
    consequences={};selected_genes=set();native_rows=[]
    for sheet,(ref,test) in CONTRASTS.items():
        rows=s9[sheet]; released,reported_genes,reported_consequences=PUBLISHED[sheet]
        assert len(rows)==released and len({r["Isoform ID"] for r in rows})==released
        assert all((r["Condition 1"],r["Condition 2"])==(ref,test) for r in rows)
        ranks=[int(r["Rank (significance)"]) for r in rows];q=[float(r["Isoform switch q-value"]) for r in rows]
        assert ranks==list(range(1,len(rows)+1)) and q==sorted(q)
        assert all(0<=v<0.05 for v in q)
        summary=Counter(); boundaries=[]; gset=set();cset=set()
        diffs=[];consequence_labels=Counter()
        for r in rows:
            t = r["Isoform ID"];g,label=genes[t];gset.add(g);selected_genes.add(g)
            d=float(r["dIF"]);calc=float(r["IF2"])-float(r["IF1"])
            error=abs(calc-d);diffs.append(error)
            assert 0<=float(r["IF1"])<=1 and 0<=float(r["IF2"])<=1 and error<=0.001000000001
            summary["raw_fraction_difference_agrees_with_displayed_dIF"]+=error<1e-10
            summary["raw_fraction_difference_differs_by_0.001"]+=error>=1e-10
            summary["strict_abs_dIF_above_0.1"]+=abs(d)>0.1
            summary["strict_positive_dIF_above_0.1"]+=d>0.1
            summary["up_in_second_condition"]+=d>0
            summary["down_in_second_condition"]+=d<0
            summary["source_gene_name_matches_GTF"]+=label==r["Gene name"]
            flag=r["Switch consequence gene"];consequence_labels[flag]+=1
            if flag=="1":cset.add(g)
            if abs(d)==0.1:
                boundaries.append({"transcript":t,"gene":r["Gene name"],"IF1":float(r["IF1"]),"IF2":float(r["IF2"]),"dIF":d})
            native_rows.append(dict(r,**{"gene_id":g}))
        if (len(gset),len(cset))!=(reported_genes,reported_consequences):
            raise ValueError("Stable gene or consequence count differs from published result for "+sheet)
        consequences[sheet]=cset
        report["contrasts"][sheet]=dict(condition_1=ref,condition_2=test,published_transcript_rows=released,
            unique_gene_name_labels=len({r["Gene name"] for r in rows}),literal_NA_gene_name_rows=sum(r["Gene name"]=="NA" for r in rows),
            stable_genes=len(gset),reported_genes=reported_genes,stable_genes_with_consequence=len(cset),reported_genes_with_consequence=reported_consequences,
            consequence_flag_counts=dict(consequence_labels),lowest_q=min(q),highest_q=max(q),all_reported_ranks_exact=True,
            counts=dict(summary),max_abs_difference_IF2_minus_IF1_minus_published_dIF=max(diffs),
            displayed_dIF_at_cutoff=boundaries)
    report["all_contrasts"]=dict(transcript_contrast_rows=len(native_rows),unique_transcripts=len(selected_ids),
        unique_stable_genes=len(selected_genes),reported_unique_genes=239,reported_unique_transcripts=389,
        gene_consequence_intersections={",".join(k):len(set.intersection(*(consequences[i] for i in k))) for n in [2,3] for k in itertools.combinations(CONTRASTS,n)})
    if len(selected_genes)!=239 or len(selected_ids)!=389 or set.intersection(*consequences.values()):
        raise ValueError("Cross-contrast union or three-way intersection differs from the paper")
    report["all_contrasts"]["stable_genes_among_unnamed_rows"] = len({r["gene_id"] for r in native_rows if r["Gene name"]=="NA"})
    report["Table_S10"]["additional_stable_gene_ids"] = sorted({genes[t][0] for t in all_ids}-selected_genes)
    examples = { "ENST00000264260.6", "ENST00000265016.9" }
    report["paper_examples"] = [
        dict(transcript=r["Isoform ID"], gene=r["Gene name"], condition_1=r["Condition 1"],
             condition_2=r["Condition 2"], dIF=float(r["dIF"]), isoform_q=float(r["Isoform switch q-value"]))
        for r in native_rows if r["Isoform ID"] in examples]
    write_tsv(args.out/"published-switches.tsv",S9_COLS+["gene_id"],native_rows)
    write_tsv(args.out/"source-transcript-map.tsv",["feature_id","gene_id","gene_name"],
              (dict(feature_id=t,gene_id=genes[t][0],gene_name=genes[t][1]) for t in sorted(all_ids|selected_ids)))
    (args.out/"STUDY-TABLES.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for opt in ("data-s1","gtf","out"):
        parser.add_argument("--"+opt,type=Path,required=True)
    main(parser.parse_args())
