"""Read P201's original figures, supplement tables and exact Ensembl 110 exon coordinates."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile

import pymupdf
from study_measurements import DNM3, sha

XMLNS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def marker_sets(drawings, bar, baseline, row_names):
    cx=(bar.x0+bar.x1)/2
    points=[]
    for record in drawings:
        box=record["rect"]
        if record["type"]=="f" and abs((box.x0+box.x1)/2-cx)<0.1 and baseline+1<box.y0<baseline+37 and .3<box.height<4:
            points.append((box.y0,record["fill"][0]<.3))
    points.sort()
    assert len(points)==len(row_names)
    return "+".join(sorted(k for k,(_,selected) in zip(row_names,points) if selected))


def figure_s1(path):
    page=pymupdf.open(path)[4]
    drawing=page.get_drawings()
    profiles=[("SE",13,8,12,20000,["KOR","SMB","MTW"]),("A3",73,69,72,7500,["KOR","MTW","SMB"]),
              ("A5",136,131,135,8000,["KOR","MTW","SMB"]),("MX",199,196,198,2000,["KOR","MTW","SMB"]),
              ("RI",263,258,262,1200,["KOR","MTW","SMB"])]
    measurements={}
    for name,bars,zero,last,maximum,pops in profiles:
        height=drawing[zero]["rect"].y1-drawing[last]["rect"].y1
        baseline=drawing[zero]["rect"].y1
        values={}
        for record in drawing[bars:bars+7]:
            bar=record["rect"]
            membership=marker_sets(drawing,bar,baseline,pops)
            estimate=bar.height*maximum/height
            # Tolerate 0.02 PDF points on both the bar height and calibrated span.
            lo=max(0,(bar.height-.02)*maximum/(height+.02))
            hi=(bar.height+.02)*maximum/(height-.02)
            assert membership not in values
            values[membership]=dict(estimate=round(estimate,2),low=round(lo,2),high=round(hi,2))
        assert len(values)==7
        measurements[name]=values
    return measurements


def figure1b(path):
    d=pymupdf.open(path)[6].get_drawings()
    # Anchor using the labeled 10 through 10,000 ticks. The leftmost label is zero on this log chart.
    x10=d[1356]["rect"].x0
    x10000=d[1359]["rect"].x0
    decade=(x10000-x10)/3
    groups=["all_three","only_two","only_one"]
    classes={}
    for kind,first in [("SE",1378),("A3",1384),("A5",1381),("MX",1387),("RI",1390)]:
        classes[kind]={}
        for key,record in zip(groups,d[first:first+3]):
            x=record["rect"].x1
            estimate=10**(1+(x-x10)/decade)
            classes[kind][key]=round(estimate,2)
    return dict(calibration="10 through 10,000 labeled major ticks. Estimate from bar endpoints on printed log10 scale. These are approximate graphical counts.",
                event_classes=classes,totals={k:round(sum(r[k] for r in classes.values()),2) for k in groups})


def figure1c(path):
    d=pymupdf.open(path)[6].get_drawings()
    panels={}
    for contrast,first,size,zero,last,maximum in [("MTW-SMB",239,12,262,265,150),("KOR-MTW",417,13,444,448,200),("KOR-SMB",607,16,635,638,300)]:
        baseline=d[zero]["rect"].y1
        span=baseline-d[last]["rect"].y1
        counts={}
        residuals=[]
        for record in d[first:first+size]:
            bar=record["rect"]
            estimate=bar.height*maximum/span
            key=marker_sets(d,bar,baseline,["RI","MX","A3","A5","SE"])
            assert abs(estimate-round(estimate))<0.04 and key not in counts
            counts[key]=round(estimate)
            residuals.append(abs(estimate-round(estimate)))
        panels[contrast]=dict(disjoint_gene_intersections=counts,distinct_genes=sum(counts.values()),
                              maximum_rounding_residual_genes=max(residuals))
    return panels


def workbook(z,t):
    path=next(n for n in z.namelist() if f"/TableS{t}_" in n and "__MACOSX" not in n)
    book=zipfile.ZipFile(io.BytesIO(z.read(path)))
    strings=["".join(i.itertext()) for i in ET.fromstring(book.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in book.namelist() else []
    for sheet in ET.fromstring(book.read("xl/workbook.xml")).iter(XMLNS+"sheet"):
        sheet_rows=[]
        for row in ET.fromstring(book.read(f'xl/worksheets/sheet{sheet.get("sheetId")}.xml')).iter(XMLNS+"row"):
            values={}
            for cell in row:
                value=cell.findtext(XMLNS+"v")
                if value is not None:
                    values[re.match("[A-Z]+",cell.get("r")).group()]=strings[int(value)] if cell.get("t")=="s" else value
            if values:
                sheet_rows.append(values)
        yield sheet.get("name"),sheet_rows


def supplement(path):
    with zipfile.ZipFile(path) as z:
        groups={}
        for t in (1,2,3):
            for sheet,data in workbook(z,t):
                headers={}
                terms=0
                symbols=set()
                counts_different=0
                sections=[]
                for row in data:
                    if "geneID" in row.values():
                        headers={v:k for k,v in row.items()}
                    elif len(row)==1:
                        sections.append(next(iter(row.values())))
                    elif headers and headers["geneID"] in row and headers["Count"] in row:
                        terms+=1
                        genes=row[headers["geneID"]].split("/")
                        symbols.update(genes)
                        counts_different+=len(genes)!=int(row[headers["Count"]])
                groups[f"S{t}/{sheet}"]=dict(terms=terms,unique_symbols_in_reported_terms=len(symbols),
                                             rows_with_count_disagreement=counts_different,descriptions=sections)
        qtls={}
        for t in (4,5):
            file=next(n for n in z.namelist() if f"/TableS{t}_" in n and "__MACOSX" not in n)
            with z.open(file) as f:
                it=iter(f)
                header=next(csv.reader([next(it).decode()],delimiter="\t"))
                target=[]
                for line in it:
                    if b'"rs10752946"' not in line:
                        continue
                    parsed=next(csv.reader([line.decode()],delimiter="\t"))
                    assert len(parsed)==len(header)+1
                    target.append(dict(zip(header,parsed[1:])))
            chosen=[r for r in target if r["phe_id"]=="1:172370311:172415294:clu_15485_-"]
            assert len(chosen)==1
            row=chosen[0]
            qtls[f"S{t}"]=dict(variant_rows=len(target),phenotype=row["phe_id"],position=int(row["var_from"]),
                  nominal_p=float(row["nom_pval"]),beta=float(row["beta"]),se=float(row["se"]),
                  beta_adjusted_p=float(row["adj_beta_pval"]) if t==4 else None)
        assert qtls["S4"]["beta"]==qtls["S5"]["beta"]==0.554947
        locus=[r for _,table in workbook(z,7) for r in table if "chr1_172407492" in r.values()]
        assert len(locus)==1 and "ENSG00000197959" in locus[0]["E"]
        result=dict(qtl_association=qtls,ancestry_table_s7=dict(locus=locus[0]["A"],r2=float(locus[0]["B"]),
                        p=float(locus[0]["D"]),fdr=float(locus[0]["F"])),downstream_ontologies=groups)
    return result


def annotation(base):
    tx={"ENST00000627582":{},"ENST00000367731":{}}
    with gzip.open(base/"Homo_sapiens.GRCh38.110.gtf.gz","rt") as f:
        for line in f:
            if 'gene_name "DNM3";' not in line: continue
            row=line.split("\t")
            if row[2]!="exon":continue
            fields=dict(re.findall(r'([a-z_]+) "([^"]+)";',row[8]))
            name=fields["transcript_id"]
            if name in tx:
                tx[name][int(fields["exon_number"])]=(int(row[3]),int(row[4]),fields["transcript_version"])
    incl=[tx["ENST00000627582"][k] for k in [16,17,18]]
    skip=[v for v in sorted(tx["ENST00000367731"].values()) if v[:2] in (incl[0][:2],incl[2][:2])]
    assert len(skip)==2 and incl[1][1]-incl[1][0]+1==12
    event=[s.rstrip().split("\t") for s in (base/"original-full/events_SE_strict.ioe").open() if DNM3 in s]
    assert len(event)==1 and event[0][3]=="ENST00000627582" and "ENST00000367731" in event[0][4].split(",")
    return dict(event_id=DNM3,included_transcript="ENST00000627582.3",skipped_transcript="ENST00000367731.5",
                inclusion_exons_16_17_18=incl,skipping_isoform_flanks=skip,denominator=sorted(event[0][4].split(",")))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    root=a.root
    paper,supp=(root/name for name in ["PMC11568790.1.pdf","mmc1.pdf"])
    vals=figure_s1(supp)
    three="KOR+MTW+SMB"
    disjoint={"KOR":121,"MTW":434,"SMB":447,"KOR+MTW":159,"KOR+SMB":187,"MTW+SMB":991,three:38144}
    measured={k:{n:round(sum(t[k][n] for t in vals.values()),2) for n in ["estimate","low","high"]} for k in disjoint}
    marg={s:sum(v for k,v in disjoint.items() if s in k.split("+")) for s in ["KOR","MTW","SMB"]}
    assert marg==dict(KOR=38611,MTW=39728,SMB=39769) and sum(disjoint.values())==40483 and measured[three]["low"]>disjoint[three]
    out=dict(source_sha256={f.name:sha(f) for f in [paper,supp,root/"mmc2.zip"]},
         original_text=dict(event_union=sum(disjoint.values()),population_totals=marg,disjoint_intersections=disjoint,
                            significant_event_incidences={"MTW-SMB":419,"KOR-MTW":515,"KOR-SMB":738}),
         figure1b_log_digitization=figure1b(paper),figure1c_digitized_gene_intersections=figure1c(paper),figure_s1b_f_calibrated_bars=vals,
         total_across_figure_s1_classes=measured,qualification="The plotted class counts and the printed population totals disagree beyond PDF digitization tolerance. The three pair-only text partitions are an algebraic reconstruction from seven published marginal totals.",
         ensembl_dnm3=annotation(root),supplement=supplement(root/"mmc2.zip"))
    (root/"STUDY-PUBLISHED.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
