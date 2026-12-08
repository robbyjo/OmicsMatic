"""Check the rendered Fig. 2h score colors and cross-check the two released expression tables."""
import argparse
from io import BytesIO
import json
from pathlib import Path
from statistics import mean
from zipfile import ZipFile
import pymupdf

from study_inputs import rows


def verify(stage):
    refs=stage/"refs"
    with pymupdf.open(next(refs.glob("PMC*.pdf"))) as doc:
        page=doc[3]
        labels=page.get_text("words")
        assert {"0.090","0.087","0.084","0.081"} <= {w[4] for w in labels if 209<w[0]<211}
        ticks=sorted({round(d["rect"].y0,4) for d in page.get_drawings()
                     if abs(d["rect"].x0-225.0849)<.01 and abs(d["rect"].width-1.587)<.01
                     and 227<d["rect"].y0<258})
        assert len(ticks)==4
        pix=page.get_pixmap(matrix=pymupdf.Matrix(8,8),clip=pymupdf.Rect(224,220,318,270))
        def color(x,y):return pix.pixel(int(x*8)-pix.x,int(y*8)-pix.y)
        vals=[]
        for i in range(8):
            actual=color(256+7.1*i,236)
            ygrid=[p/8 for p in range(1805,2134)]
            diff=[sum((a-b)**2 for a,b in zip(actual,color(228,y))) for y in ygrid]
            near=mean(y for y,d in zip(ygrid,diff) if d==min(diff))
            vals.append(.090-(near-ticks[0])*.009/(ticks[-1]-ticks[0]))
    with ZipFile(next(refs.glob("*MOESM6_ESM.xlsx"))) as book:
        sheet=[r for _,r in rows(book,6)][2:10]
    literal=[float(r["B"]) for r in sheet]
    sensitivity=[v/10 if v>.7 else v for v in literal]
    color_errors=[abs(a-b) for a,b in zip(vals,sensitivity)]
    assert max(color_errors)<.00020
    with ZipFile(next(refs.glob("*MOESM3_*.zip"))) as outer:
        with ZipFile(BytesIO(outer.read(next(n for n in outer.namelist() if "SupplData_3_" in n)))) as z:
            supplement=list(rows(z,1))
    with ZipFile(next(refs.glob("*MOESM13_ESM.xlsx"))) as z:
        extended=list(rows(z,4))
    keys={v:k for k,v in supplement[0][1].items()}
    mapping={c:keys["MeanExp_"+v.split("(")[0].replace("_","")] for c,v in extended[1][1].items()}
    d={r["A"]:r for _,r in supplement[1:]}; errors=[]; missing=[]
    for _,r in extended[2:]:
        if r["A"] not in d:
            missing.append(r["A"]);continue
        for src,dest in mapping.items():
            errors.append(abs(float(r[src])-float(d[r["A"]][dest])))
    correction=dict(mapping)
    correction.update(C=keys["MeanExp_WM3"],D=keys["MeanExp_WM4"],E=keys["MeanExp_WM2"])
    crossmax=max(abs(float(r[col])-float(d[r["A"]][dst])) for _,r in extended[2:] if r["A"] in d for col,dst in correction.items())
    assert crossmax<5.1e-7
    figmax=max(abs(float(r[col])-float(d[r["A"]][keys["MeanExp_"+label]])) for r in sheet
               for col,label in (("C","WM1"),("D","WM4"),("E","WM2")))
    assert figmax<1e-12
    candidates=(stage/"analysis"/"F2h"/"senders-figure-mapped.txt")
    verified=[r["A"] for _,r in supplement[1:] if float(r[keys["MeanExp_WM4"]])>0 or float(r[keys["MeanExp_WM2"]])>0]
    candidates.write_text("".join(x+"\n" for x in dict.fromkeys(verified)))
    assert len(mapping)==12 and len(extended[2:])==7197 and len(errors)==(len(extended[2:])-len(missing))*12
    out=dict(status="PASS_WITH_LITERAL_SOURCE_DISCREPANCY",render_backend=pymupdf.__version__,
        figure_page=4,score_cells=8,
        literal_entries_on_plotted_scale=2,literal_entries_tenfold_higher_than_plotted=6,
        max_abs_score_vs_color_literal=max(abs(a-b) for a,b in zip(vals,literal)),
        max_abs_score_vs_color_conditional_decimal_sensitivity=max(color_errors),
        color_method="8x RGB raster of original PDF, eight cell-centre colors interpolated on the original legend at its four vector tick positions. Reported worksheet values remain intact.",
        worksheet_expression_rechecks=dict(supplement_symbols=len(d),nonempty_extended_gene_rows=len(extended[2:]),unmatched_extended_rows=len(missing),unmatched_unique_labels=len(set(missing)),astrocyte_subclusters=len(mapping),values=len(errors),max_abs_difference_under_literal_headers=max(errors),maximum_difference_after_three_column_mapping=crossmax,
            ED4_to_supplement_mean_headers={"WM2":"WM3","WM3":"WM4","WM4":"WM2"},fig2h_three_groups_eight_genes_max_difference_after_mapping=figmax),
        reporting_summary="MOESM2 page 1 data-analysis list names NicheNet without a version; custom code attribution is lipidomics.")
    (stage/"STUDY-FIGURE.json").write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);verify(p.parse_args().stage)
