"""Prepare five de-identified plotting topologies and one observational liver network."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

from openpyxl import load_workbook

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"igraph"))
from p032_compare import sections

NODES=["name","fill","size","label","font","label_size"]
EDGES=["from","to","weight","colour_value","linetype"]


def write(path,header,rows):
    with path.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header);w.writerows(rows)


def p032(refs,work):
    rows=[]
    for panel,ee,vv in sections(refs):
        edges=ee[1:]; n=None if vv is None else vv[1:]
        order=([a[0] for a in n] if n else list(dict.fromkeys([e[0] for e in edges]+[e[1] for e in edges])))
        lookup={s:f"V{i+1:03d}" for i,s in enumerate(order)}
        assert len(lookup)==len(order)
        fills={x[0]:x[1] for x in n} if n else {}
        nodes=[[lookup[k],fills.get(k,"#DDDDDD"),11,lookup[k],1,3] for k in order]
        plotted=[[lookup[e[0]],lookup[e[1]],e[3],e[2],e[4] if n is None else "solid"] for e in edges]
        d=work/("P032-"+panel); d.mkdir()
        write(d/"nodes.tsv",NODES,nodes);write(d/"edges.tsv",EDGES,plotted)
        style="p032-fig3" if n is not None else "p032-fig4"
        rows.append(dict(panel=d.name,style=style,nodes=len(nodes),edges=len(plotted),linear=True,
                         widths_missing=sum(e[2] in ["NA","\\N",""] for e in plotted),
                         widths_infinite=sum(e[2]=="Inf" for e in plotted)))
    return rows


def p100(refs,work):
    book=load_workbook(refs/"41588_2025_2407_MOESM8_ESM.xlsx",read_only=True,data_only=True)
    try:
        sheet=book["Fig. 4d"].values
        assert next(sheet)==("TF","target","importance","names","logfoldchanges","pvals_adj")
        records=list(sheet)
    finally:book.close()
    tf_order=list(dict.fromkeys(r[0] for r in records))
    expr={}
    for tf,target,importance,name,fold,adj in records:
        assert name==target and all(math.isfinite(x) for x in [importance,fold,adj])
        assert target not in expr or expr[target]==(fold,adj)
        expr[target]=(fold,adj)
    order=list(dict.fromkeys(tf_order+list(expr)))
    d=work/"P100-fig4d";d.mkdir()
    source_nodes=[];nodes=[]
    selected=[k for k in order if k not in tf_order and expr[k][1]<=0.01 and expr[k][0]!=0.1]
    minfold=min(abs(expr[k][0]) for k in selected);maxfold=max(abs(expr[k][0]) for k in selected)
    for k in order:
        is_tf=k in tf_order;fold,adj=expr.get(k,(None,None))
        if k in selected:
            fill="steelblue1" if fold>0.1 else "darkgreen"
            size=2.0+(abs(fold)-minfold)/(maxfold-minfold)*2.5 if maxfold!=minfold else 3.25
        else:fill,size=("darkred",6) if is_tf else ("grey80",1.5)
        label=k if is_tf or (adj is not None and adj<=0.01 and abs(fold)>=0.6) else ""
        nodes.append([k,fill,format(size,".17g"),label,2 if is_tf else 4,1 if is_tf else .6])
        source_nodes.append([k,str(is_tf).lower(),"NA" if fold is None else format(fold,".17g"),
                             "NA" if adj is None else format(adj,".17g")])
    edges=[[s,t,format(w,".17g"),"NA","solid"] for s,t,w,*_ in records]
    write(d/"nodes.tsv",NODES,nodes);write(d/"edges.tsv",EDGES,edges)
    write(d/"source-nodes.tsv",["name","is_source","logfoldchanges","pvals_adj"],source_nodes)
    assert (len(edges),len(nodes),len(tf_order),len(expr))==(325,197,9,189)
    return dict(panel=d.name,style="p100-fig4d",nodes=len(nodes),edges=len(edges),linear=False,
                labelled_nodes=sum(bool(n[3]) for n in nodes),fill_counts=Counter(r[1] for r in nodes),
                vertex_attributes_from_published_targets=len(expr),source_only_without_expression_attrs=len(order)-len(expr))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,mode=0o700,exist_ok=False)
    result=p032(a.refs,a.out)+[p100(a.refs,a.out)]
    (a.out/"panels.json").write_text(json.dumps(result,indent=2)+"\n")
