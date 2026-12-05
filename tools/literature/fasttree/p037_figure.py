"""Recover the published P037 Figure 4a marker tree from the article's vector graphics."""
import argparse
import hashlib
import io
import itertools
import json
from pathlib import Path
import statistics
import urllib.request

import pdfplumber

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10764277.1/PMC10764277.1.pdf"
PDF_SHA = "f36b4b204e92f9a96d591e37fb7823a40823b7c4e86132c51ccdef3100168e56"
ISOLATES = {"Bg131","Bg2H3","Bg2C6","BgF5_2","BgD5_2","BgG5_1"}


def recover(content):
    if hashlib.sha256(content).hexdigest()!=PDF_SHA:
        raise ValueError("The article PDF differs from the selected version")
    with pdfplumber.open(io.BytesIO(content)) as document:
        page=document.pages[5]
        all_lines=[tuple(round(l[k],3) for k in ("x0","x1","top","bottom")) for l in page.lines]
        characters=page.chars
    strokes={l for l in all_lines if 58<=l[0]<=l[1]<=99 and 127<=l[2]<=l[3]<=247}
    # Each bifurcation has two adjacent vertical strokes at a common x, even when the plotted
    # horizontal parent edge meets away from their midpoint. Allow for subpoint PDF rounding.
    vertical={}
    for left,right,top,bottom in sorted(strokes):
        if left==right and top<bottom:
            vertical.setdefault(left,[]).append((top,bottom))
    assert len(vertical)==16 and all(len(v)==2 and abs(v[0][1]-v[1][0])<=0.002 for v in vertical.values())
    root=min(vertical)
    horizontal=[l for l in sorted(strokes) if l[2]==l[3] and l[:2]!=(root,root)]
    assert len(horizontal)==32
    terminal=[]
    for left,right,y,_ in horizontal:
        if left!=right and any(abs(x-right)<0.04 and segs[0][0]+0.1<y<segs[-1][1]-0.1 for x,segs in vertical.items()):
            continue
        chars=sorted((c for c in characters if 109<=c["x0"] and c["x1"]<142
                      and abs((c["top"]+c["bottom"])/2-y)<1.9),key=lambda c:c["x0"])
        text="".join(c["text"] for c in chars).replace(" ","")
        if text.startswith("MAGBg") or text in ISOLATES:
            terminal.append((y,text.removeprefix("MAG")))
    vertical_tip_order=sorted(terminal)
    assert len(terminal)==17 and len(set(n for _,n in terminal))==17
    labels=dict(terminal)
    ticks=sorted({l[0] for l in all_lines if l[0]==l[1] and 264<l[2]<266 and 267<l[3]<268 and 58<l[0]<99})
    # The scale is drawn twice, displaced by at most a thousandth of a PDF point.
    groups=[]
    for x in ticks:
        if groups and x-groups[-1][-1]<0.003:groups[-1].append(x)
        else:groups.append([x])
    ticks=[statistics.mean(g) for g in groups]
    assert len(ticks)==3 and abs(ticks[1]-(ticks[0]+ticks[2])/2)<0.002
    units_per_point=0.05/(ticks[2]-ticks[0])
    edges={x:[] for x in vertical}
    for left,right,y,_ in horizontal:
        parents=[x for x,segs in vertical.items() if abs(x-left)<0.04 and
                 min(abs(y-segs[0][0]),abs(y-segs[-1][1]))<0.10]
        assert len(parents)==1,(left,right,y,parents)
        if y in labels:
            target=labels[y]
        else:
            children=[x for x,segs in vertical.items() if abs(x-right)<0.04 and segs[0][0]<y<segs[-1][1]]
            assert len(children)==1,(right,y,children)
            target=children[0]
        edges[parents[0]].append((target,(right-left)*units_per_point,y))
    assert all(len(c)==2 for c in edges.values())
    paths={}
    def visit(node,ancestors):
        if isinstance(node,str):
            paths[node]=ancestors
            return node
        return "("+",".join(visit(ch,ancestors+[(ch,length)]) for ch,length,_ in sorted(edges[node],key=lambda c:c[2]))+")"
    topology=visit(root,[])
    assert len(paths)==17
    def reduced(node):
        if isinstance(node,str):return node if node in ISOLATES else None
        parts=[reduced(ch) for ch,_,y in sorted(edges[node],key=lambda c:c[2])]
        parts=[item for item in parts if item]
        return "("+",".join(parts)+")" if len(parts)==2 else next(iter(parts),None)
    projected=reduced(root)
    distance_rows=[]
    for a,b in itertools.combinations((n for _,n in vertical_tip_order),2):
        first=dict(paths[a]);second=dict(paths[b])
        distance=sum(first[x] for x in first.keys()-second.keys())+sum(second[x] for x in second.keys()-first.keys())
        distance_rows.append(dict(a=a,b=b,displayed_distance=round(distance,7)))
    return dict(source=SOURCE,pdf_sha256=PDF_SHA,pdf_page=6,printed_page=162,panel="Figure 4a",
                displayed_tips=17,internals=len(edges),drawn_branches=len(horizontal),tip_order=[n for _,n in vertical_tip_order],
                scale_ticks_pdf_points=ticks,scale_tick_labels=[0,0.025,0.05],
                displayed_rooted_topology=topology+";",cultured_isolate_projection=projected+";",
                distances=distance_rows,
                scope="Patristic distances estimated from the displayed vector strokes and scale ticks. Two drawn terminal edges have zero horizontal extent. The published panel omits the outgroup and does not print bootstrap supports or original machine branch lengths.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf",type=Path,help="Use the exact deposited PDF instead of downloading it")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.pdf:
        content=a.pdf.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE,timeout=90) as response:content=response.read()
    result=recover(content)
    with a.out.open("x",encoding="utf8",newline="\n") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
