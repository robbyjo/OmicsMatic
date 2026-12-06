"""Measure network positions, colors and straight paths in the original typeset PDF figures."""
import argparse
from collections import Counter,defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

import pymupdf


def rgb(value):
    return tuple(round(255*x) for x in value) if value is not None else None


def write(path,header,records):
    with path.open("x",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(header);w.writerows(records)


def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def healthy_paths(c):
    return len(c["items"])==4 and all(t[0]=="c" for t in c["items"])


def linear(pdf,inputs,work):
    doc=pymupdf.open(pdf);result=[]
    for page_no in [5,6]:
        per_row=defaultdict(list)
        for mark in doc[page_no-1].get_drawings():
            r=mark["rect"];x=(r.x0+r.x1)/2;y=(r.y0+r.y1)/2
            viz=(20.3<r.width<21.2 and 310<y<610 and mark["type"]=="f" if page_no==5 else
                 8<r.width<9.1 and x>410 and 50<y<330 and mark["type"]=="fs")
            if viz and healthy_paths(mark):
                per_row[round(y,1)].append((x,y,rgb(mark["fill"])))
        for row,sites in enumerate(sorted(per_row.values(),key=lambda v:v[0][1]),1):
            panel=f"P032-fig{3 if page_no==5 else 4}-panel{row}"
            nodes=rows(inputs/panel/"nodes.tsv")
            sites.sort()
            assert len(sites)==len(nodes)
            x0,y0,_=sites[0]
            delta=(sites[-1][0]-x0)/(len(sites)-1)
            error=max(math.hypot(x-x0-i*delta,y-y0) for i,(x,y,_) in enumerate(sites))
            assert error<.1,panel
            def fill_matches(k,observed):
                if page_no==6:return max(abs(221-v) for v in observed)<=2
                # Original node alpha=.6 over the white background.
                original={"Rest maintenance factor":221,"Activation promoter":255,"NS":179,"Not Perturbed":255}[k]
                expected=round(.6*original+.4*255)
                return max(abs(v-expected) for v in observed)<=2
            matches=sum(fill_matches(node["fill"],s[2]) for node,s in zip(nodes,sites))
            result.append(dict(paper_panel=panel,pdf_page=page_no,published_marker_centres=len(sites),
                          native_linear_axis_step_in_pdf_points=delta,max_axis_registration_error_points=error,
                          ordered_node_fill_matches=matches,all_node_fills_match=matches==len(sites),
                          coordinate_scope="Ordered printed positions and fills only. Identity text was excluded."))
    assert len(result)==5
    return result


def liver(pdf,inputs,work):
    with pymupdf.open(pdf) as doc:
        area=pymupdf.Rect(318,58,578,315)
        marks=[z for z in doc[6].get_drawings() if area.contains(z["rect"])]
    palette={(204,204,204):"grey80",(139,0,0):"darkred",(99,184,255):"steelblue1",(0,100,0):"darkgreen"}
    circles=[z for z in marks if z["type"]=="fs" and rgb(z["color"])==(0,0,0) and healthy_paths(z) and rgb(z["fill"]) in palette]
    paths=[z for z in marks if z["type"]=="s" and rgb(z["color"])==(229,229,229) and
           len(z["items"])==99 and all(t[0]=="l" for t in z["items"])]
    centres=[((z["rect"].x0+z["rect"].x1)/2,(z["rect"].y0+z["rect"].y1)/2) for z in circles]
    def nearest(point):
        ds=sorted((math.dist(point,xy),i) for i,xy in enumerate(centres))
        assert ds[0][0]<.01<ds[1][0]
        return ds[0]
    used=set();degrees=Counter();max_endpoint=0.;max_line=0.;edges=[];points=[]
    node=lambda i:f"N{i+1:03d}"
    for n,edge in enumerate(paths,1):
        p0=edge["items"][0][1];p1=edge["items"][-1][2]
        a,src=nearest(p0);b,tgt=nearest(p1)
        max_endpoint=max(max_endpoint,a,b);used.update([src,tgt]);degrees[src]+=1
        edges.append((node(src),node(tgt),float(edge["width"])))
        xy=[p0]+[item[2] for item in edge["items"]]
        for j,point in enumerate(xy):
            t=j/(len(xy)-1)
            predicted=tuple(x+(y-x)*t for x,y in zip(centres[src],centres[tgt]))
            delta=math.dist(point,predicted)
            max_line=max(max_line,delta)
            points.append([n,j+1,point.x,point.y])
    assert len(circles)==len(used)==313 and len(paths)==450 and sorted(degrees.values())==[50]*9
    assert max_line<.01
    out=work/"P100-typeset";out.mkdir()
    write(out/"nodes.tsv",["name","x","y"],[(node(i),x,y) for i,(x,y) in enumerate(centres)])
    write(out/"edges.tsv",["from","to","published_linewidth_pt"],edges)
    write(out/"points.tsv",["edge_id","point","x","y"],points)
    sheet=rows(inputs/"P100-fig4d/nodes.tsv")
    return dict(pdf_page=7,printed_vertices=len(circles),printed_edges=len(paths),worksheet_vertices=len(sheet),
                worksheet_edges=len(rows(inputs/"P100-fig4d/edges.tsv")),published_source_outdegrees=sorted(degrees.values()),
                every_node_has_incident_printed_edge=len(used)==len(centres),max_endpoint_to_circle_centre_points=max_endpoint,
                max_printed_point_to_linear_interpolation_points=max_line,point_count=len(points),
                printed_fills=Counter(palette[rgb(z["fill"])] for z in circles),worksheet_fills=Counter(r["fill"] for r in sheet),
                historical_layout_seed_recovered=False,
                scope="Printed path order and node centers in PDF points. Node identifiers reflect drawing order. The source importance values for the 125 additional printed edges are unavailable.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("refs","inputs","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    p032=a.refs/"PMC11754113.1.pdf";p100=a.refs/"PMC12695644.1.pdf"
    res=dict(software="PyMuPDF "+pymupdf.VersionBind,pdf_sha256=[sha256(x.read_bytes()).hexdigest() for x in (p032,p100)],
             P032=linear(p032,a.inputs,a.out),P100=liver(p100,a.inputs,a.out))
    (a.out/"published-figures.json").write_text(json.dumps(res,indent=2)+"\n")
