"""Decode the published Armenian Figure 5 directed graph from its colored vector branches."""
import argparse
import itertools
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

def endpoints(path):
    coords = [(float(a),float(b)) for a,b in re.findall(r"[ML]\s+([-\d.]+)\s+([-\d.]+)",path)]
    if len(coords)<2:return None
    a,b=max(itertools.combinations(coords,2),key=lambda pair:math.dist(*pair))
    if math.dist(a,b)<8 or abs(a[1]-b[1])<8:return None
    return sorted((a,b),key=lambda p:p[1])

def graph(svg, panel):
    branches=[]
    for el in svg.iter():
        if el.tag.split("}")[-1]!="path" or el.get("fill-rule")!="nonzero" or el.get("fill") in (None,"rgb(0%, 0%, 0%)"):continue
        edge=endpoints(el.get("d",""))
        if edge is None:continue
        if min(p[1] for p in edge)<38 or max(p[1] for p in edge)>226:continue
        left,right=(70,297) if panel=="pooled" else (308,536)
        if min(p[0] for p in edge)<left or max(p[0] for p in edge)>right:continue
        branches.append(edge)
    nodes=[]
    def node(point):
        if not nodes or min(math.dist(point,n) for n in nodes)>1.65:
            nodes.append(point);return len(nodes)-1
        return min(range(len(nodes)),key=lambda i:math.dist(nodes[i],point))
    edges=[(node(a),node(b)) for a,b in branches]
    if len(set(edges))!=len(edges):raise ValueError("Repeated printed branch")
    indegree=[sum(t==v for s,t in edges) for v in range(len(nodes))]
    outdegree=[sum(s==v for s,t in edges) for v in range(len(nodes))]
    leaves=[v for v,n in enumerate(outdegree) if n==0]
    if len(edges)!=36 or len(leaves)!=8 or indegree.count(0)!=1:
        raise ValueError("Unexpected published graph shape "+str((panel,len(edges),len(nodes),len(leaves),indegree.count(0))))
    # Read labels at the tips in the actual article. Mbuti and the target have nearly the same abscissa and distinct vertical positions.
    mbuti=min(leaves,key=lambda v:nodes[v][1]); target=max(leaves,key=lambda v:nodes[v][1])
    names={mbuti:"Mbuti",target:"Armenian"}
    rest=sorted(set(leaves)-{mbuti,target},key=lambda v:nodes[v][0])
    names.update(zip(rest,["CHG","Lebanon_IA","Levant_N","Armenia_LBA","Anatolia_N","EHG"]))
    layers=[]
    for v in sorted(range(len(nodes)),key=lambda i:nodes[i][1]):
        if not layers or nodes[v][1]-min(nodes[a][1] for a in layers[-1])>2:layers.append([])
        layers[-1].append(v)
    for i,layer in enumerate(layers):
        for j,v in enumerate(sorted(layer,key=lambda v:nodes[v][0])):
            if v not in names:names[v]="anc_{:02d}_{:02d}".format(i,j)
    return [(names[a],names[b]) for a,b in edges],dict(vertices=len(nodes),edges=len(edges),admixture_nodes=indegree.count(2),tips=sorted(names[v] for v in leaves))

def write_edges(file,edges):
    file.write_text("from\tto\n"+"".join(a+"\t"+b+"\n" for a,b in sorted(edges)))

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--svg",required=True,type=Path);ap.add_argument("--out",required=True,type=Path);a=ap.parse_args()
    a.out.mkdir(exist_ok=True,parents=True);original=ET.parse(a.svg).getroot()
    A,dimA=graph(original,"pooled");B,dimB=graph(original,"eastern")
    if set(A)!=set(B) or dimA!=dimB:raise ValueError("Two independently printed figure panels have different directed edges")
    write_edges(a.out/"figure5.tsv",A)
    # Scaffold S27 precedes the terminal mixture. Remove that node and its two population-specific side branches.
    parents={t:[x for x,y in A if y==t] for t in set(y for x,y in A)}
    leaf_stem,=parents["Armenian"]
    strip=set([leaf_stem,"Armenian"])
    base=[(x,y) for x,y in A if x not in strip and y not in strip]
    for tip in ("Lebanon_IA","Armenia_LBA"):
        p,=parents[tip]
        if sum(x==p for x,y in base)!=1:raise ValueError("Scaffold terminal stem inconsistent")
        # In the published model these two stems are admixture nodes; they retain both incoming proportions in S27.
    write_edges(a.out/"scaffold.tsv",base)
    result=dict(figure5_A=dimA,figure5_B=dimB,same_ordered_branch_set=True,scaffold_edges=len(base))
    (a.out/"topology.json").write_text(json.dumps(result,indent=2)+"\n"); print(json.dumps(result))
