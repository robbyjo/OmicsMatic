from pathlib import Path
import zipfile,xml.etree.ElementTree as E,re,posixpath
NS='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
RID='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'
def workbook(file):
 z=zipfile.ZipFile(file)
 links={r.get('Id'):r.get('Target') for r in E.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
 ss=[''.join(x.itertext()) for x in E.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
 output={}
 for sheet in E.fromstring(z.read('xl/workbook.xml')).iter(NS+'sheet'):
  name=sheet.get('name');path=links[sheet.get(RID)]
  path=path.lstrip('/') if path.startswith('/') else posixpath.normpath('xl/'+path)
  tab=E.fromstring(z.read(path));arr=[]
  for row in tab.iter(NS+'row'):
   cells={}
   for c in row:
    col=re.match('[A-Z]+',c.get('r')).group();v=c.findtext(NS+'v')
    if c.get('t')=='inlineStr':v=''.join(c.itertext())
    if v is not None:cells[col]=ss[int(v)] if c.get('t')=='s' else v
   if cells:arr.append((int(row.get('r')),cells))
  output[name]=arr
 return output

import argparse
import csv
import io
import json
import math
import statistics
import pymupdf

LIPIDS={"HDL":"30760","LDL":"30780","triglycerides":"30870"}


def load_table(root,kind):
    z=zipfile.ZipFile(root/("RareEffect_h2.zip" if kind=="h2" else "RareEffect_effect_size.zip"))
    name=next(n for n in z.namelist() if "continuous" in n)
    with z.open(name) as f:
        return list(csv.DictReader(io.TextIOWrapper(f),delimiter="\t"))


def lipid_h2(root,wb,doc):
    deposit={(r["pheno"],r["gene"]):float(r["signed_h2"]) for r in load_table(root,"h2")}
    panels={k:[] for k in LIPIDS}
    for i,v in wb["STable 18"]:
        if v.get("A","").startswith("("):
            lipid={"A":"HDL","B":"LDL","C":"triglycerides"}[v["A"][1]]
        if "D" in v and re.fullmatch("[0-9Ee.+-]+",v.get("C","")):
            panels[lipid].append((v["A"],float(v["B"]),float(v["C"]),float(v["F"])))
    d=doc[2].get_drawings()
    config={"HDL":(163,216,217,221,.02,223,227,40),"LDL":(2,82,83,89,.06,91,94,60),
            "triglycerides":(95,151,152,156,.016,158,162,40)}
    result={}
    for lipid,lines in panels.items():
        assert len(lines)==100
        trait=LIPIDS[lipid]
        pstart,pend,tlo,thi,dy,tleft,tright,dx=config[lipid]
        yzero=d[pstart]["rect"].y1
        scale=(d[tlo]["rect"].y1-d[thi]["rect"].y1)/dy
        xzero=d[tleft]["rect"].x0
        rankscale=(d[tright]["rect"].x0-xzero)/dx
        plot={}
        for rec in d[pstart+1:pend]:
            if rec["type"] not in ("f","fs"):continue
            a=rec["rect"]; rank=((a.x0+a.x1)/2-xzero)/rankscale
            assert abs(rank-round(rank))<.02 and round(rank) not in plot,(lipid,rank)
            plot[round(rank)]=(yzero-(a.y0+a.y1)/2)/scale
        selected=[(g,p,un,pr) for g,p,un,pr in sorted(lines,key=lambda x:x[1]) if p<2.5e-6]
        ties=sum(a[1]==b[1] for a,b in zip(selected,selected[1:]))
        joined=[(g,un,pr,deposit[(trait,g)]) for g,p,un,pr in lines if (trait,g) in deposit]
        figure_joined=[]
        for rank,sv in plot.items():
            if 1<=rank<=len(selected):
                gene=selected[rank-1][0]
                if (trait,gene) in deposit:
                    value=deposit[(trait,gene)]
                    figure_joined.append(dict(rank=rank,gene=gene,signed_h2=value,plotted=sv,
                                              axis_distance_points=abs(sv-value)*scale))
        phenotype_archive={g:v for (t,g),v in deposit.items() if t==trait}
        edges={g:sorted((abs(v-py)*scale,k) for k,py in plot.items() if abs(v-py)*scale<=.02) for g,v in phenotype_archive.items()}
        matching=maximum_matching(edges)
        result[lipid]=dict(unordered_signed_value_matches_within_0_02_pdf_points=len(matching),
            archived_genes_with_multiple_possible_points=sum(len(e)>1 for e in edges.values()),
            unmatched_signed_values=sorted(set(phenotype_archive)-set(matching)),
            top100_p_lt_2_5e_6=len(selected),p_ties_among_selected=ties,archive_genes_at_trait=sum(k[0]==trait for k in deposit),
            matched_top100=len(joined),signed_magnitude_agrees_unpruned=sum(abs(abs(h)-u)<1e-12 for g,u,v,h in joined),
            maximum_unpruned_difference=max(abs(abs(h)-u) for g,u,v,h in joined),figure_points=len(plot),
            plotted_and_rank_matched=len(figure_joined),plot_values_within_0_1_pdf_point=sum(i["axis_distance_points"]<.1 for i in figure_joined),
            maximum_pdf_distance=max(i["axis_distance_points"] for i in figure_joined),
            largest_mismatches=[r for r in sorted(figure_joined,key=lambda x:-x["axis_distance_points"])[:3] if r["axis_distance_points"]>.1],
            signed_examples=figure_joined[:3],p_to_magnitude_pearson=statistics.correlation([-math.log10(max(p,1e-323)) for g,p,u,pr in selected if (trait,g) in deposit],
                 [abs(deposit[(trait,g)]) for g,p,u,pr in selected if (trait,g) in deposit]))
    return result


def maximum_matching(edges):
    # Augmenting paths ensure a rendered marker is assigned to at most one deposited effect.
    assigned={}
    def visit(id_,seen):
        for cost,k in edges[id_]:
            if k in seen:continue
            seen.add(k)
            if k not in assigned or visit(assigned[k],seen):
                assigned[k]=id_
                return True
        return False
    for id_ in sorted(edges,key=lambda k:len(edges[k])):
        visit(id_,set())
    return {id_:k for k,id_ in assigned.items()}


def variants(root,doc):
    rows=load_table(root,"effect")
    d=doc[3].get_drawings()
    configs={"APOC3":([2,3,4],17,35,8,12,.4,38,43,116830500,116833000,14),
              "SLC12A3":([50,51,52],64,320,57,59,.1,323,327,56870000,56910000,61)}
    results={}
    for gene,(sent,start,stop,zero,high,range_,first,last,p0,p1,sx) in configs.items():
        group=[r for r in rows if r["pheno"]=="30760" and r["gene"]==gene]
        y0=d[zero]["rect"].y1;sy=(y0-d[high]["rect"].y1)/range_
        x0=d[first]["rect"].x0; xstep=(d[last]["rect"].x0-x0)/(p1-p0)
        marks=[]
        for i in sent+list(range(start,stop)):
            r=d[i];a=r["rect"]
            if r["type"] not in ["f","fs"] or r["fill"] is None or not 0<a.width<=4 or not 0<a.height<=5: continue
            marks.append(((a.x0+a.x1)/2,(a.y0+a.y1)/2))
        edges={}
        for r in group:
            mid=r["variant"];beta=float(r["beta"])
            if mid.endswith("_UR"):
                x=d[sx+["lof_UR","mis_UR","syn_UR"].index(mid)]["rect"].x0
            else:x=x0+(int(mid.split(":")[1])-p0)*xstep
            y=y0-beta*sy
            candidates=[(max(abs(mx-x),abs(my-y)),i) for i,(mx,my) in enumerate(marks) if abs(mx-x)<=.8 and abs(my-y)<=.8]
            edges[mid]=sorted(candidates)
        matched=maximum_matching(edges)
        results[gene]=dict(archive_markers=len(group),positive=sum(float(r["beta"])>0 for r in group),
            negative=sum(float(r["beta"])<0 for r in group),zero=sum(float(r["beta"])==0 for r in group),
            plot_markers=len(marks),one_to_one_matches_within_0_8_pdf_points=len(matched),
            potentially_ambiguous_deposited_rows=sum(len(e)>1 for e in edges.values()),
            unmatched_deposited_markers=sorted(set(edges)-matched.keys()),unmatched_rendered_markers=len(marks)-len(matched))
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description="Match P141’s actual vector figure coordinates to the two released numerical archives.")
    p.add_argument("root",type=Path)
    r=p.parse_args().root
    wb=workbook(next(r.glob("*MOESM4*.xlsx")))
    doc=pymupdf.open(r/"PMC13553284.1.pdf")
    result=dict(source="Article PDF pp. 2383–2384. P values and ranked top-100 sets from Supplementary Table 18; independent numerical weights from Zenodo.",
        figure2=lipid_h2(r,wb,doc),figure3=variants(r,doc))
    (r/"STUDY-FIGURES.json").write_text(json.dumps(result,indent=2)+"\n")
