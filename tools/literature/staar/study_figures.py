"""Calibrate P154's published vector figures against their labeled ticks and independent supplementary counts."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import pymupdf
from study_tables import dump, worksheets

PDF = "bde461d73e2cd85fb0950440cb64698f659d1cd5925d4e93a452afce6844002d"
METHODS = ["Burden/SKAT","Monti","STAAR","DeepRVAT"]
COLORS = [(0.031,0.318,0.612),(0.271,0.545,0.455),(0.902,0.671,0.008),(0.478,0.161,0.38)]
GROUPS = {"trained":["Blood count","Bone and joint","Hormonal","Lipids","Liver","Physical measures","Renal"],
          "held_out":["Bone and joint","Diabetes","Liver","Physical measures","Renal"]}
BARS = {"trained":(10,18,96,98,200,88,93,125),"held_out":(185,193,252,256,80,245,249,20)}
CURVES = {"trained":(121,144,149,500,139,142,300,499),"held_out":(259,282,285,150,277,280,75,149)}


def color(value):
    return tuple(round(channel,3) for channel in value or [])


def scale(position,base,end,max_value):
    return (position-base)/(end-base)*max_value


def grid(value):
    integer=round(value)
    if abs(value-integer)>0.045:
        raise ValueError("Published coordinate is ambiguous on the integer scale: "+str(value))
    return integer


def bars(paths, cohort):
    first,grouped,a,b,upper,c,d,category_upper=BARS[cohort]
    output={}
    for i,method in enumerate(METHODS):
        def count(seq,tick0,tickN,top):
            bar=paths[seq]
            assert color(bar["fill"])==COLORS[i]
            return grid(scale(bar["rect"].y0,paths[tick0]["rect"].y0,paths[tickN]["rect"].y0,top))
        groups=GROUPS[cohort]
        totals={name:count(grouped+2*(i*len(groups)+j),c,d,category_upper) for j,name in enumerate(groups)}
        total=count(first+2*i,a,b,upper)
        assert sum(totals.values())==total
        output[method]=dict(total=total,by_group=totals)
    return output


def curves(paths,cohort):
    start,x0,x1,xmax,y0,y1,ymax,last=CURVES[cohort]
    output={};long=[]
    for i,method in enumerate(METHODS):
        points={}
        ends=[]
        for part in range(2):
            path=paths[start+i+part*4]
            assert color(path["color"])==COLORS[i]
            ranks=set()
            for line in path["items"]:
                if line[0]!="l":raise ValueError("Unexpected figure path")
                for pt in line[1:3]:
                    rank=grid(scale(pt.x,paths[x0]["rect"].x0,paths[x1]["rect"].x0,xmax))
                    n=grid(scale(pt.y,paths[y0]["rect"].y0,paths[y1]["rect"].y0,ymax))
                    points[rank]=max(n,points.get(rank,0))
                    ranks.add(rank)
            ends.append(max(ranks))
        assert sorted(points)==list(range(1,last+1))
        for j in range(1,last+1):
            replicated=points[j]-points.get(j-1,0)
            if replicated not in (0,1):raise ValueError("Invalid cumulative count")
            long.append(dict(cohort=cohort,method=method,rank=j,cumulative_replications=points[j],replicated=replicated,
                             significant=j<=ends[0]))
        output[method]=dict(significant_rank=ends[0],replicated_at_significant_rank=points[ends[0]],
                            visible_ranks=last,replicated_at_last_visible_rank=points[last])
    return output,long


def binary(page,source):
    paths={p["seqno"]:p for p in page.get_drawings()}
    # Use the purple series as a complete prevalence key. Its 63 distinct x positions have the
    # same strictly ordered case counts as S4. Repeated x positions across methods match exactly.
    all_cases = sorted((int(r["D"].split("/")[0]),r["A"]) for r in source[1:] if r["I"]=="Binary")
    points=defaultdict(list)
    for seq,p in paths.items():
        rect=p["rect"]
        if 80<=seq<=374 and 1.8<rect.width<2.0 and color(p["fill"]) in COLORS:
            points[color(p["fill"])].append(((rect.x0+rect.x1)/2,(rect.y0+rect.y1)/2))
    axis_x={x:(cases,trait) for (x,_),(cases,trait) in zip(sorted(points[COLORS[3]]),all_cases)}
    assert len(set(n for n,_ in all_cases))==len(axis_x)==len(all_cases)==63
    xzero=paths[384]["rect"].x0
    xforty=paths[388]["rect"].x0
    max_error=max(abs(scale(x,xzero,xforty,0.4)-cases/161822) for x,(cases,_) in axis_x.items())
    assert max_error<0.00018
    def calculated(y):
        return 10**scale(y,paths[378]["rect"].y0,paths[382]["rect"].y0,4)
    records=[]
    # Conservative geometric margin incorporating placement of the point and two tick marks.
    margin=0.04
    for x,y in points[COLORS[2]]:
        cases,trait=axis_x[x]
        if abs(y-paths[376]["rect"].y1)<margin:
            center=lo=hi=0
        else:
            center=calculated(y);lo=math.ceil(calculated(y+margin));hi=math.floor(calculated(y-margin))
            if not lo<=hi:raise ValueError("Unresolvable figure geometry")
        rows=dict(trait=trait,cases=cases,plotted_prevalence=scale(x,xzero,xforty,0.4),
                  central_discovery_count=round(center),minimum_compatible_integer=lo,maximum_compatible_integer=hi)
        records.append(rows)
    assert len(records)==len({r["trait"] for r in records})==38
    return records,dict(plotted_STAAR_markers=len(records),tabulated_binary_traits=63,unplotted_traits=63-len(records),
        unambiguous_integer_counts=sum(r["minimum_compatible_integer"]==r["maximum_compatible_integer"] for r in records),
        PDF_position_margin_points=margin,max_abs_plotted_prevalence_vs_cases_over_161822=max_error,
        markers_with_at_least_1000_discoveries=sum(r["minimum_compatible_integer"]>=1000 for r in records),
        largest_count_range=[max(r["minimum_compatible_integer"] for r in records),max(r["maximum_compatible_integer"] for r in records)])


def main(a):
    with a.pdf.open("rb") as source:assert hashlib.file_digest(source,"sha256").hexdigest()==PDF
    book={s.split("|")[0].strip():rows for s,rows in worksheets(a.workbook.read_bytes())}
    traits={r["A"]:r for r in book["Table S4"][1:]}
    published=book["Table S6"][1:]
    d=pymupdf.open(a.pdf)
    paths={p["seqno"]:p for p in d[3].get_drawings()}
    scope={};all_ranks=[]
    for cohort in GROUPS:
        counts=bars(paths,cohort);trajectory,long=curves(paths,cohort);all_ranks+=long
        source=[r for r in published if traits[r["A"]]["F"]==("1" if cohort=="trained" else "0")]
        assert counts["DeepRVAT"]["total"]==len(source) and counts["DeepRVAT"]["by_group"]==dict(Counter(traits[r["A"]]["H"] for r in source))
        replication_traits={r["A"] for r in book["Table S7"][1:]}
        matched=sorted((r for r in source if r["A"] in replication_traits),key=lambda r:float(r["D"]))
        prefix=[r for r in long if r["method"]=="DeepRVAT" and r["significant"]]
        matched_flags=[int(r["F"]) for r in matched]
        same=sum(x["replicated"]==y for x,y in zip(prefix,matched_flags))
        assert len(prefix)==len(matched_flags)==same, "DeepRVAT rank verification failed"
        scope[cohort]=dict(discoveries=counts,replication=trajectory,DeepRVAT_S6_comparison=dict(
            significant_ranks_in_figure=len(prefix),S6_rows_with_trait_in_S7=len(matched),same_rank_flags=same))
    binary_rows,binary_stats=binary(d[6],book["Table S4"])
    a.out.mkdir(exist_ok=True,parents=True)
    dump(a.out/"figure2-replication-ranks.tsv",list(all_ranks[0]),all_ranks)
    dump(a.out/"figure4c-STAAR-binary.tsv",list(binary_rows[0]),binary_rows)
    receipt=dict(status="PASS",source_PDF_sha256=PDF,quantitative=scope,binary=binary_stats,finite_rank_observations=len(all_ranks))
    (a.out/"STUDY-FIGURES.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["pdf","workbook","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
