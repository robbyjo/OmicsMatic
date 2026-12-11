"""Independently read the released P011 joint DeStruct breakpoints and read/cell support."""
import argparse
import ast
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile
import xml.etree.ElementTree as ET


SAMPLES = ("T0", "2month_DMSO", "1month_sgFANCM", "2month_RP2119")
SPECIAL = {"6", "8", "13"}
CANONICAL = {str(i) for i in range(1, 23)} | {"X", "Y"}
PREFIX = "mmej-ecdna-paper-repo/"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_table(data, sep=","):
    return csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter=sep)


def read_breakpoints(tar):
    b = tar.extractfile(PREFIX + "data/COLO320DM__destruct_breakpoints.tsv").read()
    mapping, total = {}, 0
    for row in read_table(b, "\t"):
        total += 1
        chrom = (row["chromosome_1"], row["chromosome_2"])
        if not set(chrom) <= CANONICAL:
            continue
        idx = int(row["prediction_id"])
        if idx in mapping:
            raise ValueError("Duplicate canonical breakpoint")
        mapping[idx] = (*chrom, int(row["position_1"]), int(row["position_2"]), row["type"],
                        int(row["num_reads"]), int(row["num_unique_reads"]))
    return mapping, total, sha(b)


def read_support(tar, canonical):
    compressed = tar.extractfile(PREFIX + "data/COLO320DM-destruct-reads-cells.csv.gz").read()
    seen, counts = set(), defaultdict(Counter)
    distinct_cells = {s: set() for s in SAMPLES}
    used, total = 0, 0
    with gzip.GzipFile(fileobj=io.BytesIO(compressed)) as gz:
        for row in csv.DictReader(io.TextIOWrapper(gz, encoding="utf-8", newline="")):
            total += 1
            comment = row["comment"]
            if comment in seen:
                continue
            seen.add(comment)
            idx = int(row["prediction_id"])
            if idx not in canonical:
                continue
            lib = row["library"]
            if not lib.startswith("COLO320DM_") or lib[10:] not in SAMPLES:
                raise ValueError("Unknown P011 library")
            sample = lib[10:]
            counts[idx][sample] += 1
            distinct_cells[sample].add(row["cell_id"])
            used += 1
    meta = dict(raw_rows=total, distinct_comments=len(seen), canonical_support_rows=used,
                unique_canonical_cells={s:len(v) for s,v in distinct_cells.items()},
                source_sha256=sha(compressed))
    return counts, meta


def parameters(tar):
    code = tar.extractfile(PREFIX + "scripts/make_figures.py").read()
    expr = next(stmt for stmt in ast.parse(code).body if isinstance(stmt, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "ENDSEQ_REGIONS" for t in stmt.targets))
    fragile = ast.literal_eval(expr.value.args[0])
    bins = list(read_table(tar.extractfile(PREFIX + "data/10kb_bin_info.csv").read()))
    amplicons = []
    for locus in sorted(set(row["amplicon_id"] for row in bins)):
        m = re.fullmatch(r"(\w+):(\d+)-(\d+)", locus)
        amplicons.append((m[1], int(m[2]), int(m[3])))
    selected = [r for r in bins if r["chr"]=="8" and int(r["start"])<130280001]
    return amplicons, fragile, (min(int(r["start"]) for r in selected), max(int(r["end"]) for r in selected))


def bar_layers(tar, name, axes_id):
    data = tar.extractfile(PREFIX + "figures/" + name).read()
    svg = ET.fromstring(data)
    axis = next(g for g in svg.iter() if g.get("id") == axes_id)
    ticks = {}
    for g in axis.iter():
        if g.get("id","").startswith("ytick_"):
            label = "".join(next(x for x in g.iter() if x.tag.endswith("}text")).itertext())
            mark = next(x for x in g.iter() if x.tag.endswith("}use"))
            ticks[int(label)] = float(mark.get("y"))
    if 0 not in ticks or len(ticks)<2:
        raise ValueError("Missing SVG count axis")
    u = max(ticks)
    per_unit = (ticks[0] - ticks[u]) / u
    bars=[]
    for child in axis:
        if not child.get("id","").startswith("patch_"):
            continue
        path=child[0]
        coords=list(map(float,re.findall(r"[-+]?\d+(?:\.\d+)?",path.get("d",""))))
        if len(coords)!=8 or coords[2]<=coords[0] or abs(coords[1]-ticks[0])>1e-5 or path.get("style","")=="fill: #ffffff":
            continue
        if coords[3] != coords[1] or coords[4] != coords[2]:
            continue
        size=(coords[1]-coords[5])/per_unit
        if abs(size-round(size))>1e-4:
            continue
        bars.append(((coords[0]+coords[2])/2, int(round(size))))
    return bars, sha(data)


def sort_counts(counts):
    return {sample: dict(sorted(counts[sample].items())) for sample in SAMPLES}


def category_bars(tar, name, axes, groups):
    bars, file_hash = bar_layers(tar, name, axes)
    svg = ET.fromstring(tar.extractfile(PREFIX + "figures/" + name).read())
    axis = next(g for g in svg.iter() if g.get("id") == axes)
    centers={}
    for group in axis.iter():
        if group.get("id","").startswith("xtick_"):
            label = "".join(next(x for x in group.iter() if x.tag.endswith("}text")).itertext())
            mark = next(x for x in group.iter() if x.tag.endswith("}use"))
            centers[label] = float(mark.get("x"))
    if list(centers) != groups:
        raise ValueError("Unexpected published count-plot category labels")
    spacing = centers[groups[1]] - centers[groups[0]]
    counts={g:[0]*len(SAMPLES) for g in groups}
    observed=set()
    for x,n in bars:
        group=min(groups,key=lambda g:abs(x-centers[g]))
        index=round((x-centers[group])/(0.2*spacing)+1.5)
        if index not in range(4) or abs(x-(centers[group]+(index-1.5)*0.2*spacing))>1e-3:
            raise ValueError("Cannot assign published condition bar")
        if (group,index) in observed:
            raise ValueError("Repeated count-plot bar")
        observed.add((group,index))
        counts[group][index]=n
    return counts,file_hash


def location_counts(tar, name):
    data = tar.extractfile(PREFIX + "figures/" + name).read()
    svg = ET.fromstring(data)
    axes = [node for node in svg.iter() if node.get("id", "").startswith("axes_")]
    if len(axes) != 5:
        raise ValueError("Expected four condition panels and a fifth repeat track")
    sizes = [sum(g.get("id", "").startswith("line2d_") for g in axis) for axis in axes[:4]]
    return sizes, sha(data)


def check_bars(observed, totals, highlights):
    if [n for _, n in observed[:4]] != totals:
        raise ValueError("Published total-count bars differ")
    centers = [round(x, 4) for x, _ in observed[:4]]
    if len(set(centers)) != 4:
        raise ValueError("Overlapping published condition bars")
    measured = dict((round(x,4), n) for x,n in observed[4:])
    if any(x not in centers for x in measured) or [measured.get(x, 0) for x in centers] != highlights:
        raise ValueError("Published highlighted-count bars differ")


def analyze(tar, write_path, location_path):
    calls,total,call_hash=read_breakpoints(tar)
    support,support_info=read_support(tar,calls)
    amplicons,fragile,window=parameters(tar)
    locations=[]
    counts=defaultdict(Counter)
    distribution=Counter()
    source_groups=defaultdict(Counter)
    individual_chromosomes=defaultdict(Counter)
    retained = []
    for idx,(c1,c2,p1,p2,kind,joint_reads,unique_reads) in calls.items():
        evidence=support.get(idx,{})
        distribution[len(evidence)]+=1
        if len(evidence)!=1:
            continue
        sample=next(iter(evidence))
        count=counts[sample]
        count["exclusive"]+=1
        outside = c1 not in SPECIAL and c2 not in SPECIAL
        inside = c1 in SPECIAL and c2 in SPECIAL
        if outside:
            count["outside_both"]+=1
            count["outside_deduplicated_support_ge3"]+=int(evidence[sample]>=3)
            count["outside_joint_num_reads_ge3"]+=int(joint_reads>=3)
            count["outside_joint_num_unique_reads_ge3"]+=int(unique_reads>=3)
        else:
            count["both_special" if inside else "mixed_special"]+=1
        same = any(c1 == c2 == chrom and lo<=p1<=hi and lo<=p2<=hi for chrom,lo,hi in amplicons)
        if same:
            source_groups[sample][kind]+=1
            individual_chromosomes[(c1,kind)][sample]+=1
        pos1_visible = window[0]<=p1<=window[1]
        pos2_visible = window[0]<=p2<=window[1]
        if same and c1=="8" and (pos1_visible or pos2_visible):
            if kind=="deletion" or kind=="duplication" and abs(p2-p1)<5000:
                count["location_" + kind]+=1
                locations.append([idx,sample,kind,p1,p2])
        if not same or c1!="8" or not (pos1_visible and pos2_visible):
            continue
        left,right=sorted([p1,p2])
        span=right-left
        overlap=sum(max(0,min(right,hi)-max(left,lo)) for lo,hi in fragile)
        either=any(lo<=p<=hi for p in (p1,p2) for lo,hi in fragile)
        within=span>0 and overlap==span
        count["chr8_plot_exclusive"]+=1
        if kind=="deletion":
            count["deletions"]+=1
            count["deletions_gt10000"]+=int(span>10000)
        if kind=="duplication" and span<5000:
            count["duplications_lt5000"]+=1
            count["duplications_lt5000_either_endpoint"]+=int(either)
            count["duplications_lt5000_full_span"]+=int(within)
        retained.append((idx,sample,c1,p1,p2,kind,span,overlap,int(either),int(within)))
    header=("prediction_id","condition","chromosome","position_1","position_2","type","span","overlap_bases","either_endpoint","full_span")
    raw=io.StringIO(newline="")
    writer=csv.writer(raw,delimiter="\t",lineterminator="\n")
    writer.writerow(header); writer.writerows(retained)
    data=raw.getvalue().encode()
    dups,dup_hash=bar_layers(tar,"num_duplications.svg","axes_1")
    dels,del_hash=bar_layers(tar,"deletions_fragile_overlap.svg","axes_2")
    n=[counts[s]["duplications_lt5000"] for s in SAMPLES]
    f=[counts[s]["duplications_lt5000_full_span"] for s in SAMPLES]
    d=[counts[s]["deletions"] for s in SAMPLES]
    long_del=[counts[s]["deletions_gt10000"] for s in SAMPLES]
    check_bars(dups,n,f)
    check_bars(dels,d,long_del)
    location_svg={}
    for name,kind in [("deletion_locations.svg","deletion"),("smalldup_locations.svg","duplication")]:
        observed,svg_hash=location_counts(tar,name)
        expected=[counts[s]["location_" + kind] for s in SAMPLES]
        if expected!=observed:
            raise ValueError("Published location line counts differ: "+name)
        location_svg[name]=dict(counts=observed,sha256=svg_hash)
    table=io.StringIO(newline="")
    output=csv.writer(table,delimiter="\t",lineterminator="\n")
    output.writerow(["prediction_id","condition","type","position_1","position_2"])
    output.writerows(locations)
    loc_data=table.getvalue().encode()
    for path, raw_bytes in ((write_path,data),(location_path,loc_data)):
        if path:
            with path.open("xb") as h:h.write(raw_bytes)
    type_order=["deletion","duplication","inversion"]
    plot_counts,plot_hash=category_bars(tar,"sizes_by_type_nodots.svg","axes_2",type_order)
    if any(plot_counts[k]!=[source_groups[s][k] for s in SAMPLES] for k in type_order):
        raise ValueError("Figure 5b type counts differ")
    grouped_svg={"figure5b":dict(counts=plot_counts,sha256=plot_hash)}
    for axis,kind in [("axes_3","deletion"),("axes_4","duplication")]:
        result,file_hash=category_bars(tar,"sizes_by_chrom_nodots.svg",axis,["6","8","13"])
        if any(values!=[individual_chromosomes[(chr_,kind)][s] for s in SAMPLES] for chr_,values in result.items()):
            raise ValueError("Extended Data Figure 10a counts differ: "+kind)
        grouped_svg["ED10a_"+kind]=dict(counts=result,sha256=file_hash)
    return dict(joint=dict(source_predictions=total, canonical_predictions=len(calls), breakpoints_sha256=call_hash,
                           support=support_info, canonical_predictions_by_condition_count=dict(sorted(distribution.items()))),
                by_condition=sort_counts(counts), same_amplicon_by_type=sort_counts(source_groups),
                conditions=list(SAMPLES), amplicons=amplicons, fragile_region_count=len(fragile), chr8_figure_window=window,
                region_oracle=dict(rows=len(retained),sha256=sha(data),columns=header),
                grouped_count_panels=grouped_svg,
                location_oracle=dict(rows=len(locations),sha256=sha(loc_data),svg=location_svg),
                independently_checked_figure_bars=dict(total_duplications=n,full_span_duplications=f,all_deletions=d,
                    deletions_over_10kb=long_del,num_duplications_svg_sha256=dup_hash,deletions_svg_sha256=del_hash))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--region-rows",type=Path,help="Optional derived rows for the selected chromosome 8 window")
    p.add_argument("--location-rows",type=Path,help="Optional figure 5d/f location rows")
    args=p.parse_args()
    data=args.archive.read_bytes()
    with tarfile.open(fileobj=io.BytesIO(data),mode="r:gz") as tar:
        result=analyze(tar,args.region_rows,args.location_rows)
    result.update(status="PASS",study="P011",archive_sha256=sha(data))
    with args.out.open("x",encoding="utf-8",newline="\n") as h:
        json.dump(result,h,indent=2)
        h.write("\n")


if __name__=="__main__":
    main()
