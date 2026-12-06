"""Exercise the packaged GISTIC CLI against two complete, independently published TCGA BRCA result releases.

Only aggregate totals and numerical maximum errors are emitted. The Java run directories contain original
sample identifiers and must stay in the analyst's working area.
"""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.reader(f, delimiter="\t"))


def records(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fields(row, keys):
    return [row[k] for k in keys.split()]


def same_fields(row, keys, want):
    check(fields(row, keys) == [str(x) for x in want], "Field mismatch in " + keys)


def keyed(records_, keys):
    result = {tuple(fields(r, keys)): r for r in records_}
    check(len(result) == len(records_), "Duplicated serialized output identity: " + keys)
    return result


def bounds(text):
    m = re.fullmatch(r"(chr\w+):(\d+)-(\d+)(?:\(probes (\d+):(\d+)\))?", text.strip())
    check(m is not None, "Unexpected original coordinate string")
    return m[1], tuple(int(t) for t in m.groups()[1:] if t is not None)


def close(actual, expected):
    check(math.isclose(float(actual), expected, rel_tol=1e-11, abs_tol=1e-12), "Numeric output differs")


def render(original, out):
    draws = defaultdict(list)
    ends = defaultdict(int)
    maxima = [0., 0.]
    for r in original:
        direction, chrom = r[0].upper(), r[1].strip()
        a, b = int(r[2]), int(r[3])
        q, g = float(r[4]), float(r[5])
        maxima = [max(maxima[0], g), max(maxima[1], q)]
        ends[chrom] = max(ends[chrom], b)
        draws[(direction, chrom)].append((a,b,g,q))
    genome = sorted(ends, key=lambda c: 23 if c=='X' else int(c))
    span = sum(ends.values())
    offsets, total = {}, 0
    for c in genome:
        offsets[c] = total
        total += ends[c]
    svg = ET.parse(out / "scores.svg")
    series = [x for x in svg.iter() if x.tag.endswith("}path") and "data-field" in x.attrib]
    expected = { (metric, direction, chrom) for metric in ["g_score","neg_log10_q"] for direction,chrom in draws }
    seen = set()
    n = 0
    worst = 0.
    for p in series:
        metric,direction,chrom = [p.get("data-"+k) for k in ["field","direction","chromosome"]]
        identity = metric,direction,chrom
        check(identity in expected and identity not in seen, "Unknown/duplicate SVG data series")
        seen.add(identity)
        source=draws[direction,chrom]
        k=["g_score","neg_log10_q"].index(metric)
        coords=re.findall(r"M([-+\d.Ee]+) ([-+\d.Ee]+)H([-+\d.Ee]+)",p.get("d"))
        check(len(coords)==len(source)==int(p.get("data-count")), "Missing SVG intervals")
        for seg,abc in zip(coords,source):
            a,b,g,q=abc
            y=(204 if k==0 else 455)+(-1 if direction=="AMP" else 1)*87*(g,q)[k]/maxima[k]
            want=(100+1000*(offsets[chrom]+a)/span,y,100+1000*(offsets[chrom]+b)/span)
            err=max(abs(float(x)-v) for x,v in zip(seg,want))
            worst=max(worst,err)
            check(err<=5.0001e-6,"SVG vertex differs")
            n+=1
    check(seen==expected,"Missing complete SVG series")
    return n,worst


def assay(source, report, plot, name):
    lesion = rows(source/"all_lesions.conf_99.txt")
    sample_names = lesion[0][9:-1]
    check(lesion[0][-1]=='' and len(set(sample_names))==len(sample_names),"Unexpected original header")
    meta_rows = keyed(records(report/"lesions.tsv"),"peak_id")
    calls = keyed(records(report/"sample-values.tsv"),"peak_id section sample")
    summary = keyed(records(report/"cohort-summary.tsv"),"peak_id section")
    matrix = rows(report/"thresholded-matrix.tsv")
    check(matrix[0]==["peak_id",*sample_names],"Thresholded sample order differs")
    thresholded={row[0]: row[1:] for row in matrix[1:]}
    check(len(thresholded)==len(matrix)-1,"Repeated thresholded peak")
    stats = {}
    for orig in lesion[1:]:
        check(len(orig)==len(sample_names)+10 and orig[-1]=="","Invalid publisher lesion width")
        text=orig[0].split()
        direction="AMP" if text[0]=="Amplification" else "DEL"
        no=int(text[2])
        peak=f"{direction}:{no}"
        coordinates=[bounds(x) for x in orig[2:5]]
        chromosome=coordinates[0][0]
        r=meta_rows[(peak,)]
        same_fields(r,"direction ordinal cytoband q_value residual_q_value broad_or_focal chromosome",
                    [direction,no,orig[1].strip(),orig[5].strip(),orig[6].strip(),orig[7].strip(),chromosome])
        for label,(chrom,coordinates_) in zip(['wide','peak','region'],coordinates):
            check(chrom==chromosome,"Inconsistent original chromosomes")
            same_fields(r," ".join(label+x for x in ['_start','_end','_marker_start','_marker_end']),coordinates_)
        section="actual" if orig[8]=="Actual Copy Change Given" else "thresholded"
        vals=orig[9:-1]
        for sample,value in zip(sample_names,vals):
            v=calls.pop((peak,section,sample))
            same_fields(v,"threshold_key value",[orig[8],value.strip()])
        sr=summary.pop((peak,section))
        f=list(map(float,vals))
        n=len(f);z=sum(x==0 for x in f)
        same_fields(sr,"n_total n_called n_missing n_zero n_nonzero",[n,n,0,z,n-z])
        same_fields(sr,"n_low n_high", [f.count(1),f.count(2)] if section=="thresholded" else ["",""])
        for k,v in zip(["nonzero_fraction","mean","min","max"],[(n-z)/n,math.fsum(f)/n,min(f),max(f)]):
            close(sr[k],v)
        if section=="thresholded":
            check(thresholded.pop(peak)==[x.strip() for x in vals],"Thresholded matrix differs")
            stats[peak] = dict(direction=direction,chrom=chromosome[3:],q=Decimal(orig[5].strip()),res=Decimal(orig[6].strip()),
                               wide=coordinates[0][1][:2],peak=coordinates[1][1][:2],region=coordinates[2][1][:2],band=orig[1].strip(),genes=[])
    check(not calls and not summary and not thresholded and len(stats)==len(meta_rows),"Unexpected result rows")
    native_genes = keyed(records(report/"peak-genes.tsv"),"peak_id gene_index")
    native_gp = keyed(records(report/"gene-peaks.tsv"),"peak_id")
    for f,d in [("amp","AMP"),("del","DEL")]:
        table=rows(source/(f+"_genes.conf_99.txt"))
        for j in range(1,len(table[0])-1):
            chrom,wide=bounds(table[3][j])
            matches=[p for p,row in stats.items() if row["direction"]==d and row["wide"]==wide and row["chrom"]==chrom[3:] and row["band"]==table[0][j].strip()]
            check(len(matches)==1,"Ambiguous original gene join")
            p=matches[0]
            same_fields(native_gp.pop((p,)),"direction source_column cytoband q_value residual_q_value chromosome wide_start wide_end",[d,j,table[0][j].strip(),table[1][j].strip(),table[2][j].strip(),chrom,*wide])
            check(stats[p]['q']==Decimal(table[1][j].strip()) and stats[p]['res']==Decimal(table[2][j].strip()),"Conflicting original probability")
            genes=[r[j] for r in table[4:] if r[j].strip()]
            for i,g in enumerate(genes,1):
                same_fields(native_genes.pop((p,str(i))),"gene_token relation",[g,"nearest" if g.strip().startswith("[") else "in_peak"])
            stats[p]['genes']=genes
    check(not native_gp and not native_genes,"Extra gene results")
    original_scores=rows(source/"scores.gistic")[1:]
    for source_dir in [report,plot]:
        norm=records(source_dir/"scores.tsv")
        check(len(norm)==len(original_scores),"Score row count")
        for x,r in zip(original_scores,norm):
            same_fields(r,"direction chromosome start end neg_log10_q g_score average_amplitude frequency position_offset",[x[0].upper(),*[t.strip() for t in x[1:]],""])
    broad=rows(source/"broad_significance_results.txt")[1:]
    arms=records(report/"arms.tsv");flags=records(report/"arm-significance.tsv")
    check(len(arms)==len(broad)==len(flags),"Arm count")
    significant=0;na=nd=nb=0
    for src,r,flag in zip(broad,arms,flags):
        same_fields(r,"arm genes amp_frequency amp_z_score amp_q_value del_frequency del_z_score del_q_value",[x.strip() for x in src])
        a=Decimal(src[4])<Decimal("0.25");b=Decimal(src[7])<Decimal("0.25")
        same_fields(flag,"arm amp_significant del_significant",[src[0].strip(),str(a).lower(),str(b).lower()])
        na+=a;nd+=b;nb+=a and b;significant+=a or b
    aggregate=records(report/"arm-summary.tsv")
    check(len(aggregate)==1,"Unexpected arm summary")
    same_fields(aggregate[0],"n_arms n_amp_tested n_del_tested n_amp n_del n_both n_either",[len(broad),len(broad),len(broad),na,nd,nb,significant])
    nvertices,err=render(original_scores,plot)
    counts=Counter(s['direction'] for s in stats.values());want={"snp6":(1080,28,42,28),"lowpass":(19,2,2,13)}[name]
    check((len(sample_names),counts['AMP'],counts['DEL'],significant)==want,"Broad Nozzle headline disagrees")
    public=dict(tumors=len(sample_names),peaks=len(stats),amp_peaks=counts['AMP'],del_peaks=counts['DEL'],gene_memberships=sum(len(s['genes']) for s in stats.values()),sample_values=(len(lesion)-1)*len(sample_names),cohort_summary_rows=len(lesion)-1,thresholded_matrix_cells=len(stats)*len(sample_names),score_intervals=len(original_scores),arm_rows=len(broad),significant_arms=significant,significant_gain_arms=na,significant_loss_arms=nd,both_directions_arms=nb,figure_segments_compared=nvertices,maximum_svg_coordinate_error=err)
    return stats,public


def compare(left,right,scope,directory):
    m=keyed(records(directory/"overlaps.tsv"),"reference_peak observed_peak")
    unmatched=keyed(records(directory/"unmatched.tsv"),"side peak_id")
    shared=keyed(records(directory/"shared-genes.tsv"),"reference_peak observed_peak gene_token")
    totals=dict(overlapping_pairs=len(m),unmatched_peaks=len(unmatched),shared_gene_rows=len(shared))
    matched=[set(),set()]
    def overlap(x,y):
        a,b=x[scope];c,d=y[scope]
        return max(0,min(b,d)-max(a,c)+1)
    for p,x in left.items():
        for v,y in right.items():
            i=overlap(x,y)
            if x['direction']!=y['direction'] or x['chrom']!=y['chrom'] or i==0:continue
            r=m.pop((p,v));matched[0].add(p);matched[1].add(v)
            a,b=x[scope];c,d=y[scope];union=(b-a+1)+(d-c+1)-i
            gx={n for n in x['genes'] if not n.strip().startswith('[')}
            gy={n for n in y['genes'] if not n.strip().startswith('[')}
            same_fields(r,"direction chromosome reference_start reference_end observed_start observed_end intersection_bp union_bp reference_wide_gene_count observed_wide_gene_count shared_wide_gene_count",[x['direction'],x['chrom'],a,b,c,d,i,union,len(gx),len(gy),len(gx&gy)])
            for k,w in [('reference_fraction',i/(b-a+1)),('observed_fraction',i/(d-c+1)),('jaccard',i/union)]:close(r[k],w)
            with localcontext() as ctx:
                ctx.prec=1000
                check(list(map(Decimal,fields(r,"reference_q observed_q q_difference reference_residual_q observed_residual_q residual_q_difference")))==[x['q'],y['q'],y['q']-x['q'],x['res'],y['res'],y['res']-x['res']],"Compared probabilities differ")
            for g in gx&gy:shared.pop((p,v,g))
    for side,these,others,done in [('reference',left,right,matched[0]),('observed',right,left,matched[1])]:
        for p,x in these.items():
            if p in done:continue
            same=[y for y in others.values() if y['chrom']==x['chrom']]
            opposite=[y for y in same if y['direction']!=x['direction']]
            reason= "opposite_direction_overlap_only" if any(overlap(x,y)>0 for y in opposite) else "no_interval_overlap" if len(same)>len(opposite) else "direction_absent_on_chromosome" if same else "chromosome_absent"
            same_fields(unmatched.pop((side,p)),"direction chromosome start end reason",[x['direction'],x['chrom'],*x[scope],reason])
    check(not m and not unmatched and not shared,"Unexpected cross-assay comparison rows")
    return totals


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for k in ["snp6","lowpass","jar","work","out"]:cli.add_argument("--"+k,required=True,type=Path)
    cli.add_argument("--check-only",action="store_true")
    args=cli.parse_args()
    if not args.check_only:args.work.mkdir()
    def run(op,params,target):
        if args.check_only:return
        with (args.work/(target+".log")).open("x") as log:
            subprocess.run(["java","-jar",str(args.jar),"gistic",op,*params,"--out",str(args.work/target)],check=True,stdout=log,stderr=subprocess.STDOUT)
    reports={};source={}
    for k,path in [("snp6",args.snp6),("lowpass",args.lowpass)]:
        common=["--scores",str(path/"scores.gistic"),"--genome-build","hg19"]
        run("report",["--lesions",str(path/"all_lesions.conf_99.txt"),"--amp-genes",str(path/"amp_genes.conf_99.txt"),"--del-genes",str(path/"del_genes.conf_99.txt"),"--broad",str(path/"broad_significance_results.txt"),*common],k)
        run("plot",common,k+"-plot")
        source[k],reports[k]=assay(path,args.work/k,args.work/(k+"-plot"),k)
    comparisons={}
    for scope in ["wide","peak","region"]:
        run("compare",["--reference",str(args.work/"snp6"),"--observed",str(args.work/"lowpass"),"--scope",scope],scope)
        comparisons[scope]=compare(source["snp6"],source["lowpass"],scope,args.work/scope)
    with args.jar.open("rb") as f:sha=hashlib.sha256(f.read()).hexdigest()
    with args.out.open("x") as f:
        json.dump(dict(status="PASS",jar_sha256=sha,release="2016_01_28",reports=reports,comparisons=comparisons),f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
