"""Run native GISTIC report consumers on P042/P089 and compare against primary published files."""
import argparse
from collections import Counter,defaultdict
import csv
from decimal import Decimal,InvalidOperation
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import openpyxl
from scipy.io import loadmat
from study_markers import marker_profile,segment_sources


def tab(path):
    with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.reader(f,delimiter="\t"))


def dicts(path):
    with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))


def number(v):
    try:return Decimal(str(v).strip())
    except InvalidOperation:return v


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(4<<20),b""):h.update(block)
    return h.hexdigest()


def run(cmd,log,output=None):
    with log.open("xb") as e:
        if output is None:
            subprocess.run(list(map(str,cmd)),stdout=e,stderr=subprocess.STDOUT,check=True)
        else:
            with output.open("xb") as f:subprocess.run(list(map(str,cmd)),stdout=f,stderr=e,check=True)


def peak_bounds(text):
    m=re.fullmatch(r"(chr[^:]+):(\d+)-(\d+)(?:\(probes (\d+):(\d+)\))?",text.strip())
    if not m:raise ValueError("Unrecognized published interval")
    return m.groups()


def chk_scores(input_file,out,point):
    raw=tab(input_file);head=raw.pop(0)
    source=[];annotations=[]
    for index,r in enumerate(raw,1):
        if r[0] not in ("Amp","Del"):
            assert point
            annotations.append([str(index)]+r)
            continue
        values=[r[0].upper(),r[1],r[2],r[2] if point else r[3],*r[4:8],r[3] if point else ""]
        source.append([number(x) for x in values])
    outrows=tab(out/"scores.tsv")[1:]
    assert [[number(x) for x in r] for r in outrows]==source
    if point:
        ann=tab(out/"score-annotations.tsv")
        assert [[number(x) for x in r] for r in ann[1:]]==[[number(x) for x in r] for r in annotations]
        svg=ET.parse(out/"scores.svg")
        fields=Counter()
        for node in svg.iter():
            if node.get("data-field"):fields[node.get("data-field")]+=int(node.get("data-count"))
        assert len(fields)==2 and all(v==len(source) for v in fields.values())
        assert sum(node.get("data-q")=="0.01" for node in svg.iter())==2
    return {"scores":len(source),"all_score_fields_exact":True,"annotations":len(annotations),
            "all_annotation_fields_exact":True if point else None,"svg_score_counts_each_track":len(source) if point else None}


def chk_lesions(path,genes,out):
    rr=tab(path);h=rr.pop(0)
    # Original GISTIC pads the TSV after the last sample column.
    sample_names=h[9:]
    while sample_names and not sample_names[-1]:sample_names.pop()
    assert len(set(sample_names))==len(sample_names)
    native={r["peak_id"]:r for r in dicts(out/"lesions.tsv")}
    sample={(s["peak_id"],s["section"],s["sample"]):(s["threshold_key"],number(s["value"])) for s in dicts(out/"sample-values.tsv")}
    matrices=tab(out/"thresholded-matrix.tsv");assert matrices[0][1:]==sample_names
    matrices={r[0]:list(map(number,r[1:])) for r in matrices[1:]}
    sums={(r["peak_id"],r["section"]):r for r in dicts(out/"cohort-summary.tsv")}
    peaks={};observed=0
    for r in rr:
        match=re.match(r"(Amplification|Deletion) Peak\s+(\d+)",r[0].strip())
        direction={"Amplification":"AMP","Deletion":"DEL"}[match[1]];key=direction+":"+match[2]
        entry=native[key]
        assert entry["direction"]==direction and entry["cytoband"]==r[1].strip()
        assert number(entry["q_value"])==number(r[5]) and number(entry["residual_q_value"])==number(r[6])
        assert entry["broad_or_focal"]==r[7].strip()
        for scope,raw in zip(("wide","peak","region"),r[2:5]):
            ch,start,end,mi,mj=peak_bounds(raw)
            assert (entry["chromosome"],entry[scope+"_start"],entry[scope+"_end"],entry[scope+"_marker_start"],entry[scope+"_marker_end"])==(ch,start,end,mi,mj)
        which="actual" if r[8].strip()=="Actual Copy Change Given" else "thresholded"
        values=[number(v) for v in r[9:9+len(sample_names)]]
        assert all(sample[(key,which,id)]==(r[8].strip(),v) for id,v in zip(sample_names,values))
        sm=sums[(key,which)];n=len(values);nz=sum(v!=0 for v in values)
        assert [int(sm[s]) for s in ("n_total","n_called","n_missing","n_zero","n_nonzero")]==[n,n,0,n-nz,nz]
        assert math.isclose(float(sm["nonzero_fraction"]),nz/n,abs_tol=1e-12)
        assert math.isclose(float(sm["mean"]),float(sum(values)/n),abs_tol=1e-12)
        assert number(sm["min"])==min(values) and number(sm["max"])==max(values)
        if which=="thresholded":
            assert matrices[key]==values and int(sm["n_high"])==sum(abs(v)==2 for v in values)
            assert int(sm["n_low"])==sum(abs(v)==1 for v in values)
            peaks[key]={"chromosome":ch,"band":r[1].strip(),"direction":direction,
                        "q":number(r[5]),"residual":number(r[6]),"bounds":{k:peak_bounds(v)[:3] for k,v in zip(("wide","peak","region"),r[2:5])},"genes":[]}
        observed+=n
    assert len(native)==len(peaks)==len(matrices) and len(sample)==observed and len(sums)==len(rr)
    gp=dicts(out/"gene-peaks.tsv");pg=dicts(out/"peak-genes.tsv");expected_tokens=[]
    for direction,gf in genes:
        array=tab(gf);bands=array[0]
        for i in range(1,len(bands)):
            if not bands[i].strip():continue
            matches=[k for k,v in peaks.items() if v["band"]==bands[i].strip() and v["direction"]==direction and v["bounds"]["wide"]==peak_bounds(array[3][i])[:3] and v["q"]==number(array[1][i]) and v["residual"]==number(array[2][i])]
            assert len(matches)==1;k=matches[0]
            n=[v for v in gp if v["peak_id"]==k];assert len(n)==1 and int(n[0]["source_column"])==i
            tokens=[row[i].strip() for row in array[4:] if len(row)>i and row[i].strip()]
            peaks[k]["genes"]=tokens
            for j,v in enumerate(tokens,1):expected_tokens.append((k,j,v))
    assert Counter((r["peak_id"],int(r["gene_index"]),r["gene_token"]) for r in pg)==Counter(expected_tokens)
    return peaks,{"unique_peaks":len(peaks),"directions":dict(Counter(p["direction"] for p in peaks.values())),
                  "source_lesion_section_rows":len(rr),"private_sample_values_checked":observed,"sample_columns":len(sample_names),
                  "all_lesion_coordinates_marker_indices_and_q_values_exact":True,"all_sample_values_and_threshold_cells_exact":True,
                  "cohort_summary_rows":len(sums),"cohort_summaries_numeric_exact_or_within_1e_12":True,
                  "gene_peak_columns":len(gp),"wide_peak_gene_tokens":len(pg),"gene_token_order_exact_per_peak":True}


def chk_overlap(out,first,second,scope):
    overlaps=dicts(out/"overlaps.tsv");by={(v["reference_peak"],v["observed_peak"]):v for v in overlaps};shared=dicts(out/"shared-genes.tsv")
    actual_shared=Counter((v["reference_peak"],v["observed_peak"],v["gene_token"]) for v in shared);expected_shared=Counter()
    found=set()
    for k,a in first.items():
        for j,b in second.items():
            ca,la,ha=a["bounds"][scope];cb,lb,hb=b["bounds"][scope]
            if ca!=cb or a["direction"]!=b["direction"]:continue
            la,ha,lb,hb=map(int,(la,ha,lb,hb));ol=min(ha,hb)-max(la,lb)+1
            if ol<=0:continue
            union=ha-la+1+hb-lb+1-ol;v=by[k,j];found.add((k,j))
            assert int(v["intersection_bp"])==ol and int(v["union_bp"])==union and math.isclose(float(v["jaccard"]),ol/union,abs_tol=1e-12)
            assert number(v["reference_q"])==a["q"] and number(v["observed_q"])==b["q"]
            assert number(v["q_difference"])==b["q"]-a["q"] and number(v["residual_q_difference"])==b["residual"]-a["residual"]
            for token in set(a["genes"])&set(b["genes"]):expected_shared[k,j,token]+=1
    assert found==set(by) and actual_shared==expected_shared
    um=dicts(out/"unmatched.tsv");assert {(r["side"],r["peak_id"]) for r in um}=={
        *(("reference",k) for k in first if k not in {v[0] for v in found}),*(("observed",j) for j in second if j not in {v[1] for v in found})}
    return {"same_sign_overlaps":len(found),"unmatched_peaks":len(um),"shared_gene_tokens":len(shared),
            "all_pair_ids_coordinates_overlap_lengths_q_differences_and_gene_intersections_exact":True}


def study(args):
    d=args.study_dir;orig=d/"P089-original-reports";out=args.out;out.mkdir()
    def java(name,params):
        r=out/name
        run(["java","-jar",args.jar,"gistic",*params,"--out",r],out/(name+".log"))
        assert json.loads((r/"analysis-status.json").read_text())["exit_code"]==0
        return r
    partial=d/"public-supplements/df_gistic.tsv";mx=java("P042-matrix",["report","--threshold-matrix",partial])
    matrix=tab(partial);norm=tab(mx/"thresholded-matrix.tsv");sl=dicts(mx/"partial-matrix-summary.tsv")
    assert norm[0][1:]==matrix[0][6:] and norm[1:]==[[r[1],*r[6:]] for r in matrix[1:]]
    assert len(sl)==len(matrix)-1
    for n,r in zip(sl,matrix[1:]):
        assert [n[k] for k in ("source_total","descriptor","chromosome","start","end","gap")]==r[:6]
        assert [int(n[k]) for k in ("n_visible","n_called","n_missing","n_high")]==[len(r[6:]),len(r[6:]),0,r[6:].count("2")]
    breast=json.loads(args.p042_figure.read_text());breast.update(native_exit=0,all_source_matrix_cells_and_binary_high_totals_exact=True)
    lymph=json.loads((args.p089_prepared/"figure.json").read_text())
    tissue={};dirs={}
    for label,folder in (("FL","Gistic_FL9"),("DHL","Gistic_DHL8")):
        folder=orig/folder;gp=[(k,(folder/(pfx+"_genes.conf_99.txt"))) for k,pfx in (("AMP","amp"),("DEL","del"))]
        original=java(label+"-original",["report","--genome-build","hg38","--lesions",folder/"all_lesions.conf_99.txt",
                                         "--amp-genes",gp[0][1],"--del-genes",gp[1][1],"--scores",folder/"scores.gistic"])
        dirs[label]=original
        peaks,lesions=chk_lesions(folder/"all_lesions.conf_99.txt",gp,original);tissue[label]=peaks
        scores=chk_scores(folder/"scores.gistic",original,False)
        perl=out/(label+"-author-replayed.tsv");author=orig/"plot_GISTIC"/(label+"_gistic_table.tsv")
        run(["perl",orig/"plot_GISTIC/gistic_2_dataframe_for_plotting.pl",folder/"scores.gistic",gp[1][1],gp[0][1]],out/(label+"-perl.log"),perl)
        assert perl.read_bytes()==author.read_bytes()
        sheet=args.p089_prepared/(label+".tsv")
        avail=tab(perl);pub=tab(sheet)
        assert len(avail)==len(pub) and all(list(map(number,r))==list(map(number,s)) for r,s in zip(avail[1:],pub[1:]))
        normalized={}
        for target,path in (("publisher",sheet),("author",perl)):
            result=java(label+"-"+target,["plot","--scores",path,"--genome-build","hg38","--plot-q","0.01","--max-neg-log10-q","8"])
            normalized[target]=chk_scores(path,result,True)
        params=loadmat(str(folder/"gistic_inputs.mat"),squeeze_me=True,struct_as_record=False,variable_names=["version","params"])
        par=params["params"]
        saved={k:float(getattr(par,k)) for k in ("t_amp","t_del","qv_thresh","remove_X","join_segment_size","max_marker_spacing",
                                                  "run_broad_analysis","broad_len_cutoff","res","conf_level","cap","do_gene_gistic","write_gene_files","do_arbitration")}
        assert str(params["version"])=="2.0.23"
        lymph["panels"][label].update(original_run_version=str(params["version"]),original_run_parameters=saved,
                native_original_report=lesions,original_interval_scores=scores,native_plots=normalized,
                original_perl_plotting_table_byte_identical=True,publisher_and_author_values_equal=len(pub[1:])*8)
        lymph["panels"][label]["raw_marker_profile"]=marker_profile(java,out,orig,label,folder)
    lymph["cross_cohort"]={}
    for scope in ("wide","peak","region"):
        folder=java("comparison-"+scope,["compare","--reference",dirs["FL"],"--observed",dirs["DHL"],"--scope",scope])
        lymph["cross_cohort"][scope]=chk_overlap(folder,tissue["FL"],tissue["DHL"],scope)
    lymph["segments"]=segment_sources(d/"public-supplements",orig)
    report={"status":"PASS","jar_sha256":sha(args.jar),"studies":{"P042":breast,"P089":lymph},
            "scope":"Read original result files, reproduce plotting input with the author converter, compare released figures and cohorts. GISTIC engine execution was outside these study runs."}
    (out/"STUDY-COMPARISON.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("study-dir","p089-prepared","p042-figure","jar","out"):p.add_argument("--"+name,required=True,type=Path)
    study(p.parse_args())
