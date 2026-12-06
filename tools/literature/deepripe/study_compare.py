"""Independently check the two original published human-study reports and package outputs."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from math import fsum
from pathlib import Path
import subprocess

from study_p154 import numerical_records, source_constants, ORIGINALS
from study_p238_prepare import reader, placed


def tsv(path):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter="\t"))


def compare_shap(refs, results):
    info=source_constants(refs/"P154-shap-utils.py")
    features=info["ANNOTATION_NAMES"]
    raw,rel=[numerical_records(refs/("P154-"+f),sha) for f,sha in ORIGINALS.items()]
    means=[fsum(vals)/len(raw) for vals in zip(*raw.values())]
    groups=tsv(results/"feature-importance.tsv")
    assert [r["feature"] for r in groups]==features
    errors=defaultdict(float)
    selected=0
    for i,row in enumerate(groups):
        name=features[i]
        assert int(row["source_axis"])==i+1 and int(row["split_count"])==15
        readable=name not in info["BINARY_ANNOTATION_CATEGORIES"]
        assert (row["included_in_quantitative_panel"]=="true")==readable
        selected+=readable
        expected=(info["ANNOTATION_PRINT"][name] if name.startswith("DeepRipe") else "")
        assert row["deepripe_plot_label"]==expected
        for col,value in [("mean_raw_score",means[i]),("max_mean_all_34",max(means)),("relative_importance",means[i]/max(means))]:
            errors[col]=max(errors[col],abs(float(row[col])-value))
    individual=tsv(results/"split-importance.tsv")
    found=set()
    for row in individual:
        key=row["split"]; i=int(row["source_axis"])-1; name=row["feature"]
        assert features[i]==name and (key,i) not in found
        found.add((key,i))
        for col,value in [("raw_score",raw[key][i]),("split_max",max(raw[key])),("relative_to_split_max",rel[key][i]),("released_relative",rel[key][i])]:
            errors[col]=max(errors[col],abs(float(row[col])-value))
    assert found=={(key,i) for key in raw for i in range(34)} and max(errors.values())<1e-12
    return dict(splits=len(raw),features=len(features),split_feature_rows=len(found),raw_mean_features=len(groups),
        quantitative_panel_features=selected,DeepRiPe_features=sum(n.startswith("DeepRipe") for n in features),
        all_keys_status_and_plot_labels_equal=True,max_abs_errors=dict(errors))


def compare_scores(refs, results):
    data=reader(refs/"P238-s3.xlsx")
    out=tsv(results/"study-scores.tsv");index=0
    values=defaultdict(list);cohorts={}
    for sheet,cohort,label in ((2,"CMC","CMC"),(3,"BGVEX","BGVEX")):
        alleles=set();variants=set(); rbps=set();mods=set(); equal_source_scores=0
        for i,(rbp,mod,v,ref,alt) in enumerate(data[sheet][1:],2):
            row=out[index];index+=1
            chrom,pos,a,b,strand=placed(v);anno="_".join(v.split("_")[3:-2])
            assert (row["cohort"],row["source_sheet"],int(row["source_row"]),row["rbp"],row["model"],row["variant"])==(cohort,label+"_DeepRiPE_RBPs",i,rbp,mod,v)
            assert (row["chromosome"],int(row["start"]),int(row["end"]),row["first_reported_allele"],row["second_reported_allele"],row["strand"],row["annotation"])==(chrom,pos,pos,a,b,strand,anno)
            r=float(ref);s=float(alt); delta=s-r
            assert row["status"]=="OK" and all(float(row[k])==val for k,val in [
                 ("reported_ref_score",r),("reported_alt_score",s),("alt_minus_ref_score",delta),("absolute_difference",abs(delta))])
            values[cohort,rbp,mod].append(abs(delta));alleles.add((chrom,pos,a,b));variants.add(v);rbps.add(rbp);mods.add(mod);equal_source_scores+=r==s
        cohorts[cohort]=dict(score_rows=len(data[sheet])-1,study_units=len(variants),distinct_genomic_alleles=len(alleles),
            RBP_names=len(rbps),models=len(mods),exactly_equal_reported_scores=equal_source_scores)
    assert index==len(out)
    aggregates=tsv(results/"rbp-models.tsv");seen=set();max_err=0.
    for row in aggregates:
        key=(row["cohort"],row["rbp"],row["model"]);seq=values[key]
        assert key not in seen and int(row["rows"])==int(row["complete_scores"])==len(seq)
        seen.add(key);max_err=max(max_err,abs(float(row["mean_absolute_difference"])-fsum(seq)/len(seq)))
    assert seen==set(values) and max_err<1e-12
    hits=[{n:float(p) for n,p in data[sheet][1:]} for sheet in [4,5]]
    out_hits=tsv(results/"reported-rbps.tsv")
    assert {x["rbp"] for x in out_hits}==set(hits[0])|set(hits[1])
    for row in out_hits:
        rbp=row["rbp"]
        for cohort,table in zip(("CMC","BGVEX"),hits):
            present=rbp in table
            assert (row[cohort+"_reported"]=="true")==present
            assert (float(row[cohort+"_p"])==table[rbp] if present else row[cohort+"_p"]=="NA")
        assert (row["shared"]=="true")==all(rbp in h for h in hits)
    return dict(cohorts=cohorts,score_rows=index,all_original_score_cells_equal=True,all_signed_and_absolute_differences_equal=True,
        original_reported_score_cells=2*index,model_RBP_cohort_rows=len(seen),max_group_mean_abs_error=max_err,
        reported_significant_CMC=len(hits[0]),reported_significant_BGVEX=len(hits[1]),shared_RBPs=len(set(hits[0])&set(hits[1])),
        union_RBPs=len(out_hits),all_reported_p_values_equal=True,matched_control_draw_ids_and_scores_available=False)


def compare(args):
    outputs=[(args.P238,"study-workbook","--workbook",args.refs/"P238-s3.xlsx"),
             (args.P154,"feature-importance","--splits",args.splits)]
    for directory,op,flag,source in outputs:
        if args.run:
            subprocess.run(["java","-jar",str(args.jar),"deepripe",op,flag,str(source),"--out",str(directory)],check=True)
        status=json.loads((directory/"analysis-status.json").read_bytes())
        assert status["exit_code"]==0 and status["status"] in ("completed","completed-with-warnings")
    figures=json.loads(args.figures.read_bytes())
    assert figures["P154"]["within_figure_tolerance"]==23
    for row in figures["P238"].values():
        panels=row["panels"];row["total_probes"]=sum(x["ecdf_probes"] for x in panels)
        row["matching_own_cohort_probes"]=sum(x["ecdf_within_tolerance"] for x in panels)
        row["matching_other_cohort_probes"]=sum(x["other_cohort_ecdf_within_tolerance"] for x in panels)
    result=dict(status="PASS",jar_sha256=hashlib.file_digest(args.jar.open("rb"),"sha256").hexdigest(),
                P154=compare_shap(args.refs,args.P154),P238=compare_scores(args.refs,args.P238),
                paper_reference_alleles=json.loads(args.assembly.read_bytes()),published_figures=figures,
                scope="P154 reproduces the released DeepRVAT feature importance aggregates and P238 compares reported DeepRiPe variant predictions and report statistics, with historical figure and allele discrepancies retained.")
    if args.prior_comparison:
        prior=json.loads(args.prior_comparison.read_bytes())
        assert all(prior[k]==result[k] for k in ("P154","P238","paper_reference_alleles","published_figures"))
        assert args.prior_P154 and args.prior_P238
        checks={}
        for old,new,files in [(args.prior_P154,args.P154,["feature-importance.tsv","split-importance.tsv"]),
                              (args.prior_P238,args.P238,["study-scores.tsv","rbp-models.tsv","reported-rbps.tsv"])]:
            for file in files:
                checks[file]=(old/file).read_bytes()==(new/file).read_bytes()
        assert all(checks.values())
        result["previous_qualified_producer"]=dict(jar_sha256=prior["jar_sha256"], complete_table_bytes_equal=checks,
            aggregate_scientific_results_equal=True)
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for flag in ("refs","jar","splits","P154","P238","figures","assembly","out"):
        ap.add_argument("--"+flag,type=Path,required=True)
    for flag in ("prior-comparison","prior-P154","prior-P238"):
        ap.add_argument("--"+flag,type=Path)
    ap.add_argument("--run",action="store_true",help="Run both packaged operations into new output directories before comparison.")
    args=ap.parse_args()
    args.out.write_text(json.dumps(compare(args),indent=2)+"\n")
