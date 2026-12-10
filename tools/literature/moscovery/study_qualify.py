"""Compare the final project JAR, authentic R and an independent group-median oracle on the Oslo exome."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import statistics
import subprocess
from collections import Counter,defaultdict
from pathlib import Path


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def num(v):
    if v in {"NA","NaN","nan"}:return float("nan")
    return float(v)


def difference(a,b):
    if math.isnan(a) and math.isnan(b):return 0
    if a==b:return 0
    if not math.isfinite(a) or not math.isfinite(b):raise ValueError("A finite/nonfinite or sign mismatch was observed")
    return abs(a-b)


def ratio(x,y):
    if y==0:
        return math.nan if x==0 else math.copysign(math.inf,x)
    return x/y


def main(stage,jar,source,out,work):
    stage=stage.resolve();jar=jar.resolve();source=source.resolve();work=work.resolve()
    work.mkdir()
    env=dict(os.environ,R_LIBS_USER=str(source/"lib"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    def run(args,log,cwd=None,expected=0):
        with (work/log).open('w') as f:
            p=subprocess.run([str(x) for x in args],stdout=f,stderr=subprocess.STDOUT,env=env,cwd=cwd)
        if p.returncode!=expected:raise RuntimeError(f"Exit {p.returncode} instead of {expected} in {log}")
    ref=stage/"exome/1.regions.bed.gz"
    prov=json.loads((stage/"exome/provenance.json").read_bytes())
    assert sha(ref)==prov["regions_sha256"]
    java=["java","-XX:ActiveProcessorCount=4","-Xmx6g","-jar",str(jar)]
    # Independently check the native interval median engine before the normalization tests.
    native_cov=work/"java-coverage"
    run(java+["mosdepth","coverage","--version","0.3.3","--bam",stage/"exome/HG002.bam","--bed",stage/"v5.bed",
              "--stat","median","--per-base","false","--out",native_cov],"java-coverage.log")
    def get_depth(path):
        d={}
        with gzip.open(path,"rt") as f:
            for l in f:
                c,a,b,v=l.rstrip().split("\t");key=(c,int(a),int(b))
                if key in d:raise ValueError("Repeated interval")
                d[key]=float(v)
        return d
    measured=get_depth(ref);computed=get_depth(native_cov/"results/regions.bed.gz")
    assert len(measured)==20167 and measured.keys()==computed.keys()
    diff={key:abs(v-computed[key]) for key,v in measured.items()}
    coverage={"compared_all_regions":len(diff),"nonidentical_region_medians":sum(v!=0 for v in diff.values()),"max_abs_difference":max(diff.values())}
    sources=["--source-dir",source,"--r-library",source/"lib","--rscript","/usr/bin/Rscript"]
    # Remove complete groups with missing or nonpositive control medians in the
    # explicitly data-dependent third sensitivity, leaving every observed depth unchanged.
    original_rows=[line.split("\t") for line in (stage/"v5.groups.bed").read_text().splitlines()]
    controls=defaultdict(list)
    for c,a,b,y,k in original_rows:
        if y=="0":controls[k].append(measured[(c,int(a),int(b))])
    positives={k for k,values in controls.items() if statistics.median(values)>0}
    guarded=work/"v5-positive-control.groups.bed"
    guarded.write_text("".join("\t".join(r)+"\n" for r in original_rows if r[4] in positives))
    panels={"complete_v5":stage/"v5.groups.bed","supported_v5":stage/"v5-supported.groups.bed","positive_denominator_v5":guarded}
    reports={}
    for case,groups in panels.items():
        g=defaultdict(list);ys={}
        for line in groups.read_text().splitlines():
            c,a,b,is_y,group=line.split("\t");key=(c,int(a),int(b))
            if is_y=="0":g[group].append(measured[key])
            else:ys[key]=group
        gmedian={k:statistics.median(v) for k,v in g.items()}
        expected={k:ratio(measured[k],gmedian.get(group,math.nan)) for k,group in ys.items()}
        pred=math.nan if any(math.isnan(v) for v in expected.values()) else statistics.median(expected.values())
        direct=work/(case+"-direct");direct.mkdir()
        (direct/"1.regions.bed.gz").symlink_to(ref)
        run(["/usr/bin/Rscript","--vanilla",source/"scripts/4_NormalizeByGCcontentGroups.R","1.regions.bed.gz",groups],case+"-direct.log",direct)
        d=(direct/"out_files/normYcov.1.txt").read_text().strip().split("\t")
        assert d[0]=="1"
        orig=work/(case+"-original");native=work/(case+"-native")
        common=["--regions",ref,"--groups",groups,"--id","1"]
        run(java+["moscovery","normalize-original",*common,*sources,"--out",orig],case+"-original.log")
        run(java+["moscovery","normalize",*common,"--out",native],case+"-native.log")
        inputs=[num(d[1]),num(rows(orig/"score.tsv")[0]["chrY_norm"]),num(rows(native/"score.tsv")[0]["chrY_norm"])]
        errors=[difference(x,pred) for x in inputs]
        nrows=rows(native/"targets.tsv"); keys=set();rd=[];md=[];yd=[]
        for r in nrows:
            key=(r["chrom"],int(r["start"]),int(r["end"]));keys.add(key)
            assert ys[key]==r["subclass"]
            rd.append(difference(num(r["chrY_norm"]),expected[key]))
            md.append(difference(num(r["median_norm"]),gmedian.get(ys[key],math.nan)))
            yd.append(difference(num(r["coverage"]),measured[key]))
        grows=rows(native/"groups.tsv")
        for r in grows:
            k=r["subclass"];assert int(r["matched_control_rows"])==len(g[k])
            md.append(difference(num(r["median_norm"]),gmedian.get(k,math.nan)))
        assert keys==set(ys) and len(nrows)==len(ys)
        assert max(errors+rd+md+yd)<1e-10
        case_result=dict(y_rows=len(ys),matched_autosomal_rows=sum(len(x) for x in g.values()),
                         unsupported_groups=sorted([int(y) for y in set(ys.values())-gmedian.keys()]),
                         score_state="finite" if math.isfinite(pred) else "NA" if math.isnan(pred) else "infinite",
                         direct_original_native_agree=True,max_absolute_score_difference=max(errors),
                         nonfinite_target_ratios=sum(not math.isfinite(v) for v in expected.values()),
                         zero_control_median_groups=sum(v==0 for v in gmedian.values()),
                         all_group_sizes_compared=len(grows),per_Y_ratios_compared=len(rd),
                         max_group_median_difference=max(md),max_Y_ratio_difference=max(rd),max_Y_depth_difference=max(yd))
        cohort_exits={}
        for opname in ("estimate","estimate-original"):
            score_file=(native if opname=="estimate" else orig)/"score.tsv"
            expected_exit=0 if math.isfinite(pred) else 2
            dest=work/(case+"-"+opname)
            run(java+["moscovery",opname,"--scores",score_file,*(sources if opname.endswith("original") else []),"--out",dest],
                case+"-"+opname+".log",expected=expected_exit)
            cohort_exits[opname]=expected_exit
        case_result["single_reference_cohort_exit_codes"]=cohort_exits
        if math.isfinite(pred):
            a=rows(work/(case+"-estimate")/"estimates.tsv")[0];b=rows(work/(case+"-estimate-original")/"estimates.tsv")[0]
            assert a["id"]==b["id"]=="1"
            for col in ["chrY_norm","chrY_norm_scaled","mLOY_bin","mLOY_CF_script","mLOY_CF_equation"]:
                if col=="mLOY_bin":
                    assert a[col].lower() in ["0","false"] and b[col].lower() in ["0","false"]
                else:assert difference(num(a[col]),num(b[col]))<1e-10
            assert abs(float(a["chrY_norm_scaled"])-.5)<1e-10
            case_result["single_reference_centers_on_expected_half"]=True
        reports[case]=case_result
    assert reports["complete_v5"]["score_state"]=="NA" and reports["supported_v5"]["score_state"]=="NA" and reports["positive_denominator_v5"]["score_state"]=="finite"
    result=dict(status="PASS" if not coverage["nonidentical_region_medians"] else "MEASURED_WITH_COVERAGE_DIFFERENCES",
                jar_sha256=sha(jar),accession=prov["accession"],kit=prov["kit"],reference=prov["reference"],
                first_spot=prov["first_spot"],last_spot=prov["last_spot"],source_sra_sha256=prov["sra_sha256"],
                original_mosdepth="0.3.3",full_panel_coverage=coverage,**reports,
                scientific_boundary="One unperturbed GIAB reference exome with a prespecified prefix of records. UKB, SHCS and TCGA study samples were not reconstructed. A cohort of size one centers its own finite raw score at 0.5 and cannot evaluate individual mosaic status. No newly generated per-person measurements are exported.")
    with out.open("x") as f:json.dump(result,f,indent=2,allow_nan=False);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["stage","jar","source","out","work"]:p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();main(a.stage,a.jar,a.source,a.out,a.work)
