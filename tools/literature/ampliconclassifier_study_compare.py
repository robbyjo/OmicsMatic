"""Verify ordinary packaged study outputs and compare GLASS graphs with AmpliconClassifier 0.4.11."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def table(path):
    with path.open() as src:
        return list(csv.DictReader(src,delimiter="\t"))


def compare_stock(direct,observed,tolerance):
    stock=table(direct)
    rows=table(observed)
    # For scores written in the reverse orientation, swap ONLY endpoint-specific statistics.
    def oriented(row):
        a,b=row["Amp1"],row["Amp2"]
        data={k:float(v) for k,v in row.items() if k not in ("Amp1","Amp2")}
        if a>b:
            a,b=b,a
            for first in list(data):
                if "1" in first:
                    second=first.replace("1","2")
                    if second in data:
                        data[first],data[second]=data[second],data[first]
        return (a,b),data
    expected=dict(oriented(r) for r in stock)
    actual=dict(oriented(r) for r in rows)
    assert expected.keys()==actual.keys() and len(stock)==len(expected) and len(rows)==len(actual)
    max_delta=0.0
    for key,data in expected.items():
        assert data.keys()==actual[key].keys()
        for metric,x in data.items():
            y=actual[key][metric]
            assert math.isclose(x,y,rel_tol=tolerance,abs_tol=tolerance),(key,metric,x,y)
            max_delta=max(max_delta,abs(x-y))
    return len(stock),max_delta


def validate(stage,jar,runtime):
    sha=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest()
    inputs=stage/"inputs"
    prod=stage/"package"/sha
    prod.mkdir(parents=True)
    def run(op,folder,args):
        out=prod/folder
        cmd=["java","-Xmx1g","-jar",str(jar),"ampliconclassifier",op,*map(str,args),
             "--out",str(out),"--no-config","--no-log"]
        with (prod/(folder+".log")).open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==0 if (out/"analysis-status.json").exists() else out.is_dir()
        return out
    jun=run("junction-enrichment","junctions",["--counts",inputs/"junctions.tsv"])
    pub=run("longitudinal","global",["--input",inputs/"transitions.tsv","--retention",inputs/"retention.tsv","--calls",inputs/"calls.tsv"])
    subset=run("longitudinal","glass",["--input",inputs/"glass-pairs.tsv","--amplicons",inputs/"glass-amplicons.tsv"])
    assert int(table(jun/"groups.tsv")[0]["overlap"])==134
    p11=float(table(jun/"comparison.tsv")[0]["p_value"])
    assert abs(p11-0.0008924639423919061)<1e-14
    transitions=table(pub/"transitions.tsv")
    assert sum(int(r["pairs"]) for r in transitions)==91
    original_counts=table(inputs/"transitions.tsv")
    labels={"Non-ecDNA":"ChrAmp","No amp/Invalid":"NoAmp"}
    expected={(labels.get(r["amplicon_classification_1"],r["amplicon_classification_1"]),
               labels.get(r["amplicon_classification_2"],r["amplicon_classification_2"])):int(r["count"]) for r in original_counts}
    assert {(r["class_T1"],r["class_T2"]):int(r["pairs"]) for r in transitions}==expected
    rcode="""for(b in list(c(30,55,46,288),c(30,61,46,197))) {
      y=data.frame(x=c(1,0),k=b[c(1,3)],n=b[c(2,4)])
      f=glm(cbind(k,n-k)~x,data=y,family=binomial())
      v=c(chisq.test(cbind(y$k,y$n-y$k))$p.value, exp(coef(f)[2]), exp(suppressMessages(confint(f))[2,]))
      cat(format(v,digits=17),"\\n")
    }"""
    oracle=[[float(x) for x in l.split()] for l in subprocess.check_output(["Rscript","--vanilla","-e",rcode],text=True).splitlines() if l.strip()]
    figure3={}
    for ordinal,t in enumerate(["T1","T2"]):
        p=float(table(pub/t/"comparison.tsv")[0]["p_value"])
        estimate=float(table(pub/"retention-effects.tsv")[ordinal]["odds_ratio_ecDNA_vs_ChrAmp"])
        p_ref,or_ref,lower,upper=oracle[ordinal]
        assert math.isclose(p,p_ref,rel_tol=1e-12) and math.isclose(estimate,or_ref,rel_tol=1e-7)
        figure3[t]=dict(chi_square_p=p,odds_ratio=estimate,R_profile_95=[lower,upper])
    released=table(inputs/"calls.tsv")
    sample={}
    for row in released:
        sample.setdefault((row["analysis_type"],row["sample_id"]),set()).add(row["amplicon_classification"])
    by_sample=Counter((key[0],"ecDNA" if "ecDNA" in cl else "ChrAmp" if "ChrAmp" in cl else "NoAmp") for key,cl in sample.items())
    by_row=Counter((r["analysis_type"],r["amplicon_classification"].replace("#N/A","NoAmp")) for r in released)
    calls=table(pub/"calls.tsv")
    assert all((int(r["input_rows"]),int(r["samples"]))==(by_row[r["analysis_type"],r["class"]],by_sample[r["analysis_type"],r["class"]]) for r in calls)
    src=table(inputs/"glass-pairs.tsv")
    selected=[r for r in src if float(r["SimScorePvalue"])<.05]
    counter=Counter((r["amplicon_classification_1"],r["amplicon_classification_2"]) for r in selected)
    gr=table(subset/"transitions.tsv")
    assert {(r["class_T1"],r["class_T2"]):int(r["pairs"]) for r in gr}==counter
    kept={i for r in selected if r["amplicon_classification_1"]==r["amplicon_classification_2"] for i in (r["Amp1"],r["Amp2"])}
    all_amp=table(inputs/"glass-amplicons.tsv")
    retention=table(subset/"retention.tsv")
    for row in retention:
        counted=[r["amplicon"] for r in all_amp if (r["timepoint"],r["class"])==(row["timepoint"],row["class"])]
        assert int(row["total"])==len(counted) and int(row["shared"])==sum(x in kept for x in counted)
    def patient(folder):
        name=folder.name
        info=[l.split() for l in (folder/"input.txt").read_text().splitlines()]
        assert len(info)>=2
        originals=folder/"original.tsv"
        originals.write_text("sample\tcycles\tgraph\n"+"".join("\t".join(l)+"\n" for l in info))
        graphs=folder/"native.tsv"
        graphs.write_text("amplicon\tgraph\n"+"".join(Path(l[2]).name.removesuffix("_graph.txt")+"\t"+l[2]+"\n" for l in info))
        release=run("similarity-original",name+"-original",["--input",originals,"--ref","GRCh37","--data-repo",runtime/"data-repo",
                    "--script",runtime/"amplicon_similarity.py","--python",runtime/"bin/python","--expected-version","0.4.11"])
        masks=runtime/"data-repo/GRCh37"
        port=run("similarity",name+"-native",["--graphs",graphs,"--low-complexity",masks/"GRCh37_wgMapabilityExcludable.bed",
                 "--conserved",masks/"conserved.gain5.bed","--background",runtime/"resources/sorted_background_scores.txt"])
        source=folder/"out_amplicon_similarity_scores.tsv"
        original=compare_stock(source,release/"stock/AC_amplicon_similarity_scores.tsv",0)
        native=compare_stock(source,port/"similarity.tsv",3e-12)
        return (original,native)
    folders=sorted((stage/"stock").glob("pair*"))
    with ThreadPoolExecutor(max_workers=2) as pool:
        banks=list(pool.map(patient,folders))
    result=dict(package_sha256=sha,study_commands=3,GLASS_original_commands=len(folders),GLASS_native_commands=len(folders),
                GLASS_original_score_rows=sum(x[0][0] for x in banks),GLASS_native_score_rows=sum(x[1][0] for x in banks),
                GLASS_original_max_absolute_difference=max(x[0][1] for x in banks),GLASS_native_max_absolute_difference=max(x[1][1] for x in banks),
                P011=dict(two_sided_corrected_chi_square_p=p11,classes=table(jun/"classes.tsv")), R005_Fig3A=transitions,
                R005_Fig3B=figure3,R005_Table1=calls, GLASS=dict(**json.loads((stage/"glass.json").read_text()),
                transitions=gr,retention=retention))
    (prod/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if not isinstance(v,(list,dict))}))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("stage","jar","runtime"):
        ap.add_argument("--"+field,type=Path,required=True)
    a=ap.parse_args()
    validate(a.stage,a.jar,a.runtime)
