"""Recompute reported IsoQuant metrics from measured SIRV/sequin mixtures and endogenous TPMs."""
import argparse
from collections import defaultdict
import csv
import io
import json
from pathlib import Path
import re
import statistics
import zipfile


def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def quant(path):
    data=rows(path)
    return {r["#feature_id"]:float(r["TPM"]) for r in data}


def rank(v):
    idx=sorted(range(len(v)),key=v.__getitem__);r=[0.]*len(v);i=0
    while i<len(idx):
        j=i+1
        while j<len(idx) and v[idx[i]]==v[idx[j]]:j+=1
        for k in idx[i:j]:r[k]=(i+j+1)/2
        i=j
    return r


def spear(x,y):
    return statistics.correlation(rank(x),rank(y))


def mrd(x,y):
    return statistics.mean(2*abs(a-b)/(a+b) for a,b in zip(x,y))


def tpm(v):
    s=sum(v);return [x/s*1e6 for x in v]


def truth(path):
    rr=rows(path)
    ids={x for r in rr for x in r["compatible_tx"].split(",")}
    chains={r["intron_positions"] for r in rr if r["intron_positions"]!="NA"}
    return ids,chains


def chains(gtf,expressed):
    groups=defaultdict(list)
    for line in gtf.read_text().splitlines():
        if line.startswith("#"):continue
        f=line.split("\t")
        if f[2]!="exon":continue
        tx=re.search('transcript_id "([^"]+)"',f[8])[1]
        if tx in expressed:groups[(f[0],f[6],tx)].append((int(f[3]),int(f[4])))
    calls=set()
    for (chrom,strand,tx),exons in groups.items():
        exons=sorted(exons)
        if len(exons)>1:calls.add(",".join(f"{chrom}:{a[1]+1}-{b[0]-1}:{strand}" for a,b in zip(exons,exons[1:])))
    return calls


def report_tables(path):
    out=[]
    for value in re.findall(r'<script data-pagedtable-source type="application/json">(.*?)</script>',path.read_text(),re.S):
        item=json.loads(value);columns={str(v["name"][0]):v["label"][0] for v in item["columns"]}
        out.append([{(columns.get(k) or k):v for k,v in row.items()} for row in item["data"]])
    return out


def analyse(root):
    data=root/"data";refs=root/"refs";spike=data/"sirv"/"report_data";results={};comparisons=[]
    with zipfile.ZipFile(refs/"41467_2024_51584_MOESM7_ESM.zip") as z:
        def panel(i):
            return list(csv.DictReader(io.StringIO(z.read("Source_Data/Supplementary_Fig_3"+i+".txt").decode()),delimiter="\t"))
        def test(name,actual,reported,tol=1e-12):
            delta=abs(actual-float(reported));assert delta<=tol,(name,actual,reported)
            comparisons.append(dict(field=name,value=actual,published=float(reported),difference=delta,tolerance=tol))
        ids,correct=truth(data/"sirv/correct.tsv");short_ids,short=truth(data/"sirv/insufficient.tsv");long_ids,long_chains=truth(data/"sirv/over.tsv")
        insufficient=quant(spike/"isoquant_cdna_insufficient_transcript_tpm.tsv")
        expressed={k for k,v in insufficient.items() if v>0}
        observed=chains(spike/"isoquant_cdna_insufficient_extended_annotations.gtf",expressed)
        tp=len(observed&correct);fp=len(observed-correct);fn=len(correct-observed)
        precision=tp/(tp+fp);recall=tp/(tp+fn)
        values={"Precision":precision,"Recall":recall,"F1":2*tp/(2*tp+fp+fn)}
        for r in panel("c"):
            if r["tool"]=="IsoQuant":test("S3c-"+r["metric"],values[r["metric"]],r["value"])
        counts=dict(TP=tp,TP_KNOWN=len(short&observed),TP_NOVEL=len((correct-short)&observed),FP=fp,FN=fn,FN_KNOWN=len(short-observed),FN_NOVEL=len((correct-short)-observed))
        for r in panel("d"):
            if r["tool"].startswith("IsoQuant"):test("S3d-"+r["class"],counts[r["class"]],r["count"])
        for r in report_tables(refs/"reports-sirv_benchmarks.html")[0]:test("SIRV-rendered-"+r["_rn_"],counts[r["_rn_"]],r["IsoQuant"])
        o=quant(spike/"isoquant_cdna_over_transcript_tpm.tsv")
        weighted=sum(v for k,v in o.items() if k in ids)/sum(o.values())
        for r in panel("e"):
            if r["tool"]=="IsoQuant":test("S3e-correct-annotation-TPM-fraction",weighted,r["read_precision"])
        results["SIRV"]=dict(correct_SIRVs=sum(i.startswith("SIRV") for i in ids),reduced_SIRVs=sum(i.startswith("SIRV") for i in short_ids),over_SIRVs=sum(i.startswith("SIRV") for i in long_ids),
                correct_total_ids=len(ids),correct_multi_exon_chains=len(correct),reduced_multi_exon_chains=len(short),prediction_chains=len(observed),classes=counts,using_correct_and_ERCC_ids_weighted_TPM=weighted)
        sequin=data/"sequin"/"report_data";mix=rows(sequin/"sequin_transcripts.tsv");scores={}
        obs=[];truths=[]
        for m in ["A","B"]:
            pred=quant(sequin/("isoquant_mix"+m+"_ont_transcript_tpm.tsv"))
            a=[pred.get(r["NAME"],0.) for r in mix];b=tpm([float(r["MIX_"+m]) for r in mix]);obs+=a;truths+=b
            scores["mix_"+m]={"corr_spearman":spear(a,b),"mean_rel_diff":mrd(a,b),"positive_calls":sum(x>0 for x in a)}
        scores["both"]={"corr_spearman":spear(obs,truths),"mean_rel_diff":mrd(obs,truths)}
        for r in panel("b"):
            if r["tool"]=="IsoQuant":
                for metric in ["corr_spearman","mean_rel_diff"]:test("S3b-"+r["mix"]+"-"+metric,scores[r["mix"]][metric],r[metric])
        tables=report_tables(refs/"reports-sequin_benchmarks.html")
        for vals,kind in zip(tables,["corr_spearman","mean_rel_diff"]):
            for r in vals:
                if r["tool"]=="IsoQuant":test("sequin-rendered-"+r["mix"]+"-"+kind,scores[r["mix"]][kind],r["value"],5.1e-8)
        results["sequin"]=dict(known_concentrations=len(mix),scores=scores)
    human=data/"pacbio/report_data";all_ids=set((data/"pacbio/author-transcript-universe.txt").read_text().splitlines())
    illumina={r["transcript_id"].split(".")[0]:float(r["TPM"]) for r in rows(human/"illumina_ENCFF485OUK.tsv") if r["transcript_id"].startswith("ENST") and float(r["TPM"])>1 and r["transcript_id"].split(".")[0] in all_ids}
    axis=list(illumina);i=tpm([illumina[k] for k in axis])
    pb=quant(human/"isoquant_ENCFF450VAU_transcript_tpm.tsv");ont=quant(human/"isoquant_NA12878_ONT_transcript_tpm.tsv")
    p=tpm([pb.get(k,0.) for k in axis]);o=tpm([ont.get(k,0.) for k in axis])
    cor=dict(pacbio_illumina=spear(p,i),ont_illumina=spear(o,i),pacbio_ont=spear(p,o))
    for r in report_tables(refs/"reports-pacbio_benchmarks.html")[0]:
        if r["tool"]=="IsoQuant":
            for k,v in cor.items():test("GM12878-rendered-"+k,v,r[k],5.1e-8)
    results["GM12878"]=dict(original_universe=len(all_ids),illumina_TPM_strictly_above_one=len(i),pacbio_positive=sum(v>0 for v in p),
                             ONT_positive=sum(v>0 for v in o),correlations=cor,
                             interpretation="Cross-platform concordance on the same cell line; Illumina abundances are an experimental comparator.")
    out=dict(status="PASS",publication="10.1038/s41467-024-51584-3",input_data="10.5281/zenodo.8180604",authors_code="e91a408d7c9994241dc96040edb228ca8659028d",
             observed_metrics=results,comparisons=comparisons,total_published_comparisons=len(comparisons),all_within_reported_precision=True)
    (root/"REVIEW-EXTERNAL.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("root",type=Path);analyse(ap.parse_args().root)
