"""Read the public simulated GWAS controls and upstream real-data summary tables independently of MiXeR."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics


def checksum(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def rows(path):
    with path.open(newline="",encoding="utf-8") as f: return list(csv.DictReader(f,delimiter="\t"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bench",type=Path,required=True)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--runtime",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();bench=a.bench;refs=a.refs
    panel=refs/"reference/ldsc/1000G_EUR_Phase3_plink"
    hap=refs/"reference/hapgen"
    with (hap/"chr21.fam").open() as f:npeople=sum(1 for _ in f)
    with (hap/"chr21.bim").open() as f:nmarkers=sum(1 for _ in f)
    with (panel/"1000G.EUR.QC.21.bim").open() as f:ld_names={line.split()[1] for line in f}
    pruning={}
    for rep in (1,2):
        with (panel/f"1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep{rep}.snps").open() as f:pruning[rep]=ld_names.intersection(line.strip() for line in f)
    traits=[];causal=[]; input_hashes={}
    for i in (1,2):
        prefix=f"partial.{i}"
        truth=rows(bench/(prefix+".causals"));effects={}
        for row in truth:
            nonzero=[float(v) for k,v in row.items() if k.startswith("BETA_c") and float(v)!=0]
            if nonzero: effects[row["SNP"]]=sum(nonzero)
        causal.append(effects)
        candidate=bench/(prefix+".sumstats");glm=bench/f"{prefix}.trait{i}.glm.linear"
        in_panel=0;finite=0;cmp=0;counts=set();seen=set();tested_alleles=Counter()
        with candidate.open() as summary,glm.open() as raw:
            import itertools
            for x,y in itertools.zip_longest(csv.DictReader(summary,delimiter="\t"),csv.DictReader(raw,delimiter="\t")):
                if not x or not y or (x["SNP"],x["A1"],x["A2"],x["N"],x["Z"])!=(y["ID"],y["REF"],y["ALT"],y["OBS_CT"],y["T_STAT"]):
                    raise ValueError("Summary values differ from released conversion protocol")
                cmp+=1;seen.add(x["SNP"]);counts.add(int(x["N"]));in_panel+=x["SNP"] in ld_names
                tested_alleles["REF" if y["A1"]==y["REF"] else "ALT" if y["A1"]==y["ALT"] else "other"]+=1
                try: finite+=math.isfinite(float(x["Z"]))
                except ValueError: pass
        if len(seen)!=cmp or counts!={10000}:raise ValueError("Unexpected duplicate or sample count")
        traits.append(dict(trait=i,simulated_nonzero_effects=len(effects),gwas_rows=cmp,finite_z=finite,
                           summary_rows_matching_ld=in_panel,sample_sizes=sorted(counts),plink_tested_allele=dict(tested_alleles)))
        for f in (candidate,glm,bench/(prefix+".causals")):input_hashes[f.name]=checksum(f)
    a1,a2=causal;common=a1.keys()&a2.keys();sets=[len(a1)-len(common),len(a2)-len(common),len(common)]
    if (npeople,nmarkers,sets)!=(10000,149454,[50,50,50]):raise ValueError("Simulated planted composition differs")
    pheno=rows(bench/"partial.pheno");pheno_file=bench/"partial.pheno";input_hashes[pheno_file.name]=checksum(pheno_file)
    phenocorr=statistics.correlation([float(v["trait1"]) for v in pheno],[float(v["trait2"]) for v in pheno])
    source=refs/"usecases/mixer_real"
    unit=rows(source/"SCZ_and_INT.fit.csv");bi=rows(source/"SCZ_vs_INT.csv")[0];error={}
    for i,(un,bio) in enumerate(zip(unit,("SCZ.fit.json","INT.fit.json")),1):
        if un["fname"]!=bio:raise ValueError("Unexpected source trait order")
        for field,total in (("pi","pi"),("nc@p9","nc@p9")):
            if field=="pi": names=(f"pi{i} (mean)","pi12 (mean)")
            else: names=(f"nc{i}@p9 (mean)","nc12@p9 (mean)")
            expected=float(un[total+" (mean)"])
            observed=sum(float(bi[x]) for x in names)
            error[f"trait{i}_{field}"]=abs(observed-expected)
            if abs(observed-expected)>1e-9:raise ValueError("Univariate and bivariate deposited mean totals disagree")
    source_paths=["precimed/mixer.py","precimed/mixer_figures.py"]+["precimed/mixer/"+x.name for x in sorted((a.runtime/"precimed/mixer").glob("*.py"))]
    for file in source_paths:
        if checksum(a.runtime/file)!=checksum(refs/"software"/file): raise ValueError("Runtime source differs from pinned Git: "+file)
    published_fig=refs/"usecases/mixer_simu/mixer_simu_partial.png"
    receipt=dict(status="PASS",simulator=dict(seed=123,people=npeople,genotypes=nmarkers,ld_reference_snps=len(ld_names),
             trait1_only_trait2_only_shared=sets,shared_effect_pearson=statistics.correlation([a1[g] for g in sorted(common)],[a2[g] for g in sorted(common)]),
             shared_effect_concordant=sum(a1[g]*a2[g]>0 for g in common),phenotype_pearson=phenocorr,
             chromosome21_pruned_markers={str(k):len(v) for k,v in pruning.items()},
             chromosome21_prune_replicate_intersection=len(pruning[1]&pruning[2]),traits=traits,input_sha256=input_hashes),
             published_scz_int=dict(source_sha256={x.name:checksum(x) for x in (source/"SCZ_and_INT.fit.csv",source/"SCZ_vs_INT.csv")},
               algebraic_difference=error,univariate=unit,bivariate=bi,
               check="The published exclusive and shared causal-fraction and 90%-heritability count means reconstruct both source univariate totals."),
             published_simulation_figure=dict(sha256=checksum(published_fig),reported_mean_thousands=[0.02,0.02,0.02],
               printed_standard_deviation_thousands=[0.00,0.00,0.00],genetic_correlation=-0.17,
               scope="Visually transcribed chr21 partial simulation, 20 pruning replicates, two decimal places in thousands. Output counts refer to 90% of SNP heritability."),
             original_cli_python_files_matching_public_commit=len(source_paths))
    a.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
