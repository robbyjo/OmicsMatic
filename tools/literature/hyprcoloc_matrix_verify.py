"""Replay the two published R002 data transformations and validate the released SNP sets."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import subprocess
from collections import defaultdict
from pathlib import Path

ENDPOINTS = ["E4_HYPERCHOL", "E4_LIPOPROT", "I9_CHD", "K11_CHOLELITH"]
DIGESTS = {
    "hyprcoloc_genewise2.R": "2cbb5d637c663a6f56b931e97dc412b413a16b3c8dd98cb50fe11033dfae9ea4",
    "hyprcoloc_genewise.R": "c3c4f32ec7719446ef3ed975e88b17abaa0ff1819f2c4f6158234ff13b40e2d4",
    "hyprcoloc_gwas2.R": "685ce56c581a887b2fa942e12ac0aff690d17b4f62d314d1e60129836db10633",
    "R002-released-snpscores.txt.gz": "f2cbdd2b309da99f106dc725f9b8690a389acf4f1bfe289030c10fb8e58db308",
}


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(path, header, records):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(records)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(args, directory, env=None):
    p = subprocess.run(list(map(str,args)), cwd=directory, env=env, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stdout[-800:] + p.stderr[-2500:])


def matrices(file):
    with open(file, newline="") as f:
        r = csv.reader(f, delimiter="\t")
        return next(r)[1:], [(v[0],list(map(float,v[1:]))) for v in r]


def compare(a,b):
    ha,ra = a
    hb,rb = b
    assert ha==hb and [v[0] for v in ra]==[v[0] for v in rb], "Matrix axes differ"
    diff=max(abs(x-y) for (_,left),(_,right) in zip(ra,rb) for x,y in zip(left,right))
    assert diff < 5e-14, diff
    return {"variants":len(ra),"traits":len(ha),"cells":len(ha)*len(ra),"max_abs_difference":diff}


def check(args):
    d,source=args.work.resolve(),args.source.resolve()
    d.mkdir(parents=True,exist_ok=False)
    for name,key in DIGESTS.items():
        assert digest(source/name)==key,name
    jar=args.jar.resolve()
    cli=[args.java,"-jar",jar,"hyprcoloc"]
    controls={k:list(rows(args.inputs/(k+".tsv"))) for k in ENDPOINTS}
    def variant(r):
        return ":".join(r[k] for k in ("#chrom","pos","ref","alt"))
    fixed="gwas_locus source_file phenotype snp beta beta_se p".split()
    gene=Path("hyprcoloc/LociWiseSummaryStatsInput/ForColoc/GENE1.txt.gz")
    (d/gene).parent.mkdir(parents=True)
    def molecular(locus,endpoints):
        for endpoint in endpoints:
            for r in controls[endpoint]:
                yield [locus,"QTLs/QTLTools/"+endpoint+"/pass/stats","control",variant(r),r["beta"],r["sebeta"],r["pval"]]
    gene_rows=list(molecular("GENE1",ENDPOINTS))
    for endpoint in ENDPOINTS:
        perm=d/"QTLs"/"QTLTools"/endpoint/"PermutationPassForColoc.txt.gz"
        perm.parent.mkdir(parents=True)
        with gzip.open(perm,"wt") as f:
            f.write("phe_id adj_emp_pval\ncontrol:GENE1 0.001\nboundary:GENE1 0.01\n")
        r=controls[endpoint][0]
        gene_rows.append(["GENE1","QTLs/QTLTools/"+endpoint+"/pass/stats","control","zz-validation-duplicate",r["beta"],r["sebeta"],r["pval"]])
        # A trait exactly at the threshold has complete regional effects but must be excluded.
        for v in controls[endpoint]:
            gene_rows.append(["GENE1","QTLs/QTLTools/"+endpoint+"/pass/stats","boundary",variant(v),v["beta"],v["sebeta"],v["pval"]])
        gene_rows.append(["GENE1","QTLs/QTLTools/"+endpoint+"/pass/stats","boundary","zz-validation-duplicate",r["beta"],r["sebeta"],r["pval"]])
    table(d/gene,fixed,gene_rows)
    (d/"genes.txt").write_text(gene.as_posix()+"\n")
    table(d/"molecular.tsv",fixed,molecular("CASE_1_A_B_X",ENDPOINTS[:3]))
    gwas=[["chr"+r["#chrom"],r["pos"],"CASE_1_N_N_X",r["beta"],r["sebeta"],r["alt"],r["ref"]] for r in controls[ENDPOINTS[-1]]]
    table(d/"gwas.tsv","chrom start loci beta SE A1 A2".split(),gwas)
    entries,truth=[],{}
    for i,endpoint in enumerate(ENDPOINTS):
        for j,r in enumerate(controls[endpoint]):
            swap=(i+j)%2==0
            ref,alt=r["ref"],r["alt"]
            beta=float(r["beta"])
            entries.append([r["#chrom"],r["pos"],ref,alt,ref if swap else alt,alt if swap else ref,endpoint,-beta if swap else beta,r["sebeta"]])
            truth[variant(r),endpoint]=(beta,float(r["sebeta"]))
    table(d/"aligned.tsv","chr pos ref alt effect_allele other_allele trait beta se".split(),entries)
    command(cli+["prepare","--profile","aligned","--input","aligned.tsv","--build","GRCh38","--out","aligned"],d)
    result={"jar_sha256":digest(jar),"reference_sha256":DIGESTS,"matrix_profiles":{}}
    for i,name in enumerate(["betas","ses"]):
        ha,ra=matrices(d/"aligned"/(name+".tsv"))
        assert len(ra)==535 and len(ha)==4
        result["matrix_profiles"]["aligned-"+name]=compare((ha,ra),(ha,[(v,[truth[v,k][i] for k in ha]) for v,_ in ra]))
    # Capture the original matrices at the entry to inference, leaving the preparation expressions intact.
    capture='''hyprcoloc <- function(betas, ses, ...) {
        options(digits=17)
        for (key in c("betas","ses")) {
            m <- get(key)
            write.table(data.frame(variant=rownames(m),m,check.names=FALSE),paste0(Sys.getenv("CAPTURE"),"-",key,".tsv"),sep="\\t",quote=FALSE,row.names=FALSE)
        }
        quit(save="no",status=0)
    }'''
    for profile,script,rargs,jargs in [
        ("r002-gene","hyprcoloc_genewise2.R",["genes.txt","unused-clusters","unused-scores","unused-tier","0.01",""],["--input",gene,"--locus","GENE1","--permutations","QTLs/QTLTools"]),
        ("r002-gene-legacy","hyprcoloc_genewise.R",["genes.txt","unused-clusters","unused-scores",""],["--input",gene,"--locus","GENE1"]),
        ("r002-gwas","hyprcoloc_gwas2.R",["molecular.tsv","gwas.tsv","unused-clusters",""],["--input","molecular.tsv","--locus","CASE_1_X","--gwas","gwas.tsv"]),
    ]:
        s=(source/script).read_text()
        for expr in ["library(tidyverse)","library(hyprcoloc)"]:
            assert s.count(expr)==1
        s=s.replace("library(tidyverse)","\n".join("library("+x+")" for x in ["dplyr","tidyr","readr","stringr","tibble"]))
        (d/script).write_text(s.replace("library(hyprcoloc)",capture))
        command([args.rscript,"--vanilla",script]+rargs,d,{**os.environ,"CAPTURE":str(d/profile),"LC_ALL":"C"})
        command(cli+["prepare","--profile",profile]+jargs+["--out",profile],d)
        for name in ["betas","ses"]:
            result["matrix_profiles"][profile+"-"+name]=compare(matrices(d/profile/(name+".tsv")),matrices(d/(profile+"-"+name+".tsv")))
    published=source/"R002-released-snpscores.txt.gz"
    groups=defaultdict(list)
    for r in rows(published):
        groups[r["Locus"],r["ColocalizedCluster"]].append((r["snp"],float(r["FinemapPr"])))
    result["credible_sets"]={}
    for threshold in [.5,.95,.99]:
        dest=d/("scores-"+str(threshold))
        command(cli+["credible-set","--scores",published,"--threshold",threshold,"--out",dest],d)
        calculated=defaultdict(list)
        for r in rows(dest/"credible-sets.tsv"):
            calculated[r["locus"],r["iteration"]].append((r["variant"],float(r["probability"])))
        assert calculated.keys()==groups.keys()
        incomplete=0
        for key,records in groups.items():
            take=[]
            for pair in sorted(records,key=lambda v:-v[1]):
                if math.fsum(x[1] for x in take)>=threshold:
                    break
                take.append(pair)
            assert take==calculated[key],key
            incomplete+=math.fsum(x[1] for x in take)<threshold
        summary=list(rows(dest/"clusters.tsv"))
        assert len(summary)==len(groups) and sum(r["reached_threshold"]=="false" for r in summary)==incomplete
        result["credible_sets"][str(threshold)]={"groups":len(groups),"members":sum(map(len,calculated.values())),"insufficient_mass":incomplete}
    result["released_snp_rows"]=sum(map(len,groups.values()))
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ["jar","inputs","source","work"]:
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    check(parser.parse_args())
