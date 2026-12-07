"""Verify upstream split, LD, fitted parameters, GO statistics, annotation and MAGMA against the packaged run."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def lines(path):
    source=gzip.open if path.name.endswith(".gz") else open
    with source(path, "rt") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def count_numeric(obj):
    if isinstance(obj,dict):
        return sum(count_numeric(x) for x in obj.values())
    if isinstance(obj,list):
        return sum(count_numeric(x) for x in obj)
    return int(isinstance(obj,(float,int)) and not isinstance(obj,bool))


def scientific_controls(table, toy, standard_errors):
    rows={r["GO"]:r for r in lines(table)}
    members=defaultdict(list)
    for r in lines(toy/"go-file-geneset.csv"):
        members[r["GO"]].append(r["GENE"])
    require(set(rows)==set(members)|{"base"}, "Lost or added label in original table")
    coding=rows["coding_genes"]
    denominator=float(coding["h2_base"])/float(coding["h2"])
    full_genes=[(r["GO"],int(r["FROM"])-10000,int(r["TO"])+10000) for r in lines(toy/"go-file-gene.csv")
                if r["GO"] not in ("base","coding_genes")]
    overlaps={g:{h for h,x,y in full_genes if x<b and y>a} for g,a,b in full_genes}
    errors=defaultdict(float)
    for term,r in rows.items():
        f=lambda k:float(r[k])
        errors["enrichment"]=max(errors["enrichment"],abs(f("enrich") - f("h2")/f("h2_base")*denominator))
        if standard_errors:
            errors["normalized_standard_error"]=max(errors["normalized_standard_error"],
                        abs(f("se_enrich") - f("se_h2")/f("h2_base")*denominator))
        else:
            require(r["se_enrich"]==r["se_h2"]=="","Zero-sample uncertainty did not remain undefined")
        if term=="base":
            require(all(r[k]=="" for k in ["NGENES","loglike_diff","loglike_aic","loglike_df"]),
                    "Unexpected stats in upstream reference row")
            continue
        gene_list=members[term]
        require(f("NGENES")==len(gene_list), "Gene count mismatch")
        observed_df=len(set().union(*(overlaps[g] for g in gene_list)))
        require(f("loglike_df")==observed_df, "Effective gene count differs")
        errors["likelihood_gain"]=max(errors["likelihood_gain"],
                                      abs(f("loglike_diff")-sum(float(rows[g]["loglike_diff"]) for g in gene_list)))
        errors["aic_difference"]=max(errors["aic_difference"],abs(f("loglike_aic")-2*(f("loglike_diff")-observed_df)))
    require(max(errors.values()) < 1e-12,"Independent original GO identities differ")
    return dict(rows=len(rows),source_memberships=sum(map(len,members.values())),member_sets=len(members),
                standard_errors_reported=standard_errors,blank_numeric_cells=sum(v=="" for r in rows.values() for v in r.values()),
                max_absolute_errors=dict(errors),coding_genes_h2=float(coding["h2"]),coding_genes_baseline_h2=float(coding["h2_base"]),
                coding_genes_enrichment=float(coding["enrich"]))


def equivalent(left, right):
    a=left.read_bytes()
    b=right.read_bytes()
    require(a==b,"Changed upstream product: "+str(left)+" vs "+str(right))
    return dict(bytes=len(a),sha256=hashlib.sha256(a).hexdigest())


def status(folder):
    rec=json.loads((folder/"analysis-status.json").read_text())
    require(rec["exit_code"]==0 and rec["status"].startswith("completed"),"Incomplete packaged operation "+str(folder))
    return rec["status"]


def models(direct, packaged, names):
    out={}
    skip={"argsfile","out","lib","log","bim_file","ld_file","loadlib_file","savelib_file","trait1_file","extract",
          "annot_file","annot_file_test","go_file","go_file_test","load_params_file","load_baseline_params_file",
          "weights_file","time_started","time_finished","time_finished_fit","func"}
    for name in names:
        first=direct/(name+".json")
        folder=packaged/name
        sec=folder/"original/model.json"
        a=json.loads(first.read_text())
        b=json.loads(sec.read_text())
        require(set(a)==set(b) and all(a[k]==b[k] for k in a if k!="options"), "Scientific model differs: "+name)
        ao={k:v for k,v in a["options"].items() if k not in skip}
        bo={k:v for k,v in b["options"].items() if k not in skip}
        require(ao==bo,"Effective scientific options differ: "+str({k:(v,bo.get(k)) for k,v in ao.items() if bo.get(k)!=v}))
        cols=a["params"]
        entry=dict(scientific_parameter_values=count_numeric(cols),scientific_model_options_equal=len(ao),
                   estimated_annotation_effects=len(cols["sig2_annot"]),estimated_gene_effect_entries=len(cols["sig2_gene"]),
                   tag_SNPs=ao["num_tag"],sum_weights=ao["sum_weights"],adam_epochs=sum(ao["adam_epoch"]),
                   se_draws=ao["se_samples"],status=status(folder),files={})
        for suffix in ("weights","snps.csv","go_test_enrich.csv","annot_test_enrich.csv"):
            f=direct/(name+"."+suffix)
            if f.exists():
                entry["files"][suffix]=equivalent(f,folder/("original/model."+suffix))
                if suffix=="go_test_enrich.csv":
                    require(f.read_bytes()==(folder/"results.tsv").read_bytes(),"Adapter result table altered")
        out[name]=entry
    return out


def check(direct, pkg, defaults, pkg_defaults, toy, jar):
    for folder in (direct,pkg,defaults,pkg_defaults):
        require((folder/"COMPLETE").exists(),"Incomplete benchmark "+str(folder))
    result=dict(status="PASS",source_commit="ab28c098d5394b1c95c0f3494915da4e825e0d3e",
                jar_sha256=digest(jar),jar_bytes=jar.stat().st_size,fixture_samples=503,traits={})
    for trait in ("trait1","trait2"):
        full=lines(toy/(trait+".sumstats.gz"))
        require(len(full)==34958 and len({r["SNP"] for r in full})==34958 and {r["N"] for r in full}=={"503"},
                "Unexpected original trait source")
        n={}
        for chrom in (21,22):
            target=[r for r in full if int(r["CHR"])==chrom]
            path=direct/(trait+".chr"+str(chrom)+".sumstats.gz")
            cmp=pkg/(trait+"split")/"original"/("trait.chr"+str(chrom)+".sumstats.gz")
            require(target==lines(path)==lines(cmp),"Data changed when partitioned by chromosome")
            n[str(chrom)]=len(target)
        result["traits"][trait]=dict(source_variants=len(full),per_chromosome=n,fields=len(full[0]),package_status=status(pkg/(trait+"split")))
    result["binary_ld"]={str(chrom):equivalent(direct/("reference.chr"+str(chrom)+".bin"),
                       pkg/"prepare/original"/("reference.chr"+str(chrom)+".bin")) for chrom in (21,22)}
    result["ld_package_status"]=status(pkg/"prepare")
    result["upstream_pruning_marker_count"]=len((direct/"toy.chr@.snps").read_text().splitlines())
    result["upstream_test_models"]=models(direct,pkg,("trait1base","trait2base","full","no-se","annot"))
    result["default_workflow_models"]=models(defaults,pkg_defaults,("baseline","full"))
    result["gene_set_algebra"]={label:scientific_controls(base/(name+".go_test_enrich.csv"),toy,use_se)
                               for label,base,name,use_se in (("upstream",direct,"full",True),("zero_se",direct,"no-se",False),
                               ("annot",direct,"annot",True),("default",defaults,"full",True))}
    regular=lines(direct/"full.go_test_enrich.csv")
    zero=lines(direct/"no-se.go_test_enrich.csv")
    pointcols=set(regular[0])-{"se_h2","se_enrich"}
    require(all(all(a[k]==b[k] for k in pointcols) for a,b in zip(regular,zero)),"Zero-draw requested changed point estimates")
    result["annotation_rows"]=len(lines(direct/"annot.annot_test_enrich.csv"))
    maga={}
    for suffix in ("step1.genes.annot","step2.genes.out","step2.genes.raw","gsa.out"):
        f=direct/("magma."+suffix)
        counterpart=pkg/"magma/original"/f.name
        maga[suffix]=equivalent(f,counterpart)
    mma=lambda f:[r.split() for r in f.read_text().splitlines() if r.strip() and not r.startswith("#")]
    expect=mma(direct/"magma.gsa.out")
    require(len(expect)==71,"Unexpected MAGMA set count")
    require(len(mma(direct/"magma.step2.genes.out"))==11,"Unexpected MAGMA gene count")
    source_sets=sum(1 for row in (direct/"sets.annot").read_text().splitlines() if row.strip())
    result["magma"]=dict(version="1.10",gene_rows=10,source_sets=source_sets,tested_sets=70,
                         omitted_single_gene_sets=source_sets-70,status=status(pkg/"magma"),files=maga)
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("direct","packaged","defaults","packaged-defaults","toy","jar","out"):
        ap.add_argument("--"+n,type=Path,required=True)
    a=ap.parse_args()
    rec=check(a.direct,a.packaged,a.defaults,a.packaged_defaults,a.toy,a.jar)
    a.out.write_text(json.dumps(rec,indent=2)+"\n")
