"""Retrieve immutable original sources and audit the scope of the P244 author deposit."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request
import zipfile


GITHUB = "https://raw.githubusercontent.com/aomdahl/gleanr_workflow/"
PAPER_CODE = "3f9772e01c6401743ed5be2992b8cc9eeb5c2302"
REFERENCE_CODE = "bbda8297ed2e26d11cbdb71ade1641f3989cbf31"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12461026.2/"
MEMBER = "GLEANR_analysis_results/PanUKBB_137_trait_analysis/GLEANR/factorization/"
SCRIPTS = {
    "figure.Rmd":"manuscript_analyses/figure_scripts/Fig4EF_S18-S20_platelet_factor_enrichments.Rmd",
    "marker-selection.R":"manuscript_analyses/figure_scripts/fig_selection_blood_enrichment.R",
    "getTopGenes_helper.R":"src/getTopGenes_helper.R", "factorEvaluationHelper.R":"src/factorEvaluationHelper.R",
    "evaluate_gleanr_permutations.R":"src/evaluate_gleanr_permutations.R",
}
ORIGINS = {
    "GLEANR_analysis_results.zip":"https://zenodo.org/api/records/15190916/files/GLEANR_analysis_results.zip/content",
    "PMC12461026.2.xml":PMC+"PMC12461026.2.xml",
    "NIHMS2111310-supplement-Data_tables.xlsx":PMC+"NIHMS2111310-supplement-Data_tables.xlsx",
    "NIHMS2111310-supplement-Supplemental_material.pdf":PMC+"NIHMS2111310-supplement-Supplemental_material.pdf",
    "latent.loadings.txt":GITHUB+REFERENCE_CODE+"/results/panUKBB_complete_41K_final/latent.loadings.txt",
    "latent.factors.txt":GITHUB+REFERENCE_CODE+"/results/panUKBB_complete_41K_final/latent.factors.txt",
    "PanglaoDB_markers_27_Mar_2020.tsv.gz":"https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz",
    "PanglaoDB_Augmented_2021.gmt":"https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=PanglaoDB_Augmented_2021",
    "analytical_functions.R":"https://raw.githubusercontent.com/cran/pathviewr/7786a1408885b319061d9d7b4907227b116402a8/R/analytical_functions.R",
    **{k:GITHUB+PAPER_CODE+"/"+v for k,v in SCRIPTS.items()},
}


def digest(path,algo="sha256"):
    with path.open("rb") as r:return hashlib.file_digest(r,algo).hexdigest()


def main(a):
    a.refs.mkdir(parents=True,exist_ok=True)
    sources=[]
    for name,url in ORIGINS.items():
        path=a.refs/name
        if not path.exists():
            with urllib.request.urlopen(url,timeout=180) as r,path.open("xb") as out:
                shutil.copyfileobj(r,out,4<<20)
        sha=digest(path)
        if name in SCRIPTS:
            with urllib.request.urlopen(url,timeout=60) as hist:
                if hashlib.file_digest(hist,"sha256").hexdigest()!=sha:raise ValueError("Historical script differs: "+name)
        sources.append(dict(name=name,origin=url,bytes=path.stat().st_size,sha256=sha))
    original=a.refs/"GLEANR_analysis_results.zip"
    if digest(original,"md5")!="c861d49ff4b3e85887a97d98911e0a10":raise ValueError("Zenodo MD5 mismatch")
    with zipfile.ZipFile(original) as z:
        names=z.namelist()
        exact={}
        for n in ("latent.loadings.txt","latent.factors.txt"):
            with z.open(MEMBER+n) as raw:exact[n]=hashlib.file_digest(raw,"sha256").hexdigest()==digest(a.refs/n)
        rawname=MEMBER+"panUKBB_complete_41K_final_dat.RData"
        if a.extract_model:
            with z.open(rawname) as raw,a.extract_model.open("xb") as out:shutil.copyfileobj(raw,out,4<<20)
        if not all(exact.values()):raise ValueError("Model text outputs disagree across deposits")
        if any(n.endswith(("enrichment_results.tsv","panglao_genes.txt","platelet_diseases_gene_lists.txt")) for n in names):
            raise ValueError("Reinspect previously unavailable inputs")
    receipt={"status":"PASS","article_doi":"10.1016/j.ajhg.2025.07.003","code_at_manuscript_publication":PAPER_CODE,
        "inspected_workflow_revision":REFERENCE_CODE,"zenodo_doi":"10.5281/zenodo.15190916",
        "author_deposit_members":len(names),"zenodo_and_repository_text_outputs_byte_identical":exact,
        "source_files":sources,"unreported_version":"The paper and Fig S20 script do not specify the original ashr package version."}
    a.out.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("refs","out"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--extract-model",type=Path)
    main(p.parse_args())
