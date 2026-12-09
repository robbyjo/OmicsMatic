"""Verify P107's cohort software, published sample/QC denominators and archived analysis commands."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import zipfile

import openpyxl

WORKBOOK="41588_2026_2713_MOESM4_ESM.xlsx"
ZIP="APOEstratGWAS-v1.0.zip"
STRATA=["e22+e32","e33","e44+e43","e44"]


def audit(sources):
    wb=sources/WORKBOOK
    ar=sources/ZIP
    if hashlib.sha256(wb.read_bytes()).hexdigest()!="7d398726e5627538ce89f4165de166114b6fda7073c10d294a5a3313fb32a1d3":
        raise ValueError("Study workbook changed")
    if hashlib.sha256(ar.read_bytes()).hexdigest()!="cabc4b9078ef17d81249d02b3042226e1688389440e44859ce7846629c88bcad":
        raise ValueError("Author release changed")
    w=openpyxl.load_workbook(wb,data_only=True,read_only=True)
    def rows(sheet,n):
        return list(sheet.iter_rows(max_row=n,max_col=9,values_only=True))
    roles={}
    for i,line in enumerate(rows(w.worksheets[2],19)[5:13],6):
        cohort,array,imp,software,covs,interaction=[x.strip() if isinstance(x,str) else x for x in line[1:7]]
        roles[cohort]=dict(source_row=i,microarray=array,imputation_panel=imp,gwas=software,
                           additional_covariates=covs,carrier_interaction=interaction)
    footnotes={str(i):line[2] for i,line in enumerate(rows(w.worksheets[2],19)[16:19],17)}
    demographic={}
    t1=rows(w.worksheets[1],68)
    for start in (4,17,30,43,56):
        tag=t1[start-1][1].replace("APOE ","")
        demographic[tag]={}
        for line in t1[start+2:start+10]:
            name="ADSP" if line[1]=="ADSP-EUR" else line[1]
            if name not in roles:
                raise ValueError("Unmatched cohort in Table 1: "+str(name))
            demographic[tag][name]={"source_cohort":line[1],"total":line[2],"cases":line[6],"controls":line[7]}
    primary={}
    sensitivity={}
    differences=[]
    for index,stratum in enumerate(STRATA,3):
        sheet=w.worksheets[index]
        block=rows(sheet,31)
        primary[stratum]={"sheet":sheet.title,"adjustment":block[3][2],"cohorts":{}}
        for row in range(8,16):
            line=block[row-1]
            name=line[1]
            info=dict(sheet_row=row,cases=line[2],controls=line[3],lambda_mac_info=line[4],
                      lambda_maf_above_1pct=line[5],variants=line[6])
            primary[stratum]["cohorts"][name]=info
            counts=demographic[stratum][name]
            if all(isinstance(x,int) for x in [info["cases"],info["controls"],counts["cases"],counts["controls"]]) and (info["cases"],info["controls"])!=(counts["cases"],counts["controls"]):
                differences.append({"stratum":stratum,"cohort":name,"table1":[counts["cases"],counts["controls"]],
                                    "qc_table":[info["cases"],info["controls"]]})
        primary[stratum]["source_total_row"]=[block[16][j] for j in range(2,7)]
        if block[19][1]=="Sensitivity analysis":
            data={}
            for row in range(26,31):
                line=block[row-1]
                if line[1]:
                    data[line[1]]=dict(sheet_row=row,cases=line[2],controls=line[3],lambda_mac_info=line[4],
                                       lambda_maf_above_1pct=line[5],variants=line[6])
            sensitivity[stratum]={"adjustment":block[21][2],"printed_header":block[23][2],"cohorts":data}
    code={}
    with zipfile.ZipFile(ar) as z:
        for name in z.namelist():
            if name.endswith("/"):
                continue
            raw=z.read(name)
            commands=[shlex.split(line) for line in raw.decode().splitlines() if line.startswith("snptest_v")]
            code[name.split("/")[-1]]={"sha256":hashlib.sha256(raw).hexdigest(),"snptest_commands":commands}
    ordinary,=code["1_GWAS_ANALYSIS"]["snptest_commands"]
    interaction,=code["3_INTERACTION_GWAS_ANALYSIS"]["snptest_commands"]
    for command in (ordinary,interaction):
        assert command[0]=="snptest_v2.5.6"
        for key,value in (("-frequentist","1"),("-method","newml"),("-genotype_field","GP"),("-minimum_predictor_count","1")):
            assert command[command.index(key)+1]==value
    assert ordinary[ordinary.index("-cov_names")+1:-1]==["age","sex","genotyping_center"]+["PC%d"%i for i in range(1,21)]
    assert interaction[-2:]==["-interaction","e4_interact"]
    assert len(roles)==8 and sum("SNPTEST" in r["gwas"] for r in roles.values())==3
    assert len(demographic)==5 and all(len(k["cohorts"])==8 for k in primary.values())
    return {"paper":"P107","cohort_roles":roles,"table2_footnotes":footnotes,"table1_reported_counts":demographic,
            "published_cohort_QC":primary,"published_age_sensitivity_QC":sensitivity,
            "table1_vs_QC_differences_where_both_numeric":differences,"author_examples":code,
            "case_definition":"Clinical Alzheimer disease. Exclude controls younger than 60; retain all cases.",
            "APOE_grouping":"Imputed rs7412 and rs429358; exclude discordant APOE calls when typed data available.",
            "study_QC":{"absolute_beta_max":5,"info_min":0.3,"require_finite_beta_se_p":True,
                        "unbalanced_MAC_info_strictly_above":5,"unbalanced_MAC_info":"2*min(cases,controls)*MAF*INFO",
                        "meta_heterogeneity_p_min":5e-8,"min_passing_among_EADB_FinnGen_UKB":2},
            "label_checks":["The e33/e44 age-sensitivity worksheet headers display e44+e43.",
                            "The e44+e43 EADB age-sensitivity row reverses the main case/control counts.",
                            "The e22+e32 total row prints inflation values 1002 and 1005; retained as printed.",
                            "Bonn has no reported numbers in e22+e32 or e44 QC.",
                            "The combined e44+e43 primary and sensitivity tables explicitly add APOE4 allele count."]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("sources",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    result=audit(a.sources)
    with a.output.open("x",encoding="utf-8",newline="\n") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
