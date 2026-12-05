"""Reconcile published SEAK associations in the 161K analysis with the P154 methods and code."""
import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BOOK = "41588_2024_1919_MOESM4_ESM.xlsx"
CODE = "deeprvat-analysis.zip"
SHA = {BOOK:"9d788fe7a1b88001d3acd6db689bff876d8c94bb09124f81855e2bd36818b0c1",
       CODE:"06fbaef3ac961f9c82fae9102c0bce2c3f95f792974d59ed54544a3151639afe"}
CONDITIONAL = "deeprvat-analysis-main/figure2_association_testing_benchmark/figure2_conditional_analysis.Rmd"


def table(book,sheet,strings):
    out=[]
    for row in ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml")).findall(".//{*}row"):
        cells={}
        for cell in row:
            value=cell.findtext("{*}v")
            if value is not None:
                col=re.match("[A-Z]+",cell.attrib["r"]).group()
                cells[col]=strings[int(value)] if cell.get("t")=="s" else value
        if cells:
            out.append(cells)
    return out


def verify(originals):
    for name,expected in SHA.items():
        with (originals/name).open("rb") as handle:
            if hashlib.file_digest(handle,"sha256").hexdigest()!=expected:
                raise ValueError("Unexpected P154 release version")
    with ZipFile(originals/BOOK) as z:
        strings=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        traits=table(z,4,strings)
        discoveries=table(z,6,strings)
    with ZipFile(originals/CODE) as z:
        text=z.read("deeprvat-analysis-main/phenotypes.R").decode()
        names=text.split("phenotype_renamer = c(",1)[1].split(")",1)[0]
        aliases=dict(re.findall(r"""['"]([^'"]+)['"]\s*=\s*['"]([^'"]+)['"]""",names))
        code=z.read(CONDITIONAL).decode()
        for phrase in ("filter(Method == 'DeepRVAT')","burden_associations_common_variant_corrected.parquet",
                       "setdiff(quant_phenotypes, 'WHR_Body_mass_index_BMI_corrected')","n_genes = nrow(res_unconditional)"):
            if phrase not in code:
                raise ValueError("Author conditional analysis no longer matches release")
        missing_all_gene_inputs=not any(f.endswith(("all_results.parquet","burden_associations_common_variant_corrected.parquet")) for f in z.namelist())
    if [discoveries[0][k] for k in "ABCDEF"]!=["Trait","Gene symbol","Ensembl ID","P-value","P-value Conditional","Known from previous UKBB WES studies"]:
        raise ValueError("Unexpected S6 header")
    strata={row["A"]:row for row in traits[1:]}
    counts=Counter(); conditional=Counter(); missing=Counter(); known=Counter()
    distinct=set(); gene_traits=set(); nominal=[]; examples=[]
    for entry in discoveries[1:]:
        trait=aliases.get(entry["A"],entry["A"])
        data=strata[trait]
        if data["I"]!="Quantitative":
            raise ValueError("Unexpected binary phenotype in 161K S6 discovery table")
        key=(trait,entry["C"])
        if key in gene_traits:
            raise ValueError("Duplicate published association")
        gene_traits.add(key); distinct.add(trait)
        group="model_training_traits" if data["F"]=="1" else "additional_traits"
        counts[group]+=1; known[entry["F"]]+=1
        p=float(entry["D"]); nominal.append(p)
        cp=None
        if entry.get("E") in ("NA",None):
            missing[trait]+=1
        else:
            cp=float(entry["E"]);conditional[group]+=1
        if len(examples)<2:
            examples.append({"trait":trait,"gene":entry["B"],"published_nominal_p":p,"published_conditional_p":cp})
    return {
        "study":"P154","category":"Public positive-row readback from Supplementary Table 6; individual-level analysis is restricted.",
        "gene_trait_rows":len(gene_traits),"distinct_quantitative_traits":len(distinct),
        "model_training_traits":sum(strata[t]["F"]=="1" for t in distinct),"additional_traits":sum(strata[t]["F"]=="0" for t in distinct),
        "discoveries":counts,"previously_known":known["1"],"not_marked_previously_known":known["0"],
        "conditional_p_values_present":sum(conditional.values()),"conditional_by_group":conditional,
        "missing_conditional_by_trait":missing,"largest_released_unconditional_p":max(nominal),
        "first_two_source_rows":examples,"paper_source_sha256":SHA,
        "conditional_author_notebook":CONDITIONAL,"full_all_gene_pvalue_inputs_absent_from_code_archive":missing_all_gene_inputs,
        "family_wise_error_rate":"Author code uses alpha=0.05 and the original all-gene denominator. S6 contains discoveries; the 470K REGENIE test count is not used for these 161K data.",
        "separate_analyses":["S6 gives SEAK tests of one gene-impairment score, not gene-level p values for every burden/SKAT or Monti kernel comparator.",
                            "UK Biobank 470K Supplementary Table 9 and the genome-wide Zenodo CSV are REGENIE results.",
                            "The 63 binary traits were also assessed in a distinct comparison. The article reports excessive false positives with standard DeepRVAT on strongly imbalanced traits. S6 contains quantitative traits only."],
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(verify(a.originals),indent=2)+"\n",encoding="utf-8")
