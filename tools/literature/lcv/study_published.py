"""Recheck the article's LCV estimate, first-order GI model, sources and loadings."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SHEETS={"ST1":"sheet2.xml","ST2":"sheet3.xml"}
NS={"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_rows(book, name):
    strings=["".join(x.itertext()) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    sheet=ET.fromstring(book.read("xl/worksheets/"+SHEETS[name]))
    for row in sheet.findall(".//s:sheetData/s:row",NS):
        result={}
        for c in row:
            v=c.findtext("s:v",default="",namespaces=NS)
            col=re.match(r"[A-Z]+",c.attrib["r"]).group()
            result[col]=strings[int(v)] if v and c.get("t")=="s" else v
        yield result


def run(stage):
    ref=stage/"refs"; pdf=ref/"41588_2026_2735_MOESM1_ESM.pdf"
    text=" ".join((stage/"analysis/supplement.txt").read_text().split())
    pat=r"GCP = ([0-9.]+), posterior SE = ([0-9.]+), P = ([0-9.]+)"
    g,se,p=map(float,re.search(pat,text).groups())
    assert g==.23 and se==.09 and p==.01 and "GCP| < 0.6" in text
    with ZipFile(ref/"41588_2026_2735_MOESM4_ESM.xlsx") as z:
        traits={r["B"]:dict(name=r["A"],sample_n=int(r["D"]),pmid=r["E"],source=r["N"]) for r in read_rows(z,"ST1") if r.get("B") in ("GORD","GSD","IBS","PUD")}
        loadings={r["D"]:float(r["I"]) for r in read_rows(z,"ST2") if r.get("B")=="F_gastro" and r.get("C")=="=~"}
    assert set(traits)==set(loadings)=={"GORD","GSD","IBS","PUD"}
    with ZipFile(ref/"study-code.zip") as z:
        src=z.read("scripts/genomicSEM/commonfactor_GWAS.R")
        assert b"F_gastro =~ GORD + GSD + IBS + PUD" in src and b"estimation = \"DWLS\"" in src
        assert not any("lcv" in n.lower() for n in z.namelist())
        matching=[n for n in z.namelist() if not n.endswith("/") and re.search(rb"RunLCV|RunLCV\.R|Latent Causal Variable",z.read(n),re.I)]
        assert not matching
    out=dict(status="PASS",doi="10.1038/s41588-026-02735-3",trait_1="Als 2023 European depression, without 23andMe",
             trait_2="first-order GI common factor",genomic_sem="userGWAS DWLS, Q_SNP TRUE",constituents=traits,standardized_loadings=loadings,
             supplement=dict(locator="Supplementary Results lines 425–439",file=pdf.name,gcp=g,posterior_se=se,p_gcp_zero=p,
                 authors_term="posterior median",original_RunLCV_estimator="posterior mean",passes_nominal_two_sided_p05=p<.05,
                 passes_study_absolute_gcp_gt_0_6=abs(g)>.6),original_lcv_script_in_code_archive=False,
             original_first_order_factor_released=False,study_commonfactor_code_sha256=hashlib.sha256(src).hexdigest(),
             notes="The public second-order gastrointestinal–MDD summary statistics include depression in their construction. CAUSE's bidirectional model comparisons are different estimates.")
    (stage/"STUDY-PUBLISHED.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",type=Path);run(ap.parse_args().stage)
