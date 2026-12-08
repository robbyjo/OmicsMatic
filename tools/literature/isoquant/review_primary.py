"""Score actual IsoQuant models with the method authors' GffCompare conventions and verify Figure 2a."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile


def workbook(path):
    ns={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        ss=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        cells=ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//m:c",ns)
        return {c.get("r"):ss[int(v.text)] if c.get("t")=="s" else v.text for c in cells for v in c.findall("m:v",ns)}


def stats(path):
    text=path.read_text()
    def field(pattern):return re.search(pattern,text).group(1)
    q=int(field(r"Query mRNAs\s*:\s*(\d+)"));n=int(field(r"Reference mRNAs\s*:\s*(\d+)"));k=int(field(r"Matching transcripts:\s*(\d+)"))
    a,b=map(float,re.search(r"Transcript level:\s*([\d.]+)\s*\|\s*([\d.]+)",text).groups())
    assert round(100*k/q,1)==b and round(100*k/n,1)==a
    return dict(reported=q,truth=n,true_positive=k,recall_percent=a,precision_percent=b,
                f1_from_source_rounded_percent=2.*a*b/(100*(a+b)),f1_from_exact_counts=2.*k/(q+n))


def run(root,score,helper):
    data=root/"data/primary";refs=root/"refs";truth=root/"truth";models={}
    gff=root/"software/gffcompare-0.12.6.Linux_x86_64/gffcompare"
    for chem in ["R9","R10"]:
        for ann in ["reduced","expressed"]:
            name=chem+"-"+ann;models[name]={};where=truth/name
            if score:
                where.mkdir(exist_ok=True,parents=True)
                gtf=root/"direct"/name/"SIRV/SIRV.transcript_models.gtf"
                prefix=str(data/"SIRV_isoforms_multi-fasta-annotation")
                if ann=="reduced":
                    subprocess.run([sys.executable,str(helper),"--genedb",prefix,"--gtf",str(gtf),"--tool","isoquant","--output",str(where)],
                        env=dict(os.environ,PATH=str(gff.parent)+os.pathsep+os.environ["PATH"]),check=True)
                else:subprocess.run([str(gff),"-r",prefix+".expressed.gtf","-o",str(where/"isoquant.full.stats"),str(gtf)],check=True)
            for k in (["full","known","novel"] if ann=="reduced" else ["full"]):models[name][k]=stats(where/("isoquant."+k+".stats"))
    x=workbook(refs/"41587_2022_1565_MOESM4_ESM.xlsx")
    assert x["H2"]=="IsoQuant3" and x["N2"]=="IsoQuant" and x["G2"]=="IsoQuant"
    # The source workbook stores F1 computed from rounded precision and sensitivity.
    seen={};earlier={}
    for i,k in enumerate(["full","known","novel"]):
        for j,m in enumerate(["reported","recall_percent","precision_percent","f1_from_source_rounded_percent"]):
            row=3+i*4+j;v=models["R10-reduced"][k][m]
            assert abs(float(x["H"+str(row)])-v)<6e-10
            seen["H"+str(row)]=float(x["H"+str(row)])
            earlier["G"+str(row)]=float(x["G"+str(row)])
    for cell,m,factor in [("N3","precision_percent",.01),("N4","recall_percent",.01),("N5","f1_from_source_rounded_percent",1.)]:
        assert abs(float(x[cell])-models["R10-reduced"]["novel"][m]*factor)<6e-10
        seen[cell]=float(x[cell])
    try:from pypdf import PdfReader
    except ImportError:
        sys.path.insert(0,str(next((root/"software").glob("pypdf*.whl"))))
        from pypdf import PdfReader
    s=PdfReader(refs/"41587_2022_1565_MOESM1_ESM.pdf").pages[5].extract_text()
    figure=s.split("Supplementary Table 5.")[0];printed={}
    def last_column(pattern):return [float(v.split()[-1]) for v in re.findall(pattern,figure)]
    for label,pattern,metric in [("models",r"Total ([0-9. ]+)","reported"),
                      ("recall",r"Recall, % ([0-9. ]+)","recall_percent"),("precision",r"Precision, % ([0-9. ]+)","precision_percent"),
                      ("F1",r"F1-score ([0-9. ]+)","f1_from_source_rounded_percent")]:
        vals=last_column(pattern)
        assert len(vals)==3
        for k,v in zip(["full","known","novel"],vals):
            want=models["R10-reduced"][k][metric]
            assert abs(v-want)<(.005 if label=="F1" else 1e-9)
            printed[k+"_"+label]=v
    assert "26out of 69" in s and "23SIRVtranscripts hidden" in s
    release=json.loads((root/"source-files.json").read_text())["misnamed_early_release"]
    doc=dict(status="PASS_WITH_DEPOSITION_AND_CAPTION_DISCREPANCIES",doi="10.1038/s41587-022-01565-y",
        isoquant="3.5.0",gffcompare="0.12.6",profiles=models,source_older_workbook_column=earlier,
        published_fig2a_fields=seen,printed_table5_fields=printed,misnamed_first_release=release,
        withheld_gtf_and_methods=26,caption_last_sentence=23,
        sources="Corrected measured R10.4 and R9.4 cDNA BAMs from 10.5281/zenodo.7611877. Lexogen annotations from 10.5281/zenodo.7121404.")
    (root/"REVIEW-PUBLISHED.json").write_text(json.dumps(doc,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    p.add_argument("--score",action="store_true");p.add_argument("--helper",type=Path,default=Path.home()/".local/opt/omicsmatic/isoquant/3.5.0/source/misc/reduced_db_gffcompare.py")
    a=p.parse_args();run(a.root.resolve(),a.score,a.helper)
