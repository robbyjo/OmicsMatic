#!/usr/bin/env python3
"""Audit P177 companion software against the frozen 250-paper XML corpus and selected authors' code."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import quote
from urllib.request import urlopen
import xml.etree.ElementTree as ET

TOOLS=["ggplot2","MendelianRandomization","plinkbinr","ieugwasr"]
PATTERNS={t:re.compile(r"(?<![\w])"+t+r"(?![\w])",re.I) for t in TOOLS}
ALIAS=re.compile(r"(?<![\w])ggplot(?![\w])",re.I)
SHA=lambda b:hashlib.sha256(b).hexdigest()

# One study-specific finding per candidate, including source-only and unassigned reports.
GG={
    "P002":"Coverage heatmap.",
    "P010":"Density contours over the cellular UMAP with stat_density_2d.",
    "P013":"Overlap heatmap and interval-distribution violin and box plots.",
    "P021":"Visualization with dplyr and ggplot2 in the age-related composition analysis; no per-figure function identified.",
    "P025":"Named member of the authors' data-visualization package set.",
    "P032":"Flow-cytometry and differential expression plots and smoothed sequencing-track displays. Different analyses name different package versions.",
    "P033":"Sequence tile bar charts encoding nucleotides in the STR analysis.",
    "P041":"Sampling points superimposed on a map obtained through ggmap.",
    "P054":"Sampling-location maps with the ggspatial extension and other study plots. The methods use the ggplot alias and cite the ggplot2 book.",
    "P056":"Study plots outside the separately identified GenVisR subset.",
    "P058":"Scatterplots of mRNA molecule locations with collapsed imaging planes.",
    "P064":"Retina expression visualizations. The authors' Figure 2 notebook calls ggplot and geom_tile.",
    "P067":"R displays described in the statistics and visualization methods.",
    "P073":"Box plots showing the median, IQR, whiskers and outliers.",
    "P086":"Plotting alongside other R visualization packages. Individual panel assignment is unspecified.",
    "P087":"Single-cell visualizations with Seurat and grid; the paper reports multiple workflow-specific versions.",
    "P094":"Downstream multi-omic visualizations alongside dplyr and tidyr.",
    "P096":"Smoothed developmental-expression curves and single-nucleus expression plots.",
    "P098":"Plots of gene expression.",
    "P101":"Statistics software list includes ggplot2; no specific plotting operation is assigned.",
    "P102":"Accession sampling map generated from ggplot2 mapping data.",
    "P113":"Plots from processed microscopy and cytometry measurement tables.",
    "P114":"Box plots for rare-CNV comparisons with the specified default whiskers.",
    "P120":"Declared software and version; this occurrence does not identify a plot.",
    "P129":"Figures notebook explicitly imports ggplot2 and calls ggplot, including for precision–recall plots. The article calls the package ggplot.",
    "P130":"Plots of DLPFC methylation and expression analyses.",
    "P133":"The paper's text cites survminer for survival analysis. The authors' separate Extended Data Fig. 9 ATAC script directly uses ggplot2 for a volcano plot.",
    "P139":"Study figures generated with ggplot2.",
    "P144":"Figures produced with ggplot2 before final illustration work.",
    "P149":"Visualization package v3.3.3 identified by its ggplot2 URL and ggplot alias.",
    "P156":"Visualization of study results, including volcano plots and genomic tracks.",
    "P162":"Named R analysis dependency without a specific attributed plot.",
    "P167":"CosMx cell-state communication visualizations.",
    "P171":"Variation curves for pan and core gene counts over random samplings.",
    "P177":"Named among the R packages used; the released TEMR fitting and simulation files inspected identify no ggplot2 panel.",
    "P182":"Plots of the fetal and osteoarthritis expression-program analysis.",
    "P189":"Authors' GO and KEGG figure scripts import ggplot2 and call ggplot. No ggplot2 name occurs in the article XML.",
    "P220":"The article cites the survminer package for Kaplan–Meier plotting. Its reference title names ggplot2; a direct ggplot2 operation is unestablished by this evidence.",
    "P231":"Data visualization with ggplot2 among several named plotting libraries.",
    "P237":"R graphs generated using ggplot2; diagrams were prepared separately.",
    "P241":"Plots generated with ggplot2 or ggpubr; no per-panel assignment.",
    "P248":"Map of accession collection locations via map_data.",
}
GG_VERSIONS={"P021":"4.0.0","P025":"3.4.2","P032":"3.4.1; 3.5.1","P056":"3.5.1","P064":"3.4.2",
             "P067":"3.2.1","P087":"3.5.1; 3.5.2","P094":"3.5.1","P096":"3.4.2","P098":"3.4.0",
             "P101":"3.4.3","P120":"3.5.2","P139":"3.4.2","P149":"3.3.3","P167":"3.4.4"}
MR={
    "P135":"Forearm-fracture MR using MendelianRandomization 0.7.0 together with separately named MR-PRESSO. The paper describes alternative and multivariable MR analyses.",
    "P177":"Seven released simulation scripts explicitly call MendelianRandomization::mr_input and ::mr_ivw as comparators. The TEMR package itself imports MASS and stats4.",
    "P189":"Web resources lists the package archive; the methods and the released primary cis-MR script instead identify TwoSampleMR. No MendelianRandomization function is established by the inspected files.",
    "P239":"LD-aware inverse-variance-weighted MR for cis protein instruments, using the European reference panel for residual linkage disequilibrium.",
}
CODE={
    "P064":("shekharlab/RetinaEvolution","8a9bd8dd225157d813255f8e86160f51424c17ea",["Figure Scripts/Figure 2.Rmd"]),
    "P129":("mskilab/loose_ends_2023","f68a5d7f539970b80650b0fb160b4ad3e6a17aa6",["notebooks/figures.ipynb"]),
    "P133":("haolongli87/ptges3_resources","3aeb503348e52b1f0b88d47839427380250c0ea5",
            ["atacseq_sgPTGES3/scripts/04_volcanoplot_extended_data_fig_9.R"]),
    "P177-package":("hhoulei/TEMR","6566f33527c6e575aaced2840518c1a11aaa2957",["R/TEMR.R","NAMESPACE"]),
    "P177-simulation":("hhoulei/TEMR_Simul","b4cccda71ff1d2848184473cfdb2394e8d1dcbf9",
                       ["two ancestries/"+p+".R" for p in ["code202401200830","code202401200830_SNP","code202401200830_weak","code_individual"]]+
                       ["multiple ancestries/"+p+".R" for p in ["code20240227_0902","code20240227_0902_neg","code20240227_0902_weak"]]),
    "P189":("Feidani/PCOS_Drug_targets","5269424e435931b583d52d5cc25eb37e9ea2f7ea",
            ["2_sample_MR.R","Colocalization.R","GOplot.R","KEGGplot.R","ggVolcano.R"]),
}


def source_lines(raw,name):
    if name.endswith(".ipynb"):
        return [(f"cell {i} line {j}",line) for i,cell in enumerate(json.loads(raw)["cells"],1)
                if cell.get("cell_type")=="code" for j,line in enumerate("".join(cell["source"]).splitlines(),1)]
    rows=[];active=not name.endswith(".Rmd")
    for i,line in enumerate(raw.decode("utf-8-sig",errors="replace").splitlines(),1):
        if name.endswith(".Rmd") and line.lstrip().startswith("\x60\x60\x60"):
            active=bool(re.match(r"^\s*\x60\x60\x60\s*\{\s*r\b",line,re.I))
        elif active:rows.append((str(i),line))
    return rows


def source(args):
    study,repo,commit,name=args
    url=f"https://raw.githubusercontent.com/{repo}/{commit}/"+quote(name)
    with urlopen(url,timeout=90) as f:raw=f.read()
    matches=defaultdict(list)
    for loc,line in source_lines(raw,name):
        s=line.strip()
        if not s or s.startswith("#"):continue
        code=re.sub(r'''(?:"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|#.*$)''',
                    lambda m: "" if m[0].startswith("#") else m[0],s)
        for t in TOOLS+["TwoSampleMR","MASS","stats4"]:
            for m in re.finditer(r"\b(?:library|require|importFrom)\s*\(\s*['\"]?"+re.escape(t)+r"\b",code):
                matches["load:"+t].append(loc)
            for m in re.finditer(r"\b"+re.escape(t)+r"::([A-Za-z0-9_.]+)\s*\(",code):
                matches[t+"::"+m[1]].append(loc)
        for fn in ["ggplot","geom_tile","geom_point","geom_boxplot","geom_bar","mr","harmonise_data"]:
            if re.search(r"\b"+fn+r"\s*\(",code):matches[fn].append(loc)
    return {"study":study,"repo":repo,"commit":commit,"file":name,"url":url,"bytes":len(raw),"sha256":SHA(raw),
            "code_calls":{k:{"count":len(v),"first":v[0]} for k,v in sorted(matches.items())}}


def normalized(node):
    chunks=[]
    def visit(e):
        if e.tag=="xref":chunks.append(" ")
        if e.text:chunks.append(e.text)
        for child in e:
            visit(child)
            if child.tail:chunks.append(child.tail)
        if e.tag=="xref":chunks.append(" ")
    visit(node)
    return " ".join("".join(chunks).split())


def evidence(root):
    parents={k:p for p in root.iter() for k in p}
    counts=Counter();refs=defaultdict(dict);out=defaultdict(list)
    for node in root.iter():
        if node.tag not in {"p","td","code","title","ref","caption"}:continue
        counts[node.tag]+=1
        ancestors=[];z=node
        while z in parents:ancestors.append(z);z=parents[z]
        if any(i.tag in {"p","td","code","ref"} for i in ancestors[1:]):continue
        if node.tag=="caption" and node.find("p") is not None:continue
        text=normalized(node)
        if not text:continue
        sections=[normalized(s.find("title")) for s in reversed(ancestors[1:]) if s.tag=="sec" and s.find("title") is not None]
        for t in TOOLS:
            match=PATTERNS[t].search(text)
            alias=t=="ggplot2" and ALIAS.search(text)
            if not (match or alias):continue
            role="reference" if node.tag=="ref" else "text"
            locator=node.get("id") if node.tag=="ref" else None
            out[t].append({"kind":role,"locator":locator or f"{node.tag}[{counts[node.tag]}]",
                           "section":sections[-1] if sections else node.tag,
                           "term":t if match else "ggplot","text_sha256":SHA(text.encode())})
    return out


def review(papers,xml_dir,checks):
    corpus=json.loads(papers.read_text());ids=[];rows={t:{} for t in TOOLS}
    assert len(corpus)==250
    for p in corpus:
        raw=gzip.decompress((xml_dir/(p["pmcid"]+".xml.gz")).read_bytes())
        assert SHA(raw)==p["xml_sha256"],p["paper_id"]
        ids.append((p["paper_id"],p["pmcid"],p["xml_sha256"]))
        seen=evidence(ET.fromstring(raw))
        if p["paper_id"]=="P189":seen.setdefault("ggplot2",[])
        for t,matches in seen.items():
            pid=p["paper_id"]
            status="named_operation"
            if t=="ggplot2":
                note=GG[pid]
                if pid in {"P101","P120","P162","P177"}:status="package_list_only"
                if pid=="P220":status="another_package_citation_only"
                if pid=="P189":status="named_operation_code_only"
            elif t=="MendelianRandomization":
                note=MR[pid]
                if pid=="P189":status="resource_listing_only"
            else:
                assert pid=="P177"
                status="package_list_only"
                note=("Authors list "+t+" among used packages. The pinned TEMR package and seven released simulation "
                      "scripts contain no explicit call; the exact version and study operation are unresolved.")
            examples=[]
            for k in ["text","reference"]:
                samples=[m for m in matches if m["kind"]==k]
                examples+=samples[:2 if k=="text" else 1]
            rows[t][pid]={"doi":p["doi"],"pmcid":p["pmcid"],"disposition":status,"role":note,
                          "article_literal":any(m["term"]==t for m in matches),"source_anchors":examples,
                          "reported_version":GG_VERSIONS.get(pid) if t=="ggplot2" else
                          "0.7.0" if t=="MendelianRandomization" and pid=="P135" else None}
    assert set(rows["ggplot2"])==set(GG)
    assert set(rows["MendelianRandomization"])==set(MR)
    assert set(rows["plinkbinr"])==set(rows["ieugwasr"])=={"P177"}
    summary={t:{"article_literal":sum(r["article_literal"] for r in x.values()),"candidate_studies":len(x),
                "dispositions":dict(Counter(r["disposition"] for r in x.values()))} for t,x in rows.items()}
    return {"scope":"250 frozen primary-article XML records; source-backed named operations, author-declared package lists and references are separate. Targeted authors' scripts supplement specific unresolved roles; the full literature code universe has not been scanned.",
            "paper_count":len(ids),"paper_id_pmcid_xml_digest_sha256":SHA(json.dumps(ids,separators=(",",":")).encode()),
            "summary":summary,"tools":rows,"targeted_author_files":checks,"implementation_credit":0}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("phase",choices=["sources","review"])
    p.add_argument("--papers",type=Path);p.add_argument("--xml",type=Path);p.add_argument("--source-receipt",type=Path)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    if a.out.exists():p.error("--out must be a new file")
    if a.phase=="sources":
        items=[(study,repo,commit,name) for study,(repo,commit,names) in CODE.items() for name in names]
        with ThreadPoolExecutor(max_workers=4) as pool:result={"targeted_author_files":list(pool.map(source,items))}
    else:
        if not (a.papers and a.xml and a.source_receipt):p.error("review requires --papers, --xml and --source-receipt")
        checks=json.loads(a.source_receipt.read_text())["targeted_author_files"]
        expected=[(study,repo,commit,n) for study,(repo,commit,names) in CODE.items() for n in names]
        assert [(c["study"],c["repo"],c["commit"],c["file"]) for c in checks]==expected
        result=review(a.papers,a.xml,checks)
    a.out.write_bytes((json.dumps(result,indent=2,ensure_ascii=False)+"\n").encode())
    if "summary" in result:print(json.dumps(result["summary"],indent=2))

if __name__=="__main__":
    main()
