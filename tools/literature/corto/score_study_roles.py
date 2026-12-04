"""Verify package attribution for GSVA, UCell and corto against the frozen 250-paper collection."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from illumina_study_catalog import paragraphs, verify_roles
from stereopy_catalog import META, ROOT

SOURCE = "docs/literature/corto/SOURCE-ROLES.json"
PATTERNS = {t:re.compile(r"(?<![A-Za-z0-9_])"+t+r"(?![A-Za-z0-9_])",re.I) for t in ("gsva","ucell","corto")}
# anchor, reported version, biological role, actual operation, limits on interpretation
STUDIES = {
    "gsva":{
        "P020":(35,None,"Single-sample pathway activity in breast tumor specimens",
                "Estimated single-sample pathway activities with GSVA, compared paired post- and pretreatment tumors with Wilcoxon tests, and correlated glucocorticoid-receptor and Hallmark signatures across samples.",
                "The authors identify GSVA without specifying its package version or kernel. They also run a separate ranked-list GSEA with clusterProfiler."),
        "P032":(56,"1.40.1","Scoring a T-cell activation signature",
                "Used GSVA 1.40.1 on a SummarizedExperiment of normalized public RNA-seq counts and a 797-gene activation signature, with a Poisson kernel and gene-set size limits of 10 and 6,000.",
                "The named gsva function and Poisson kernel differ from the raw ssGSEA walk available in the original signature-score command."),
        "P087":(29,None,"Comparing macrophage expression signatures across conditions",
                "Figure 7c reports GSVA scores across 67 monocyte or macrophage conditions to compare their transcriptional profiles with two liver scar-associated macrophage signatures.",
                "The figure identifies the method. The package release, kernel and complete numeric scores are unspecified."),
        "P165":(57,None,"Pathway variation in epithelial-rich and tumor spatial neighborhoods",
                "Applied GSVA to SCT-normalized spot expression using mouse Hallmark gene sets with at least five members. The authors scaled pathway scores before comparing each neighborhood with the others.",
                "The authors exclude genes expressed in at most one spot. The package version and scoring kernel are unspecified.")},
    "ucell":{
        "P018":(57,"2.8.0","Oligodendrocyte-lineage signature scoring",
                "Used UCell 2.8.0 to score myelin and lipid-metabolism gene sets in mouse single-nucleus data, followed by Wilcoxon tests and Holm correction for the signature comparisons.",
                "UCell provides the module scores. The inferential comparisons and correction are separate downstream analyses."),
        "P085":(53,"2.2.0","Scoring disease-relevant glial signatures",
                "Used AddModuleScore_UCell in UCell 2.2.0 for homeostatic microglial and disease-associated glial gene sets. The authors also correlated those signatures with mouse spatial co-expression module eigengenes.",
                "The native scorer documents the later positive-signature normalization. This study used the earlier 2.2.0 release."),
        "P145":(51,None,"Cell-level neuronal maturation scoring",
                "Applied AddModuleScore_UCell to a 25-gene maturation signature with maxRank 1,500. Scores were averaged by donor and cell type.",
                "The authors specify the function and rank ceiling. They do not identify the package version.")},
    "corto":{
        "P117":(64,"1.2.2 (TCGA-ACC); 1.2.4 (GTEx)","Adrenal bulk expression signature scoring",
                "The authors used corto::ssgsea 1.2.2 in 79 TCGA adrenocortical tumors and 1.2.4 in 274 GTEx adrenal samples. They scored progenitor, cell-cycle and two cholesterol gene sets and derived cholesterol balance by regressing the obtaining score on the consumption score.",
                "Both released notebooks use minsize=2. The paper assigns a separate Seurat AddModuleScore step to the single-cell or spatial analyses. The bulk ssGSEA function belongs to corto.")}}


def collect(papers, cache):
    roles = {key:{} for key in STUDIES}
    for p in papers:
        raw = gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest()!=p["xml_sha256"]:
            raise ValueError("Changed primary XML: "+p["pmcid"])
        rows = list(paragraphs(ElementTree.fromstring(raw)))
        for tool,pattern in PATTERNS.items():
            anchors = [dict(paragraph_index=row["paragraph_index"],section=row["section"],
                            paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(),matched_text=match[0])
                       for row in rows if (match:=pattern.search(row["match_text"]))]
            if not anchors:
                continue
            idx,v,role,summary,scope=STUDIES[tool][p["paper_id"]]
            if idx not in [a["paragraph_index"] for a in anchors]:
                raise ValueError("The reviewed primary paragraph was lost")
            roles[tool][p["paper_id"]]=dict(role=role,use_summary=summary,scope=scope,version_reported=v,
                primary_paragraph_index=idx,named_paragraphs=anchors,
                **{k:p[k] for k in ("pmcid","doi","xml_sha256")})
    if any(set(roles[t])!=set(STUDIES[t]) for t in roles):
        raise ValueError("The published named-source population differs")
    return dict(checked_papers=len(papers),roles=roles, attribution_change="Move P117 from GSVA to corto. Its two explicit calls to ssGSEA name a different R package. Add the missing GSVA observation in the P087 Figure 7c caption.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--write",action="store_true")
    args=cli.parse_args()
    papers=json.loads((ROOT/META[0]).read_bytes())
    output=collect(papers,args.xml_cache)
    verify_roles(papers,args.xml_cache,output,PATTERNS)
    if args.write:
        (ROOT/SOURCE).parent.mkdir(parents=True,exist_ok=True)
        (ROOT/SOURCE).write_bytes((json.dumps(output,ensure_ascii=False,indent=2)+"\n").encode())
    elif json.loads((ROOT/SOURCE).read_bytes())!=output:
        raise ValueError("Saved roles differ from the frozen JATS corpus")
    print({t:len(v) for t,v in output["roles"].items()})
