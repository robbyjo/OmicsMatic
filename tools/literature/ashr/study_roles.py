"""Distinguish the ashr software from mashr, skipped shrinkage and sign-rate citations."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs


ROOT = Path(__file__).resolve().parents[3]
MENTION = re.compile(r"(?<!\w)ashr(?!\w)|adaptive shrinkage|Bayesian false discovery correction",re.I)
CITATION = re.compile(r"10\.1093/biostatistics/kxw041|false discovery rates.{0,5}a new deal",re.I)
CHECKS = {
    "P019": ("related", [12], [], "Multivariate adaptive shrinkage software mash."),
    "P092": ("related", [17,47,55], [], "Used mashr for chromatin effects. A topic-model passage explicitly skipped an adaptive shrinkage step."),
    "P104": ("related", [], ["CR70"], "Cited Stephens when interpreting mashr local false sign rates; fitted the multivariate mashr model."),
    "P201": ("related", [15,27], [], "Multivariate adaptive shrinkage implemented in mashr."),
    "P213": ("related", [12], [], "MASH via the mashr package for differential expression."),
    "P244": ("applied", [47,77], ["R65"], "Two univariate ashr fits of observed Fisher conditional log odds ratios and their asymptotic standard errors for platelet and PanglaoDB enrichments."),
}


def main(args):
    catalog = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks = {}
    details = {}
    for paper in catalog:
        pid = paper["paper_id"]
        raw = gzip.decompress((args.xml_cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        checks[pid] = hashlib.sha256(raw).hexdigest()
        if checks[pid] != paper["xml_sha256"]:
            raise ValueError("Source changed: " + pid)
        tree = ET.fromstring(raw)
        paras = paragraphs(tree)
        hits = [p for p in paras if MENTION.search(p["text"])]
        refs = [x.get("id") for x in tree.findall(".//ref-list/ref") if CITATION.search(" ".join(x.itertext()))]
        if not hits and not refs:
            continue
        role, positions, references, why = CHECKS[pid]
        if refs != references or [p["paragraph_index"] for p in hits] != positions:
            raise ValueError("Reassess source: " + pid)
        if pid == "P104":
            evidence = [r for r in paras if r["paragraph_index"]==49]
            if "mashr reports the local false sign rate" not in evidence[0]["text"]:
                raise ValueError("Cited method changed")
        else:
            evidence = hits
        details[pid] = dict(category=role, role=why,doi=paper["doi"], pmcid=paper["pmcid"],
                           source_sha256=checks[pid], cited_references=refs, paragraphs=[
                               dict(index=r["paragraph_index"], section=r["section"],
                                    sha256=hashlib.sha256(r["text"].encode()).hexdigest()) for r in evidence])
    if len(checks)!=250 or details.keys()!=CHECKS.keys():
        raise ValueError("Article count or expected roles changed")
    report = dict(status="PASS",articles=len(checks),catalog_tool_uses=sum(len(x["tools"]) for x in catalog),
                  xml_corpus_sha256=hashlib.sha256(json.dumps(checks,sort_keys=True).encode()).hexdigest(),
                  direct_applications=["P244"], mentions_or_method_citations=details)
    args.out.parent.mkdir(exist_ok=True,parents=True)
    args.out.write_bytes((json.dumps(report,indent=2)+"\n").encode())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
