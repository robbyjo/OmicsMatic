"""Check scArches mapping and annotation roles against every frozen primary article."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

ROLES = {
    "P083": ("atlas mapping and Euclidean uncertainty", "speed_improvement_merge (Git branch)",
             "ArchMap updated the atlas model for 100 query epochs. It used scArches distance-weighted votes on the 15 nearest reference cells in latent space to estimate uncertainty. A separate classifier supplied the label that ArchMap filtered at uncertainty above 0.5.",
             "The native command covers the Euclidean neighborhood and its votes. The atlas model, native or pretrained classifier, Mahalanobis uncertainty and online platform require separate qualification.",
             [19,20,24,25,32,48]),
    "P085": ("scANVI query mapping and model predictions", None,
             "The authors used their Alzheimer’s single-nucleus dataset as the reference. They fitted scANVI for 100 epochs separately for each of three published queries, extracted the latent coordinates and called model.predict for cell identities.",
             "Use the saved-reference scANVI workflow for a compatible model and environment. The paper's reference and three query fits have not been reproduced. Its predicted labels came from the model classifier.", [36]),
    "P093": ("online mapping inside popV", None,
             "popV mapped new cells to pretrained scVI and scANVI references. The scVI embedding fed a kNN classifier. The scANVI branch used its trained classifier. The paper reports scvi-tools 1.0.3 and popV 0.2.2.",
             "The historical popV inference settings, model weights and ensemble remain open. The paper does not establish use of the ArchMap Euclidean uncertainty procedure.", [9,31,43,44]),
}


def collect(cache):
    data = ROOT / "docs/literature/omics-2023-2026"
    papers = json.loads((data/"papers.json").read_bytes())
    verify_fixed_cohort(ROOT,data,papers)
    result = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Primary source changed for "+pid)
        hits, anchors = [], {}
        for p in paragraphs(ET.fromstring(raw)):
            idx = p["paragraph_index"]
            named = bool(re.search("scarches",p["match_text"],re.I))
            if named: hits.append(idx)
            if named or pid in ROLES and idx in ROLES[pid][4]:
                anchors[str(idx)] = {"section":p["section"],"sha256":hashlib.sha256(p["text"].encode()).hexdigest()}
        uses = [u for u in paper["tools"] if u["tool_id"]=="scarches"]
        if bool(hits) != (pid in ROLES) or len(uses)!=int(pid in ROLES):
            raise ValueError("Review the scArches membership of "+pid)
        if hits:
            use = uses[0]
            if anchors[str(use["evidence_paragraph_index"])]["sha256"]!=use["evidence_paragraph_sha256"]:
                raise ValueError("Primary evidence changed for "+pid)
            role,version,summary,remaining,additional = ROLES[pid]
            result[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],role=role,
                             edition=version,use_summary=summary,remaining_scope=remaining,named_paragraphs=hits,
                             primary_paragraph=use["evidence_paragraph_index"],paragraphs=anchors)
    return dict(papers_checked=len(papers),named_paragraphs=sum(len(r["named_paragraphs"]) for r in result.values()),papers=result)
