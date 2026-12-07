"""Review fixed-cohort primary JATS and the earlier complete supplementary screen for the R implementation."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

R_TERMS=re.compile(r"(?i)admix[ _-]*tools[ _-]*(?:v(?:ersion)?[ .]*)?2\b|uqrmaie1|find[_ ]?graphs?\b|qpadm_rotate|extract_f2|f2_from_(?:geno|precomp)|summarize_numadmix|satisfies_numadmix|on the limits of fitting complex models of population history|10\.7554/elife\.85492")
RELATED=re.compile(r"(?i)ancient admixture in human history|10\.1534/genetics\.112\.145037")
ROLES={
 "P071":(36,"CR79","Applied automated graph searches with and without constraints on the number of admixture events. The original C qpGraph analysis is described in the same paragraph.", "findGraphs"),
 "P180":(19,"bib59","Used qpGraph and find_graph for the graph analysis, qpAdm for a two-source model and qpWave to assess source distinguishability.", "ADMIXTOOLS2")}

def sha(data):return sha256(data).hexdigest()

def clean(el):
    # A following numerical superscript is a citation, not another release number.
    def contents(n):
        v=n.text or ""
        for c in n:
            if c.tag=="xref" and c.get("ref-type")=="bibr": v+=" "
            else:v+=contents(c)
            v+=c.tail or ""
        return v
    return " ".join(contents(el).split())

def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    original=ROOT/"docs/literature/admixtools"
    old=json.loads((original/"SOURCE-ROLES.json").read_bytes())
    supplement=json.loads((original/"SUPPLEMENT-SCREEN.json").read_bytes())
    hashes={};found={};related={};applied={}
    for paper in papers:
        pid,pmc=paper["paper_id"],paper["pmcid"]
        raw=gzip.decompress((cache/(pmc+".xml.gz")).read_bytes());digest=sha(raw)
        if digest!=paper["xml_sha256"]:raise ValueError("Changed source XML: "+pid)
        hashes[pid]=digest;doc=ET.fromstring(raw)
        method_refs=[r.get("id") for r in doc.findall(".//ref-list/ref") if RELATED.search(clean(r))]
        rrefs=[r.get("id") for r in doc.findall(".//ref-list/ref") if R_TERMS.search(clean(r))]
        if method_refs:related[pid]=method_refs
        if pid=="P002":
            if rrefs:raise ValueError("Additional method citation needs bibliographic review")
            continue
        sections=[s for s in ("front","body","back") if doc.find(s) is not None and R_TERMS.search(clean(doc.find(s)))]
        aliases=[k for k in doc.iter() if k.tag in ("ext-link","uri") and any("uqrmaie1" in v.lower() for v in k.attrib.values())]
        if not (sections or rrefs or aliases):continue
        found[pid]=dict(matched_sections=sections,citations=rrefs,repository_links_in_attributes=len(aliases))
        if pid not in ROLES:raise ValueError("Additional software attribution requires review: "+pid)
        idx,cite,note,matched=ROLES[pid];par=next(r for r in paragraphs(doc) if r["paragraph_index"]==idx)
        if cite not in rrefs or matched.lower() not in par["text"].lower():raise ValueError("Missing reviewed R evidence")
        applied[pid]=dict(pmcid=pmc,doi=paper["doi"],xml_sha256=digest,paragraph_index=idx,section=par["section"],paragraph_sha256=sha(par["text"].encode()),citation=cite,reviewed_role=note,matched_text=matched,reported_package_version=None)
    assert len(papers)==len(hashes)==250 and set(found)==set(applied)==set(ROLES)
    assert old["xml_corpus_sha256"]==sha(json.dumps(hashes,sort_keys=True).encode())
    assert supplement["pages"]==513 and supplement["optical_pages"]==28 and len(supplement["documents"])==17
    report=next(r for r in supplement["documents"] if r["paper_id"]=="P025" and r["source_url"].endswith("MOESM2_ESM.pdf"))
    assert report["matched_pages"][0]["page"]==1
    return dict(status="PASS",articles_checked=len(hashes),xml_corpus_sha256=old["xml_corpus_sha256"],applied=applied,
                primary_hits=found,related_method_refs=related,listed_only={"P025":dict(reported_package_version="2.0.0",scope="Reporting Summary, physical page 1, lists lowercase admixtools version 2.0.0 separately from the original binary programs. An operation using the R implementation is not identified.",source_url=report["source_url"],document_sha256=report["sha256"])},
                other_roles={"P041":"Version 5.1 names the original C programs. A bibliographic superscript after the package name in the supplement does not identify the R package.",
                             "P002":"Bibliographic citation of the original method article only.","P149":"Cites the original f3 method. The executable is unspecified."},
                supplement_screen=dict(source="docs/literature/admixtools/SUPPLEMENT-SCREEN.json",sha256=sha((original/"SUPPLEMENT-SCREEN.json").read_bytes()),documents=17,pages=513,optical_pages=28),
                historical_releases="P071 and P180 do not specify an R package version. The tested public repository tag v2.0.1 installs R package version 2.0.0.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--write",action="store_true");a=p.parse_args()
    raw=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode();target=ROOT/"docs/literature/admixtools2/SOURCE-ROLES.json"
    if a.write:target.parent.mkdir(exist_ok=True,parents=True);target.write_bytes(raw)
    if target.read_bytes()!=raw:raise SystemExit("Source role evidence differs")
