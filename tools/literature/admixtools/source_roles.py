"""Audit original ADMIXTOOLS, its method citation and the separately named R implementation across the fixed 250-paper cohort."""
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

DIR=ROOT/"docs/literature/admixtools"
SOFTWARE=re.compile(r"(?<![A-Za-z])(?:admix(?:ture)?[\s_-]*tools?(?:[\s_-]*2)?|qp(?:[34]pop|dstat|dslow|graph|adm(?:ix)?|wave|bound|f4ratio|4diff|ff3base|fstats?|fmv|mix|ratio)|convertf|rolloff|find[\s_]*graphs?|admixturegraph)(?![A-Za-z])",re.I)
METHOD=re.compile(r"ancient admixture in human history|10\.1534/genetics\.112\.145037|on the limits of fitting complex models of population history|10\.7554/elife\.85492",re.I)
APPLIED={
    "P025":dict(indices=[11,36,37],source_versions={"qp3Pop":"435","qpDstat":"755","qpAdm":"810"},explicit_package_release="5.1",reference="CR20",
                original_role="Outgroup f3 and f4, D statistics, qpGraph and the supplementary direct f4-ratio. Supplementary Note 9 also describes original ADMIXTOOLS through the admixr 0.9.1 wrapper.",
                related_implementation="Reporting Summary p1 lists lowercase admixtools 2.0.0 separately. Its specific operations are not assigned from the name alone."),
    "P041":dict(indices=[68,77,83],source_versions={},explicit_package_release="5.1",reference="CR36",
                original_role="Pairwise outgroup f3, other F statistics and comparison with tree-sequence-derived quantities. Supplementary Note reports inconsistent f2 and omits it from subsequent modelling.",
                governance="NCI TE53 and NCIG Governance Framework. Only the public aggregate figure was examined."),
    "P071":dict(indices=[32,33,34,35,36],source_versions={"qp3Pop":"412","qpDstat":"712","qpAdm":"634","qpGraph":"6065"},explicit_package_release=None,reference="CR75",
                original_role="Outgroup f3 and D, original qpAdm and qpGraph. The four banners match an upstream 2017 revision; the exact original commit is unspecified.",
                related_implementation="Paragraph 36 assigns automated findGraphs exploration to ADMIXTOOLS2 (CR79)."),
    "P180":dict(indices=[13,19],source_versions={},explicit_package_release="7.0.1",reference="bib44",
                original_role="Original qpDstat on the population panels reported in Table S2. The public D-statistics appear in ten supplement workbooks.",
                related_implementation="Paragraph 19 explicitly places qpGraph, qpAdm and qpWave in ADMIXTOOLS2; their results do not qualify these as original-binary paper runs."),
}
INDIRECT={"P002":"Bibliographic attribution to the original method article only.",
          "P149":"Paragraph 44 cites Patterson et al. for outgroup f3 used in human GWAS sample selection. The paper and its screened reporting and methods supplements do not identify an executable."}


def digest(b):return sha256(b).hexdigest()


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    all_hashes={};found={};matches={};roles={}
    for paper in papers:
        pid=paper["paper_id"];pmc=paper["pmcid"]
        raw=gzip.decompress((cache/(pmc+".xml.gz")).read_bytes());actual=digest(raw)
        if actual!=paper["xml_sha256"]:raise ValueError("Article checksum mismatch "+pid)
        all_hashes[pid]=actual;root=ET.fromstring(raw)
        refs=[r.get("id") for r in root.findall(".//ref-list/ref") if METHOD.search("".join(r.itertext())) or SOFTWARE.search("".join(r.itertext()))]
        scope=[k for k in ("front","body","back") if root.find(k) is not None and (SOFTWARE.search(" ".join("".join(root.find(k).itertext()).split())) or METHOD.search(" ".join("".join(root.find(k).itertext()).split())))]
        if not (refs or scope):continue
        found[pid]=dict(pmcid=pmc,doi=paper["doi"],xml_sha256=actual)
        if pid in INDIRECT:
            found[pid]["role"]=INDIRECT[pid];found[pid]["reference_ids"]=refs
            if pid=="P149":
                row,=[r for r in paragraphs(root) if r["paragraph_index"]==44]
                found[pid]["paragraph_index"]=44;found[pid]["paragraph_sha256"]=digest(row["text"].encode())
            continue
        if pid not in APPLIED:raise ValueError("New possible software use requires review: "+pid)
        expected=APPLIED[pid]
        if expected["reference"] not in refs:raise ValueError("Missing cited original method: "+pid)
        rows=paragraphs(root);anchors=[]
        for r in rows:
            if r["paragraph_index"] in expected["indices"]:
                if not SOFTWARE.search(r["text"]):raise ValueError("Missing apparent program: "+pid)
                anchors.append(dict(paragraph_index=r["paragraph_index"],section=r["section"],sha256=digest(r["text"].encode())))
        if [r["paragraph_index"] for r in anchors]!=expected["indices"]:raise ValueError("Source anchors changed at "+pid)
        roles[pid]=dict(**found[pid],**expected,anchors=anchors)
        matches[pid]=dict(source_blocks=scope,references=refs)
    if set(found)!=set(APPLIED)|set(INDIRECT) or len(all_hashes)!=250:raise ValueError("Cohort or source attribution changed")
    screen=json.loads((DIR/"SUPPLEMENT-SCREEN.json").read_bytes())
    if screen["pages"]!=513 or screen["optical_pages"]!=28 or {r["paper_id"] for r in screen["documents"] if r["matched_pages"]}!={"P025","P041","P071"}:
        raise ValueError("Document recheck differs")
    return dict(status="PASS",articles_checked=len(all_hashes),xml_corpus_sha256=digest(json.dumps(all_hashes,sort_keys=True).encode()),
                search="Names and aliases for original software, individual C executables, R implementation and the primary method references in original XML bodies, references, figures and front matter.",
                applied=roles,indirect={k:found[k] for k in INDIRECT},named_source_hits=matches,
                supplementary_screen=dict(documents=len(screen["documents"]),pages=screen["pages"],optical_pages=screen["optical_pages"],sha256=digest((DIR/"SUPPLEMENT-SCREEN.json").read_bytes())),
                supplementary_interpretation={"P025":"Reporting Summary p1 (optical and visual), original supplement pp.69, 76, 123. Both qp3Pop and qpDstat are explicitly associated with original 5.1. The original release behind qpAdm v810 is not printed alongside the binary.",
                   "P041":"Reporting Summary p1 and Supplementary Note pp.10,15. The suffix 24 after ADMIXTOOLS on p15 is a bibliographic superscript, not the R implementation. Public ED8 publishes aggregate F3 and F4 Z values.",
                   "P071":"Reporting Summary p2 lists upstream DReichLab/AdmixTools and the separate uqrmaie1/admixtools R implementation. Program banner versions come from main Methods."})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--write",action="store_true");a=p.parse_args()
    raw=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode();target=DIR/"SOURCE-ROLES.json"
    if a.write:target.write_bytes(raw)
    if target.read_bytes()!=raw:raise SystemExit("ADMIXTOOLS citation and role evidence differs")
