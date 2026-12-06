"""Audit plotsr names and original citations in the fixed 250-article cohort."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs
from fgbio_catalog import META, ROOT

BASE = "d93178b2bf2279d5e445d53826af3dc3044284cc"
NAME = re.compile(r"\bplot[ -]?sr(?=\b|\d)|10\.1093/bioinformatics/btac196", re.I)
INFO = {
    "P066": (None, "Whole-autosome structural variation in natural bat genomes",
             "The authors masked repetitive regions, oriented and aligned the primary autosomal scaffolds with minimap2, called structural rearrangements with SyRI and used plotsr for visualization."),
    "P109": ("1.0.0", "Chromosome-scale synteny among grapevine haplotype assemblies",
             "The authors visualized SyRI 1.6.3 alignments with plotsr 1.0.0, following the comparative genomics of 27 Vitis haplotypes and one Muscadinia outgroup assembly.")}


def audit(cache):
    source = subprocess.check_output(["git","cat-file","blob",BASE+":"+META[0]], cwd=ROOT)
    cohort = json.loads(source)
    roles, refs_only = {}, {}
    for p in cohort:
        raw = gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == p["xml_sha256"]
        xml = ET.fromstring(raw)
        pid = p["paper_id"]
        hits = [v for v in paragraphs(xml) if NAME.search(v["text"])]
        refs = [v.get("id") for v in xml.findall(".//ref-list/ref") if NAME.search("".join(v.itertext()))]
        if not hits:
            if refs:
                refs_only[pid] = refs
            continue
        assert pid in INFO and len(hits) == 1 and hits[0]["paragraph_index"] == 29, pid
        hit, = hits
        old, = [v for v in p["tools"] if v["tool_id"] == "plotsr"]
        digest = hashlib.sha256(hit["text"].encode("utf-8")).hexdigest()
        assert digest == old["evidence_paragraph_sha256"] and len(refs)==1
        version, role, use = INFO[pid]
        roles[pid] = {"paper_doi":p["doi"],"pmcid":p["pmcid"],"xml_sha256":p["xml_sha256"],
                      "paragraphs":[{"index":29,"section":hit["section"],"sha256":digest}],
                      "primary":{"section":old["evidence_section"],"locator":old["evidence_locator"]},
                      "version_reported":version,"analysis_role":role,"use_summary":use,"citation_ids":refs}
    assert len(cohort) == 250 and set(roles) == set(INFO) and not refs_only
    return {"source_catalog":BASE,"articles_checked":250,"distinct_paper_tool_uses":2,
            "body_and_reference_search":NAME.pattern,"roles":roles,"reference_only_articles":refs_only}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    target=ROOT/"docs/literature/plotsr/SOURCE-ROLES.json"
    contents=(json.dumps(audit(args.xml_cache),indent=2,ensure_ascii=False)+"\n").encode("utf-8")
    if args.apply and not target.exists():
        target.parent.mkdir(parents=True,exist_ok=True)
        with target.open("xb") as output:
            output.write(contents)
    if target.read_bytes()!=contents:
        raise ValueError("Saved source review differs from the frozen articles.")
    print("Verified 250 articles and two applied plotsr methods.")
