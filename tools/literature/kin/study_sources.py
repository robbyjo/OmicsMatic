"""Verify the distinction between applied KIN methods and comparative discussion in the fixed cohort."""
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

BASE = "e4182352ea3565834f49eddf2ffd03bf095d712d"
PATTERN = re.compile(r"\bKIN(?=\b|\d)|\bKINgaroo\b|Kinship_Inference|\bPopli\b|10\.1186/s13059-023-02847-7")
HITS = {"P025": [30], "P071": [23, 25], "P078": [21, 23]}
USES = {
    "P025": "The authors estimated relationships between ancient individuals using KIN on 1240k capture sites above 0.05× coverage. They analyzed individual bone specimens and then combined libraries from specimens assigned to the same person. They compared all reads to a deaminated subset and tested contamination estimates.",
    "P071": "The authors applied KIN to candidate close relationships in the Huangchengtai subgroup and compared these calls with READ, lcMLkin and IBD sharing from ancIBD. Supplementary Table 3 retains calls, second guesses, likelihood ratios, IBD state fractions, lengths and segment counts.",
    "P078": "The authors discuss KIN as an alternative for detecting close relatives at lower coverage and contrast it with their own ancIBD segment method. The text provides no KIN execution or results from their study."
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def collect(cache):
    source = subprocess.check_output(["git","cat-file","blob",BASE+":"+META[0]], cwd=ROOT)
    papers = json.loads(source)
    evidence = {}
    for paper in papers:
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert sha(raw) == paper["xml_sha256"]
        xml = ET.fromstring(raw)
        pid = paper["paper_id"]
        lines = [r for r in paragraphs(xml) if PATTERN.search(r["text"])]
        refs = [r for r in xml.findall(".//ref-list/ref") if PATTERN.search("".join(r.itertext()))]
        if not (lines or refs):
            continue
        assert pid in HITS and HITS[pid] == [r["paragraph_index"] for r in lines] and len(refs) == 1, pid
        obs = [r for r in paper["tools"] if r["tool_id"] == "kin"]
        assert len(obs) == int(pid in ("P025","P071"))
        evidence[pid] = {
            "paper_doi":paper["doi"], "pmcid":paper["pmcid"], "xml_sha256":sha(raw),
            "classification":"applied tool" if obs else "methods discussion only",
            "analysis_role": {"P025":"Ancient specimen and individual relationship inference",
                              "P071":"Within-second-degree relationship assessment at Huangchengtai",
                              "P078":"Comparison with a cited method"}[pid],
            "use_summary":USES[pid], "version_reported":None, "cited_method_reference":refs[0].get("id"),
            "paragraphs":[{"index":r["paragraph_index"],"section":r["section"],"sha256":sha(r["text"].encode("utf-8"))} for r in lines]}
        if obs:
            assert evidence[pid]["paragraphs"][0]["sha256"] == obs[0]["evidence_paragraph_sha256"]
            evidence[pid]["primary"] = {"section":obs[0]["evidence_section"],"locator":obs[0]["evidence_locator"]}
    assert len(papers) == 250 and evidence.keys() == HITS.keys()
    return {"source_catalog":BASE,"articles_checked":len(papers),"distinct_paper_tool_uses":2,
            "body_and_reference_name_search":PATTERN.pattern,
            "roles":{k:evidence[k] for k in ("P025","P071")},"discussion_only":{"P078":evidence["P078"]},
            "upstream_method_doi":"10.1186/s13059-023-02847-7","comparison_release":"3.1.3",
            "study_source_audit":"docs/literature/kin/PAPERS.md"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    target = ROOT / "docs/literature/kin/SOURCE-ROLES.json"
    data = (json.dumps(collect(args.xml_cache), indent=2, ensure_ascii=False)+"\n").encode("utf-8")
    if args.apply and not target.exists():
        with target.open("xb") as dest:
            dest.write(data)
    if target.read_bytes() != data:
        raise ValueError("Saved KIN source evidence differs; review the changed article or method.")
    print("Verified 250 source files, two applied uses, one discussion-only source.")
