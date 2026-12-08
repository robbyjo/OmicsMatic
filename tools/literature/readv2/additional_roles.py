"""Verify nine human population-genetics software names against all 250 archived primary texts."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

# Each entry names the primary Methods paragraph, the reported version and the verified role.
SPECS = {
    "leehom": ("leeHom", "leehom", [], "Adapter trimming and paired-end consensus", {
        "P025": (27, "1.1.5", "Merged forward and reverse human sequencing reads during preparation for alignment."),
        "P071": (20, None, "Trimmed adapters and merged read pairs before human mitochondrial and nuclear alignment.")}),
    "contammix": ("contamMix", "contam[ -]?mix", ["ContamMix"], "Mitochondrial contamination estimation", {
        "P045": (33, None, "Estimated mitochondrial contamination in ancient southern African individuals alongside the Green method."),
        "P071": (20, None, "Estimated mitochondrial contamination by comparing ancient fragments with consensus and present-day human sequences.")}),
    "angsd": ("ANGSD", "angsd", [], "Nuclear contamination estimation from the human X chromosome", {
        "P002": (32, "0.935", "Estimated nuclear contamination in ancient human males from X-chromosome data within the nf-core/eager workflow."),
        "P071": (20, None, "Estimated nuclear contamination in male individuals using human X-chromosome data.")}),
    "hapcon": ("hapCon", "hapcon", ["HapCon"], "Haplotype-based contamination estimation", {
        "P071": (20, None, "Checked male X-chromosome contamination estimates in low-coverage human data.")}),
    "pmdtools": ("PMDtools", "pmd[ -]?tools", ["pmdtools"], "Postmortem DNA damage filtering", {
        "P071": (20, "0.60", "Selected damage-bearing human fragments for 12 individuals with estimated contamination above 5% before downstream human genetic analysis.")}),
    "mtphyl": ("mtPhyl", "mtphyl", ["mtphyl"], "Mitochondrial haplogroup phylogeny", {
        "P071": (21, "5.003", "Constructed a mitochondrial phylogeny to check and refine human haplogroup assignments.")}),
    "haproh": ("hapROH", "haproh", [], "Runs of homozygosity in low-coverage human genomes", {
        "P025": (31, None, "Detected runs of homozygosity at 1240k sites in both low- and high-coverage ancient human genomes."),
        "P071": (27, None, "Detected runs of homozygosity in 171 individuals and plotted observed and expected blocks longer than 4 cM.")}),
    "treemix": ("TreeMix", "tree[ -]?mix", ["Treemix"], "Population splits and migration graphs", {
        "P071": (37, "1.13", "Fitted population trees with zero to seven migration events, bootstrapped the two-migration model, and visualized trees and residuals.")}),
    "phylip": ("PHYLIP", "phylip", ["phylip"], "Consensus and support from bootstrap trees", {
        "P071": (37, None, "Used the consense program to summarize branches across 1,000 bootstrap trees from the two-migration TreeMix model.")}),
}

def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    families = {key:dict(name=name,pattern=r"(?i)(?<![a-zA-Z_])(?:" + expr + r")(?![a-zA-Z_])",
                         aliases=aliases,role=role,papers={})
                for key,(name,expr,aliases,role,uses) in SPECS.items()}
    compiled = {key:re.compile(spec["pattern"]) for key,spec in families.items()}
    digests = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        digests[pid] = hashlib.sha256(raw).hexdigest()
        assert digests[pid] == paper["xml_sha256"]
        found = {}
        for item in paragraphs(ET.fromstring(raw)):
            for key,pattern in compiled.items():
                match = pattern.search(item["text"])
                if match:
                    found.setdefault(key, []).append(dict(index=item["paragraph_index"],section=item["section"],
                         sha256=hashlib.sha256(item["text"].encode()).hexdigest(),matched_text=match.group()))
        for key, passages in found.items():
            selected = SPECS[key][4]
            assert pid in selected, (key,pid,"New textual occurrence requires review")
            ix,version,summary = selected[pid]
            primary, = [item for item in passages if item["index"] == ix]
            families[key]["papers"][pid] = dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=digests[pid],
                version=version,use_summary=summary,primary=primary,passages=passages,
                evidence_locator=paper["fulltext_url"] + " (section: " + primary["section"] + ")")
    for key,spec in families.items():
        assert spec["papers"].keys() == SPECS[key][4].keys()
    assert len(digests)==250 and sum(len(v["papers"]) for v in families.values())==13
    return dict(status="PASS",screened=250,reviewed_new_observations=13,new_named_labels=9,
        corpus_sha256=hashlib.sha256(json.dumps(digests,sort_keys=True).encode()).hexdigest(),families=families,
        scope="Nine named analytical tools identified during P071 primary-text review. Additional occurrences were screened across the fixed corpus. P002 records host-human X chromosome contamination estimation.")

if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    args.output.write_bytes((json.dumps(audit(args.cache),indent=2)+"\n").encode())
