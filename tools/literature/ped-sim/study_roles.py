"""Audit named ped-sim mentions in the byte-pinned 250-article corpus."""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs, words

NAME = re.compile(r"ped[\s\-‐‑–_]*sim", re.I)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def screen(cache):
    catalog = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    identities, candidates, direct = [], {}, {}
    for row in catalog:
        pid = row["paper_id"]
        raw = gzip.decompress((cache / (row["pmcid"] + ".xml.gz")).read_bytes())
        if digest(raw) != row["xml_sha256"]:
            raise ValueError(f"{pid}: XML digest mismatch")
        identities.append([pid, digest(raw)])
        tree = ElementTree.fromstring(raw)
        if not NAME.search(words(tree)):
            continue
        hits = [{"index": p["paragraph_index"], "section": p["section"], "sha256": digest(p["text"].encode())}
                for p in paragraphs(tree) if NAME.search(p["match_text"])]
        candidates[pid] = hits
        if pid == "P025":
            fig = tree.find(".//fig[@id='Fig6']")
            caption = fig.find("caption")
            paragraph = caption.find("p")
            reference = tree.find(".//ref[@id='CR26']")
            if "10.1038/s41588-023-01582-w" not in words(reference) or not NAME.search(words(paragraph)):
                raise ValueError("P025 caption attribution changed")
            direct[pid] = {"doi": row["doi"], "pmcid": row["pmcid"],
                "primary": {"section": "Extended Data Fig. 2 / caption", "index": None,
                            "jats_xpath": ".//fig[@id='Fig6']/caption/p", "sha256": digest(words(paragraph).encode())},
                "caption_sha256": digest(words(caption).encode()), "reference": "CR26/P078",
                "role": "Used ped-sim simulated relatives as the comparison for background-adjusted empirical sharing.",
                "independent_run_documented": False, "reported_version": None}
        for entry in row["tools"]:
            if pid == "P078" and entry["tool_id"] == "ped-sim":
                primary, = [hit for hit in hits if hit["sha256"] == entry["evidence_paragraph_sha256"]]
                captions = [digest(words(e).encode()) for e in tree.findall(".//fig/caption") if NAME.search(words(e))]
                code = [digest(words(p).encode()) for p in tree.findall(".//p") if "ped-sim (v1.4)" in words(p)]
                if len(captions) != 1 or len(code) != 1:
                    raise ValueError("Recheck Figure 3 or Code availability")
                direct[pid] = {"primary": primary, "doi": row["doi"], "pmcid": row["pmcid"],
                               "figure_3_caption_sha256": captions[0], "code_availability_sha256": code[0],
                               "role": "Simulated IBD between human biological relatives for Figure 3b.",
                               "article_code_availability": "v1.4", "supplementary_note_8": "v1.0.6",
                               "saved_logs_parent_av5_sib": "v1.1.16", "whole_study_executable_version": None}
    if len(identities) != 250 or set(candidates) != {"P025", "P078"} or set(direct) != {"P025", "P078"}:
        raise ValueError(f"Recheck corpus candidate IDs: {sorted(candidates)}")
    return {"screened_articles": len(identities), "full_xml_search": NAME.pattern,
            "includes_reference_sections": True,
            "xml_corpus_sha256": digest(json.dumps(identities,separators=(",",":")).encode()),
            "full_text_candidates": candidates, "direct": sorted(direct), "papers": direct}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml_cache", type=Path)
    parser.add_argument("output_json", type=Path)
    args = parser.parse_args()
    report = screen(args.xml_cache)
    args.output_json.parent.mkdir(exist_ok=True, parents=True)
    with args.output_json.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
