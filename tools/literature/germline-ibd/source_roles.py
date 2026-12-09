"""Identify classic GERMLINE software in the fixed full-text corpus."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs, words

NAME = re.compile(r"\bgermline\b(?![\s_-]*2\b)", re.I)
CONTEXT = re.compile(r"\bI\.?B\.?D\b|ident(?:ical|ity)[- ]by[- ]descent|haplotype shar|gusev|1\.5\.3|germline\.cs\.columbia", re.I)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    fixed = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    identities, fulltext_ids, mentions, candidate = [], [], Counter(), []
    applied, papers = [], {}
    for row in fixed:
        pid = row["paper_id"]
        raw = gzip.decompress((cache / (row["pmcid"] + ".xml.gz")).read_bytes())
        if sha(raw) != row["xml_sha256"]:
            raise ValueError("Fixed XML changed for " + pid)
        root = ElementTree.fromstring(raw)
        identities.append((pid, sha(raw)))
        if NAME.search(words(root)):
            fulltext_ids.append(pid)
        for para in paragraphs(root):
            txt = para["match_text"]
            for m in NAME.finditer(txt):
                mentions[pid] += 1
                window = txt[max(m.start() - 175, 0):m.end() + 175]
                if m.group() == "GERMLINE" or CONTEXT.search(window):
                    candidate.append((pid, para["paragraph_index"], sha(para["text"].encode())))
        observations = [t for t in row["tools"] if t["tool_id"] == "germline-ibd"]
        if not observations:
            continue
        applied.append(pid)
        if pid != "P078" or len(observations) != 1:
            raise ValueError("Review new study attribution: " + pid)
        availability, = [words(p) for p in root.findall(".//p") if "GERMLINE (1.5.3)" in words(p)]
        if "GERMLINE2 (v.1.0)" not in availability:
            raise ValueError("Separate version statement changed")
        record = observations[0]
        papers[pid] = dict(pmcid=row["pmcid"], doi=row["doi"], xml_sha256=sha(raw),
                           primary=dict(index=21, section="Discussion", sha256=record["evidence_paragraph_sha256"]),
                           availability_sha256=sha(availability.encode()), reported_version="1.5.3",
                           role="Comparator for identity-by-descent detection on imputed downsampled ancient human genomes.",
                           reported_result="No between-person calls in the tested four Afanasievo individuals.",
                           benchmark_individuals=["I2105", "I3950", "I5273", "I5279"],
                           benchmark_pairs=6, reference_segments=134,
                           supplement=dict(note=10, pdf_pages=[27, 30],
                                           sha256="c2099178eba1002870df19d4e15e21ae0ddd4fb5710ae9de431fa6a3366dac34"),
                           reported_marker_filter="MAF > 0.01 and imputation INFO > 0.8.",
                           reported_parameter_examples="Genotype extension and up to ten homozygous and heterozygous mismatches per slice.",
                           exact_run_grid=None, released_phased_replicates=None,
                           distinct_comparator=dict(tool_id="germline2", reported_version="1.0"))
    if len(identities) != 250 or applied != ["P078"] or candidate != [("P078", 21, papers["P078"]["primary"]["sha256"])]:
        raise ValueError("Inspect a new software candidate before publishing")
    return dict(status="PASS", screened=len(fixed), direct=applied, papers=papers,
                fulltext_lexical_hits=fulltext_ids, indexed_lexical_hits=dict(mentions),
                software_candidate_paragraphs=candidate,
                xml_corpus_sha256=sha(json.dumps(identities, separators=(",", ":")).encode()),
                screening=("Whole-word GERMLINE excluding GERMLINE2 variants. Checked indexed paragraphs for "
                           "capitalized software name or IBD, shared-haplotype, source-author, URL or version "
                           "signals within 175 characters. Cross-checked the catalog and the article's version statement."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    report = audit(args.xml_cache)
    data = json.dumps(report, indent=2) + "\n"
    if args.out.exists() and args.out.read_text(encoding="utf-8") != data:
        raise ValueError("Refusing to replace a different source audit")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes(data.encode())
    print(report["screened"], "papers,", len(report["software_candidate_paragraphs"]), "candidate paragraph")
