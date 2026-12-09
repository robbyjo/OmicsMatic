"""Re-screen all frozen article records and verify the P123 method citation and its limits."""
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
from collect_omics_review import paragraphs, words


def sha(b):
    return hashlib.sha256(b).hexdigest()


def audit(cache):
    corpus = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    explicit = re.compile(r"\b(?:gwas[\s_-]*(?:catalog[\s_-]*)?(?:sumstats|summary[\s_-]*statistics)[\s_-]*harmoni[sz](?:er|ation)|(?:gwas[\s_-]*catalog)[\s_-]+harmoni[sz](?:er|ation)\b)", re.I)
    broad, papers, identities = [], {}, []
    for p in corpus:
        data = gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        identity = sha(data)
        if identity != p["xml_sha256"]:
            raise ValueError("The article XML differs from the frozen collection")
        identities.append([p["paper_id"], identity])
        root = ET.fromstring(data)
        if explicit.search(words(root)):
            broad.append(p["paper_id"])
        for para in paragraphs(root):
            match = explicit.search(para["text"])
            if match is None:
                continue
            pid = p["paper_id"]
            uses = [u for u in p["tools"] if u["tool_id"] == "gwas-sumstats-harmoniser"]
            if len(uses)!=1 or pid in papers or pid!="P123":
                raise ValueError("Review a new or repeated attribution: "+pid)
            text = para["text"]
            digest = sha(text.encode())
            if digest!=uses[0]["evidence_paragraph_sha256"] or not all(x in text for x in
                ["hg38 to hg19","genome-wide nonpalindromic variants","following the procedure implemented",
                 "MAF > 0.5%","R2 > 0.7","at least two datasets"]):
                raise ValueError("Source method or eligibility criteria differ")
            article_table = root.find(".//table-wrap")
            if "A1, noneffect allele; A2, effect allele" not in words(article_table):
                raise ValueError("Japanese allele definitions differ")
            cols=[[words(c) for c in row] for row in article_table.findall(".//tr")]
            if not any("rs80079921" in q and "G/GA" in q and "Chr. 6: 32371887" in q for q in cols):
                raise ValueError("Japanese lead table differs")
            if not any("rs2199759" in q and "A/T" in q and "Chr. 11: 127543772" in q for q in cols):
                raise ValueError("Japanese lead table differs")
            papers[pid]=dict(pmcid=p["pmcid"],doi=p["doi"],xml_sha256=identity,
                primary=dict(index=para["paragraph_index"],section=para["section"],sha256=digest,matched_text=match.group()),
                reported_version=None,attribution="Method followed; execution and version unspecified",
                strand_method="Calculated the consensus rate among genome-wide nonpalindromic variants after lifting hg38 inputs to hg19.",
                cohort_filters="MAF greater than 0.5%, imputation quality R-squared greater than 0.7 and representation in at least two datasets.",
                reported_vote_threshold=None, recorded_pre_harmonization_counts=None,
                lead_table_sha256=sha(json.dumps(cols,ensure_ascii=False,separators=(",",":")).encode()))
    if len(corpus)!=250 or sorted(papers)!=["P123"]:
        raise ValueError("Unexpected study population or source-use count")
    return dict(status="PASS",screened=len(corpus),direct=sorted(papers),papers=papers,broad_full_text_hits=broad,
                xml_corpus_sha256=sha(json.dumps(identities,separators=(",",":")).encode()),
                screening="Name variants across the full XML and all indexed article paragraphs. The single direct name is a method attribution.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    doc=audit(args.xml_cache)
    if args.out.exists() and json.loads(args.out.read_bytes())!=doc:
        raise ValueError("Existing source record differs")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(doc,ensure_ascii=False,indent=2)+"\n",encoding="utf8",newline="\n")
    print("Verified",doc["screened"],"fixed articles and the P123 method attribution.")
