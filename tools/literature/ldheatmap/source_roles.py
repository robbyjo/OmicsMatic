"""Re-screen the frozen 250-article corpus for LDheatmap and verify its attributed use."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs, words


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    base = ROOT / "docs/literature"
    corpus = json.loads((base/"omics-2023-2026/papers.json").read_bytes())
    earlier = json.loads((base/"gviz/SOURCE-ROLES.json").read_bytes())["roles"]["ldheatmap"]
    pattern = re.compile(r"\bLD[\s_-]*heatmap\b", re.I)
    matches, papers, identities = [], {}, []
    for row in corpus:
        content = gzip.decompress((cache/(row["pmcid"]+".xml.gz")).read_bytes())
        identity = sha(content)
        if identity != row["xml_sha256"]:
            raise ValueError("Article XML differs: " + row["paper_id"])
        identities.append([row["paper_id"],identity])
        root = ET.fromstring(content)
        if pattern.search(words(root)):
            matches.append(row["paper_id"])
        for para in paragraphs(root):
            # Qualify explicit software names. Plain prose "LD heatmap" can describe a plot.
            name = re.search(r"\bLDheatmap\b",para["text"],re.I)
            if not name:
                continue
            pid = row["paper_id"]
            initial = earlier[pid]["primary"]
            if pid in papers or sha(para["text"].encode()) != initial["paragraph_sha256"]:
                raise ValueError("Unexpected additional or revised attributed use in " + pid)
            primary = dict(index=para["paragraph_index"],section=para["section"],
                           sha256=initial["paragraph_sha256"],matched_text=name.group())
            if primary["index"] != initial["paragraph_index"] or primary["section"] != initial["section"]:
                raise ValueError("Methods locator differs")
            fig = root.find(".//fig[@id='fig3']/caption")
            caption = words(fig)
            if not all(key in caption for key in ("600-kb","72,635","1,487","GRCh38")):
                raise ValueError("Published figure caption differs")
            papers[pid] = dict(doi=row["doi"],pmcid=row["pmcid"],xml_sha256=identity,
                               reported_version=None,primary=primary,figure3_caption_sha256=sha(caption.encode()),
                               role="Plotted pairwise r-squared among variants of interest using LDheatmap in R.")
    if len(corpus)!=250 or sorted(papers)!=["P175"] or list(earlier)!=["P175"]:
        raise ValueError("Fixed cohort or directly attributed software occurrences changed")
    return dict(status="PASS",screened=len(corpus),direct=sorted(papers),papers=papers,
                xml_corpus_sha256=sha(json.dumps(identities,separators=(",",":")).encode()),
                broad_all_article_text_hits=matches,
                screening="Screened every article XML, including a broad secondary search for LD heatmap prose. Only an explicit methods attribution counts as a tool use.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=audit(args.xml_cache)
    data=json.dumps(result,ensure_ascii=False,indent=2)+"\n"
    if args.out.exists() and json.loads(args.out.read_bytes())!=result:
        raise ValueError("Existing source record differs")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(data,encoding="utf8",newline="\n")
    print("Verified",result["screened"],"article XMLs and the P175 methods citation.")
