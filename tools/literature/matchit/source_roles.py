"""Find explicitly named MatchIt uses in the fixed 250-paper corpus and qualify P216."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs, words


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    corpus = json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    name = re.compile(r"\bMatchIt\b",re.I)
    papers, broad, identities = {}, [], []
    for paper in corpus:
        data = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        digest = sha(data)
        if digest!=paper["xml_sha256"]:
            raise ValueError("Published paper XML changed: "+paper["paper_id"])
        pid = paper["paper_id"]
        identities.append((pid,digest))
        root = ElementTree.fromstring(data)
        if name.search(words(root)):
            broad.append(pid)
        for para in paragraphs(root):
            if not name.search(para["text"]):
                continue
            uses = [u for u in paper["tools"] if u["tool_id"]=="matchit"]
            text = para["text"]
            if pid!="P216" or pid in papers or len(uses)!=1:
                raise ValueError("Review new MatchIt attribution in "+pid)
            evidence = sha(text.encode())
            if uses[0]["evidence_paragraph_sha256"]!=evidence or not all(
                term.lower() in text.lower() for term in ("100 autosomal exons","GC content and length",
                                                          "less than 10","propensity score","capture kit")):
                raise ValueError("Published method or inclusion condition changed")
            papers[pid] = dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=digest,
                primary=dict(index=para["paragraph_index"],section=para["section"],sha256=evidence,
                             matched_text=name.search(text)[0]),
                role="Match autosomal exons to selected Y exons on GC content and length for sequencing coverage normalization.",
                units="Genomic exons on GRCh38",reported_version=None,
                source_release="MosCoverY v1, commit 9244f6760b0a3200ad45389a65798217a05a49dc",
                matching="Propensity scores, nearest neighbors without replacement, requested ratio 100; discard controls outside treated support; standardized named calipers GC=0.01, length=5.",
                cohort_filter="Publication describes fewer than 10 gains and losses; the released script retains both counts less than or equal to 10.")
    if len(corpus)!=250 or list(papers)!=["P216"]:
        raise ValueError("Unexpected fixed-corpus population or MatchIt source use")
    return dict(status="PASS",screened=len(corpus),direct=sorted(papers),papers=papers,
                broad_full_text_hits=broad,xml_corpus_sha256=sha(json.dumps(identities,separators=(",",":")).encode()),
                screening="Case-insensitive MatchIt word in complete article XML and indexed analysis paragraphs.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=audit(args.xml_cache)
    if args.out.exists() and json.loads(args.out.read_bytes())!=result:
        raise ValueError("Existing MatchIt attribution record differs")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    print("Screened",result["screened"],"papers. Direct uses:",result["direct"])
