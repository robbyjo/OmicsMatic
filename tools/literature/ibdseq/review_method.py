"""Check the measured cohorts and computational results reported in the IBDseq method paper."""
import argparse
import hashlib
from html import unescape
import json
from pathlib import Path
import re
import urllib.request

ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC3824133/?report=xml"
DOI = "10.1016/j.ajhg.2013.09.014"


def main(root):
    path = root / "method.html"
    if not path.is_file():
        req = urllib.request.Request(ARTICLE, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as source:
            path.write_bytes(source.read())
    body = path.read_text()
    paragraphs = [
        " ".join(unescape(re.sub("<[^>]+>", " ", text)).split())
        for text in re.findall(r"<p\b[^>]*>([\s\S]*?)</p>", body)
    ]
    def paragraph(prefix):
        matches = [p for p in paragraphs if p.startswith(prefix)]
        assert len(matches) == 1, prefix
        return matches[0]
    uk = paragraph("We analyzed whole-genome sequence data for 2,432")
    pops = paragraph("We analyzed whole-genome sequence data from European populations")
    timing = paragraph("Computing time for chromosome 1 of the UK10K data")
    sizes = {k:int(v) for k,v in re.findall(r"\((CEU|GBR|TSI|FIN), n = (\d+)\)", pops)}
    assert sizes == {"CEU":85, "GBR":89, "TSI":98, "FIN":93}
    uk_n = [int(v.replace(",","")) for v in re.findall(r"n = ([0-9,]+)\)", uk)]
    depth = float(re.search(r"median depth of ([0-9.]+) reads", uk).group(1))
    accessions = re.findall(r"EGAD\d+", uk)
    assert uk_n == [740,1692] and sum(uk_n) == 2432 and depth == 7.6 and len(accessions)==2
    runtimes = re.findall(r"was (\d+) (hr|min) for IBDseq with (\d+) computing threads", timing)
    variants = [1000*int(v) for v in re.findall(r"included (\d+)K variants", timing)]
    assert runtimes == [("29","hr","12"),("52","min","6")] and variants == [539000,175000]
    evidence = {
        "status":"PASS", "doi":DOI, "pmcid":"PMC3824133", "source":ARTICLE,
        "retrieved_document_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
        "uk10k":{"n":sum(uk_n),"ALSPAC":uk_n[0],"TwinsUK":uk_n[1],"controlled_access":accessions,
                 "median_sequencing_depth":depth,"chromosome":1,"approximate_variants":variants[0],
                 "reported_runtime_hours":int(runtimes[0][0]),"reported_threads":int(runtimes[0][2])},
        "phase1_1000_genomes":{"n":sum(sizes.values()),"populations":sizes,"chromosome":1,
                  "approximate_variants":variants[1],"reported_runtime_minutes":int(runtimes[1][0]),
                  "reported_threads":int(runtimes[1][2])},
        "scope":"Reported chromosome 1 timing and measured cohort evidence. The independent 30x chromosome 22 family comparison uses a later dataset. No controlled UK10K rerun or simulation accuracy claim."
    }
    (root/"REVIEW-PUBLICATION.json").write_text(json.dumps(evidence,indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    main(parser.parse_args().root)
