"""Inspect traceable original ADMIXTOOLS and separately named R software in published human supplements."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.request import urlopen

URL = "https://pmc-oa-opendata.s3.amazonaws.com/"
NAMES = re.compile(r"(?<![A-Za-z])(?:admix(?:ture)?[\s_-]*tools(?:[\s_-]*2)?|qp(?:[34]pop|dstat|dslow|graph|adm(?:ix)?|wave|bound|f4ratio|4diff|ff3base|fstats?|fmv|mix|ratio)|convertf|rolloff|find[\s_]*graphs?)(?![A-Za-z])", re.I)


def mentions(text):
    return dict(sorted(Counter(re.sub(r"\s+", "", m.group(0).lower()) for m in NAMES.finditer(text)).items()))


def check(key):
    paper, name, previous_sha = key
    url = URL + name
    raw = urlopen(url, timeout=120).read()
    checksum = sha256(raw).hexdigest()
    if previous_sha and previous_sha != checksum:
        raise ValueError("Changed original PDF at " + url)
    text = subprocess.run(["pdftotext","-layout","-","-"],input=raw,check=True,capture_output=True).stdout.decode().split("\f")
    if text and not text[-1].strip():
        text.pop()
    records = []
    for i,page in enumerate(text,1):
        source = "text"
        if not page.strip():
            with tempfile.TemporaryDirectory() as tmp:
                pref = Path(tmp)/"page"
                subprocess.run(["pdftoppm","-f",str(i),"-l",str(i),"-gray","-r","170","-singlefile","-",str(pref)],input=raw,check=True,capture_output=True)
                page = subprocess.run(["tesseract",str(pref)+".pgm","stdout","-l","eng"],check=True,capture_output=True).stdout.decode()
            source = "OCR"
        records.append(dict(page=i, source=source, matches=mentions(page)))
    return dict(paper_id=paper, source_url=url, sha256=checksum, bytes=len(raw), pages=len(text),
                text_pages=sum(v["source"]=="text" for v in records),
                optical_pages=[v["page"] for v in records if v["source"]=="OCR"],
                matched_pages=[v for v in records if v["matches"]])


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--previous-screen",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    docs=json.loads(a.previous_screen.read_bytes())["documents"]
    files=[(r["paper_id"],r["source"].removeprefix(URL),r["sha256"]) for r in docs]
    files.extend([("P149","PMC10632135.1/41588_2023_1538_MOESM"+str(n)+"_ESM.pdf",None) for n in (1,2)])
    files.extend([("P180","PMC11739871.1/mmc1.pdf",None)])
    with ThreadPoolExecutor(3) as ex:
        results=list(ex.map(check,files))
    out=dict(status="PASS", scope="Fourteen previously enumerated PDFs of six human studies plus P149 methods and reporting form and P180 supplemental figures. The P149 Reactome pathway report and P180 article reprint were outside this methods screen.", documents=results,
             pages=sum(v["pages"] for v in results), optical_pages=sum(len(v["optical_pages"]) for v in results))
    a.out.write_bytes((json.dumps(out,indent=2)+"\n").encode())


if __name__=="__main__":
    main()
