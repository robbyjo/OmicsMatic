"""Search linked method/report PDFs from six reviewed human population papers for Tracer."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.request import Request, urlopen

# Distinct PDF media attachments in the frozen PMC XML of these human population studies.
STUDIES = {
    "P025": ("PMC11839475", "41586_2024_8420", [1,2,9]),
    "P033": ("PMC10733147", "41586_2023_6842", [2,3]),
    "P041": ("PMC10733150", "41586_2023_6831", [1,2]),
    "P045": ("PMC12872451", "41586_2025_9811", [1,2]),
    "P071": ("PMC12711557", "41586_2025_9799", [1,2]),
    "P078": ("PMC10786714", "41588_2023_1582", [1,2,3]),
}
NAME = re.compile(r"(?<![\w-])tracer(?![\w-])",re.I)


def scan(case):
    paper, pmc, name = case
    uri = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{name}"
    with urlopen(Request(uri,headers={"User-Agent":"OmicsMatic literature review"}), timeout=120) as res:
        contents = res.read()
    if not contents.startswith(b"%PDF-"):
        raise ValueError("Not an original PDF: " + uri)
    extracted = subprocess.run(["pdftotext","-layout","-","-"], input=contents, check=True, capture_output=True)
    pages = extracted.stdout.decode("utf8").split("\f")
    if pages and not pages[-1].strip():
        pages.pop()
    optical = []
    for i,text in enumerate(pages,1):
        if text.strip():
            continue
        with tempfile.TemporaryDirectory() as temp:
            prefix = Path(temp)/"page"
            subprocess.run(["pdftoppm","-f",str(i),"-l",str(i),"-singlefile","-r","170","-gray","-",prefix],
                           input=contents,check=True,capture_output=True)
            image = prefix.with_suffix(".pgm")
            with image.open("rb") as f:
                if f.readline().strip() != b"P5": raise ValueError("Expected PGM image")
                dims = f.readline()
                while dims.startswith(b"#"): dims = f.readline()
                width,height=map(int,dims.split())
                if f.readline().strip()!=b"255": raise ValueError("Unexpected grayscale range")
                pixels=f.read()
            if len(pixels)!=width*height: raise ValueError("Incomplete rendered page")
            if min(pixels)<245:
                found=subprocess.run(["tesseract",image,"stdout","-l","eng"],capture_output=True,check=True)
                words=found.stdout.decode("utf8")
                method="tesseract"
            else:
                words=""
                method="blank_render"
            optical.append({"page":i,"method":method,"ocr_words":len(words.split()),"matches":len(NAME.findall(words))})
    hits = [{"page":i,"matches":len(NAME.findall(page))} for i,page in enumerate(pages,1) if NAME.search(page)]
    return dict(paper_id=paper,source=uri,sha256=hashlib.sha256(contents).hexdigest(),bytes=len(contents),
                pages=len(pages),pages_with_extractable_text=sum(bool(p.strip()) for p in pages),matched_pages=hits,optical_pages=optical)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    cases=[(paper,pmc,prefix+f"_MOESM{i}_ESM.pdf") for paper,(pmc,prefix,ids) in STUDIES.items() for i in ids]
    with ThreadPoolExecutor(max_workers=3) as ex:
        rows=list(ex.map(scan,cases))
    version=subprocess.run(["pdftotext","-v"],capture_output=True,text=True,check=True).stderr.splitlines()[0]
    result=dict(scope="All pages of 14 PDF attachments in six human population and ancient-DNA papers. Image-only pages were rendered and checked with optical character recognition.",
                pdf_reader=version,ocr=subprocess.check_output(["tesseract","--version"],text=True).splitlines()[0],documents=rows)
    args.out.write_bytes((json.dumps(result,indent=2)+"\n").encode())
    for row in rows:
        hits = row["matched_pages"] + [page for page in row["optical_pages"] if page["matches"]]
        if hits:
            print(row["paper_id"], hits)
