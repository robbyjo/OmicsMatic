"""Download the four public article/figure files used in the P041 aggregate study check."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from urllib.request import urlopen


BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/"
SOURCES = (
    ("P041.pdf","PMC10733150.1.pdf","0dd946d6d11c6c1c6c964e37ca1d61de4dfc45f4b12e8b09a9ab75885f6f11b0"),
    ("P041-supp.pdf","41586_2023_6831_MOESM1_ESM.pdf","58b68e684069ca7a21fc279096d3a984120731618b427dac76b22413e9c8bfec"),
    ("P041-reporting.pdf","41586_2023_6831_MOESM2_ESM.pdf","239d7c9cd58642eca19524a93400ba64e8e0ea294a60d2bd28188192e0ca5d55"),
    ("P041-Fig10.jpg","41586_2023_6831_Fig15_ESM.jpg","32cae28443b2d16fd450f9ab04a200c4d87378953bd4a5383dc93bfa3f59485a"),
)


def obtain(refs):
    refs.mkdir(parents=True,exist_ok=True)
    entries=[]
    for name,member,digest in SOURCES:
        path=refs/name
        if path.exists():
            raw=path.read_bytes()
        else:
            with urlopen(BASE+member,timeout=120) as response:
                raw=response.read()
        if hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError(f"Published {name} has a different SHA-256.")
        if not path.exists():
            path.write_bytes(raw)
        entries.append(dict(name=name,source_url=BASE+member,sha256=digest,bytes=len(raw)))
    return entries


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--mirror",action="store_true")
    args=parser.parse_args()
    rows=obtain(args.refs)
    if args.mirror:
        if not (Path(__file__).parent/"study_lock.py").exists():
            sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"washu"))
        from study_lock import mirror
        rows=mirror(args.refs,rows,"fhs-data","joehanes/omicsmatic/references/treeannotator/p041-published-figures-v1/")
    record=dict(status="PASS",license="Article CC BY 4.0",article_doi="10.1038/s41586-023-06831-w",
                objects=rows,bytes=sum(x["bytes"] for x in rows))
    args.out.write_text(json.dumps(record,indent=2)+"\n")
