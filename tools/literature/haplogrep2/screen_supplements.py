"""Rescreen exactly the previously verified human-study supplemental PDFs for HaploGrep mentions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT / "tools/literature"))
from tracer import screen_supplements as screened
PATTERN = re.compile(r"(?i)haplo[\s_\-]*grep")


def audit(previous):
    screened.NAME = PATTERN
    def scan(item):
        pmc, name = item["source"].split("/")[-2:]
        row = screened.scan((item["paper_id"], pmc.removesuffix(".1"), name))
        if (row["sha256"],row["pages"])!=(item["sha256"],item["pages"]):
            raise ValueError("Changed original supplement")
        return row
    with ThreadPoolExecutor(max_workers=3) as pool:
        docs = list(pool.map(scan,previous["documents"]))
    return dict(software="HaploGrep", scope=previous["scope"], documents=docs,
                pages=sum(d["pages"] for d in docs),
                optical_pages=sum(len(d["optical_pages"]) for d in docs))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-screen",type=Path,default=ROOT/"docs/literature/tracer/SUPPLEMENT-SCREEN.json")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    args.out.write_bytes((json.dumps(audit(json.loads(args.original_screen.read_bytes())),indent=2)+"\n").encode())
