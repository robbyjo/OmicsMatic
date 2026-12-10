"""Retain actual original outputs on the generated panel for matrices at the S9 rounding boundary."""
import argparse
import csv
from pathlib import Path


def extract(work,output):
    def rows(name):
        with (work/name).open(encoding="utf8") as file:
            return list(csv.DictReader(file,delimiter="\t"))
    studies=rows("s9.tsv")
    boundary={(r["id"],r["population"]):r for r in rows("gaussian.tsv")
              if r["mode"]=="package-0.1.0" and r["eligible"]=="FALSE"}
    if len(boundary)!=27:raise ValueError("Unexpected number of original rounding-boundary results")
    with output.open("x",encoding="utf8",newline="") as file:
        writer=csv.writer(file,delimiter="\t",lineterminator="\n")
        writer.writerow(["source_sheet_row","exposure","outcome","population","min_eigenvalue",
                         "direct_R_status","generated_panel_beta","signed_stat","p_value","diagnostic"])
        for r in rows("direct-original.tsv"):
            q=boundary.get((r["id"],r["population"]))
            if q is None:continue
            c=studies[int(r["id"])-1]
            writer.writerow([c["sheet_row"],c["exposure"],c["outcome"],r["population"],q["min_eigenvalue"],
                             r["status"],r["beta"],r["signed"],r["p"],r["diagnostic"]])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark",type=Path);parser.add_argument("output",type=Path)
    args=parser.parse_args();extract(args.benchmark,args.output)
