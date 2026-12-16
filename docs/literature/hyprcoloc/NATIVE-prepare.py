"""Build allele-aligned beta/SE matrices for the independent FinnGen release control."""
import argparse
import csv
from pathlib import Path

ENDPOINTS = ("E4_HYPERCHOL", "E4_LIPOPROT", "I9_CHD", "K11_CHOLELITH")
CASES = {
    "four-fixed": (ENDPOINTS,False,False,0.0001,0.98,0.5),
    "four-cluster": (ENDPOINTS,True,False,0.0001,0.98,0.5),
    "four-uniform-fixed": (ENDPOINTS,False,True,0.0001,0.98,0.7),
    "four-uniform-cluster": (ENDPOINTS,True,True,0.0001,0.98,0.7),
    "four-prior-sensitivity": (ENDPOINTS,True,False,0.00005,0.95,0.8),
    "three-fixed": (ENDPOINTS[:3],False,False,0.0001,0.98,0.5),
    "pair-lipids": (ENDPOINTS[:2],False,False,0.0001,0.98,0.5),
    "pair-different": (ENDPOINTS[2:],True,False,0.0001,0.98,0.5),
}

def prepare(source, work):
    panels = {}
    design = None
    for endpoint in ENDPOINTS:
        with (source/endpoint/"range.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        keys = [":".join(r[k] for k in ("#chrom","pos","ref","alt")) for r in rows]
        if len(set(keys)) != 535 or len(rows) != len(set(keys)) or (design is not None and design != keys):
            raise ValueError(f"Duplicate or unaligned variants in {endpoint}")
        design = keys
        panels[endpoint] = rows
    for case, (traits, *settings) in CASES.items():
        directory = work/case
        directory.mkdir(exist_ok=True,parents=True)
        for filename, field in [("betas.tsv","beta"), ("ses.tsv","sebeta")]:
            with (directory/filename).open("x", encoding="utf-8", newline="") as out:
                writer = csv.writer(out, delimiter="\t", lineterminator="\n")
                writer.writerow(["variant", *traits])
                for i, variant in enumerate(design):
                    writer.writerow([variant, *(panels[t][i][field] for t in traits)])
        with (directory/"settings.tsv").open("x", encoding="utf-8") as out:
            print("branch_bound","uniform_priors","prior_1","prior_2","threshold",sep="\t",file=out)
            print(*(str(v).upper() if isinstance(v,bool) else v for v in settings), sep="\t",file=out)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    args=p.parse_args()
    prepare(args.source,args.work)
