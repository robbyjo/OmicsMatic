"""Export ancestor iteration order using the Python and ontology of a popV run."""
import argparse
import csv
import gzip
from pathlib import Path
import networkx as nx
from popv._utils import make_ontology_dag


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ontology",type=Path,required=True)
    p.add_argument("--predictions",type=Path,required=True)
    p.add_argument("--methods",required=True,help="Comma-separated classifier columns")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    graph=make_ontology_dag(str(a.ontology))
    labels=set()
    op=gzip.open if a.predictions.suffix==".gz" else open
    with op(a.predictions,"rt",encoding="utf-8",newline="") as f:
        rows=csv.DictReader(f,delimiter="\t")
        methods=a.methods.split(",")
        if not rows.fieldnames or any(m not in rows.fieldnames for m in methods):
            raise ValueError("Missing classifier column in predictions")
        for row in rows:
            labels.update(row[m] for m in methods if row[m])
    missing=labels-set(graph)
    if missing:
        raise ValueError("Labels absent from supplied ontology: "+", ".join(sorted(missing)))
    with a.out.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["label","ancestor"])
        for term in sorted(labels):
            w.writerows((term,ancestor) for ancestor in nx.descendants(graph,term))


if __name__=="__main__":
    main()
