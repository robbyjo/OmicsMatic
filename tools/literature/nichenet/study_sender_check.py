"""Compare the literal and independently supported sender-column candidates on identical inputs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from study_package import invoke


def run(stage,jar,sha):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==sha
    root=stage.resolve()/"analysis";d=root/"F2h"
    lr=list(csv.DictReader((root/"lr.tsv").open(),delimiter="\t"))
    receptors=set((d/"background-sensitivity.txt").read_text().splitlines())
    ligands=set((d/"ligands.txt").read_text().splitlines())
    sets={};report={}
    for mode,source in (("literal","senders.txt"),("figure-mapped","senders-figure-mapped.txt")):
        col=d/source;senders=set(col.read_text().splitlines())
        direct=list(dict.fromkeys(row["from"] for row in lr if row["from"] in senders and row["to"] in receptors))
        if mode=="literal":
            result=d/"candidates"
        else:
            result=invoke(jar,d,"candidates-"+mode,"candidates",dict(sender=col,receiver=d/"background-sensitivity.txt",**{"lr-network":root/"lr.tsv"}))
        java=(result/"candidates.txt").read_text().splitlines()
        assert java==direct
        sets[mode]=set(java)
        report[mode]=dict(sender_genes=len(senders),potential_ligands=len(java),published_ligands_recovered=len(ligands&sets[mode]),exact_ordered_agreement=True)
    report.update(only_literal=len(sets["literal"]-sets["figure-mapped"]),only_figure_mapped=len(sets["figure-mapped"]-sets["literal"]))
    (stage/"STUDY-SENDERS.json").write_text(json.dumps(dict(status="PASS_WITH_LABEL_DISCREPANCY",jar_sha256=sha,
        literal_supplement_headers=["MeanExp_WM3","MeanExp_WM4"],figure_supported_supplement_headers=["MeanExp_WM4","MeanExp_WM2"],comparisons=report),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("--sha256",required=True)
    a=p.parse_args();run(a.stage,a.jar,a.sha256)
