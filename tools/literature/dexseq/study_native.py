"""Replay the packaged switches operation on the deposited and stable-gene-ID forms of Table S9."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(source, actual, id_field):
    if len(source)!=len(actual) or len(source)!=509:
        raise ValueError("Missing study rows")
    minima = {}
    for row in source:
        group = (row[id_field], row["Condition 1"], row["Condition 2"])
        if group[0] not in {"NA",""}:
            minima[group] = min(minima.get(group,1.),float(row["Isoform switch q-value"]))
    counts = Counter()
    by_pair = {}
    for r,v in zip(source,actual):
        group=(r[id_field],r["Condition 1"],r["Condition 2"])
        identifier=(v["gene_id"],v["condition_1"],v["condition_2"])
        if identifier!=group or r["Isoform ID"]!=v["feature_id"]:
            raise ValueError("Input order or identity changed")
        delta=float(r["dIF"])
        q=float(r["Isoform switch q-value"])
        fields={"IF1":float(r["IF1"]), "IF2":float(r["IF2"]), "dIF":delta,
                "dIF_from_means":float(r["IF2"])-float(r["IF1"]), "isoform_switch_q_value":q}
        for k,n in fields.items():
            if float(v[k])!=n: raise ValueError("Mismatch in "+k)
        if group in minima:
            assert float(v["minimum_supplied_q_for_gene_in_contrast"])==minima[group]
        else:
            assert v["minimum_supplied_q_for_gene_in_contrast"]=="NA"
            counts["missing_gene_minima"]+=1
        direction="up" if delta>0 else "down" if delta<0 else "unchanged"
        passed=abs(delta)>0.1 and q<0.05
        assert v["direction"]==direction and v["passes_strict_screen"]==str(passed).lower()
        pair=by_pair.setdefault(group[1]+"-"+group[2],Counter())
        pair["rows"]+=1;pair["pass"]+=int(passed);pair[direction]+=1
        counts["rows"]+=1;counts["strict_passes"]+=int(passed);counts["boundary_rows"]+=abs(delta)==0.1
    return dict(rows=dict(counts),contrasts={k:dict(v) for k,v in by_pair.items()},
                exact_input_rows=True,exact_fractions=True,exact_published_dIF=True,exact_dIF_from_means=True,
                exact_q_and_minima=True,exact_effect_direction=True,exact_strict_decisions=True)


def main(args):
    with args.jar.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    if args.sha256!=digest:raise ValueError("Unexpected package bytes")
    args.out.mkdir(mode=0o700,parents=True,exist_ok=False)
    source=read(args.source)
    workbook_columns=[c for c in source[0] if c!="gene_id"]
    author=args.out/"workbook-columns.tsv"
    with author.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=workbook_columns,extrasaction="ignore",delimiter="\t",lineterminator="\n")
        writer.writeheader();writer.writerows(source)
    receipt={"status":"PASS","jar_sha256":digest,"operation":"dexseq switches","profiles":{}}
    for name,path,group in (("author_gene_names",author,"Gene name"),("ensembl_gene_ids",args.source,"gene_id")):
        dest=args.out/name
        subprocess.run(["java","-jar",str(args.jar),"dexseq","switches","--results",str(path),"--out",str(dest)],check=True)
        actual=read(dest/"switches.tsv")
        receipt["profiles"][name]=check(source,actual,group)
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","source","out","receipt"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--sha256",required=True)
    main(p.parse_args())
