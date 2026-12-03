"""Verify native summaries and original versus packaged InterProScan match populations."""
import argparse
import ast
from collections import Counter, defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import re


def records(path):
    with path.open(newline="") as f:
        return [r for r in csv.reader(f,delimiter="\t",quoting=csv.QUOTE_NONE) if r]


def summary(tsv,results):
    rows=records(tsv)
    proteins=list(csv.DictReader((results/"proteins.tsv").open(),delimiter="\t"))
    by_id={p["protein"]:p for p in proteins}
    masks={p["protein"]:bytearray(int(p["length"])) for p in proteins}
    terms=defaultdict(set)
    pairs=set()
    signatures=defaultdict(set)
    entries=defaultdict(set)
    applications=defaultdict(set)
    counts=Counter()
    pfam=[]
    for r in rows:
        name=r[0]
        p=by_id[name]
        assert p["md5"].lower()==r[1].lower() and p["length"]==r[2]
        start,end=int(r[6])-1,int(r[7])
        masks[name][start:end]=b"\1"*(end-start)
        counts[name]+=1
        signatures[name].add((r[3],r[4]))
        applications[name].add(r[3])
        entry=r[11] if len(r)>11 else ""
        if entry and entry!="-":entries[name].add(entry)
        if r[3]=="Pfam":pfam.append([name,r[4],r[5],r[6],r[7],r[8],entry])
        if len(r)>13:
            for go,source in re.findall(r"(GO:\d{7})(?:\(([^)]+)\))?",r[13]):
                pairs.add((name,go))
                if source:terms[name,go].update(source.split(","))
    for p in proteins:
        name=p["protein"]
        assert int(p["match_records"])==counts[name]
        assert int(p["matched_span_residues"])==sum(masks[name])
        assert int(p["distinct_signatures"])==len(signatures[name])
        assert p["applications"]=="|".join(sorted(applications[name]))
        assert p["interpro_entries"]=="|".join(sorted(entries[name]))
    assert records(results/"pfam-domains.tsv")[1:]==pfam
    gene_go={(p["protein"],p["go_term"]):p["reported_sources"] for p in csv.DictReader((results/"protein-go.tsv").open(),delimiter="\t")}
    assert set(gene_go)==pairs and all(gene_go[k]==",".join(sorted(terms[k])) for k in pairs)
    return dict(match_records=len(rows),proteins=len(proteins),proteins_with_hits=len(counts),pfam_rows=len(pfam),
                go_pairs=len(pairs),all_protein_fields_equal=True,all_pfam_rows_equal=True,all_go_pairs_and_sources_equal=True)


def author_example():
    root=Path("example-native/results")
    q=summary(Path("Gel.pep.tsv"),root)
    module=ast.parse(Path("authors_GO.py").read_text())
    names={"process_file","process_go_file"}
    funcs=[f for f in module.body if isinstance(f,ast.FunctionDef) and f.name in names]
    assert {f.name for f in funcs}==names
    # The source has top-level filesystem operations. Execute only its two original data transformations.
    scope={"os":os}
    exec(compile(ast.Module(body=funcs,type_ignores=[]),"authors_GO.py","exec"),scope)
    for d in ["oracle-filtered","oracle-selected"]:Path(d).mkdir(exist_ok=True)
    scope["process_file"]("Gel.pep.tsv","oracle-filtered")
    scope["process_go_file"]("oracle-filtered/Gel.pep.tsv","oracle-selected")
    a=Path("oracle-selected/Gel.pep.tsv").read_bytes()
    b=(root/"wheat-example-go.tsv").read_bytes()
    assert a==b
    union=defaultdict(set)
    for name,term,_ in records(root/"protein-go.tsv")[1:]:union[name].add(term)
    chosen=records(root/"wheat-example-go.tsv")
    q.update(author_file_sha256=hashlib.sha256(a).hexdigest(),author_rows=len(chosen),author_bytes_equal=True,
             proteins_with_different_term_set=sum(set(re.findall(r"GO:\d{7}",go))!=union[name] for name,go in chosen))
    return q


def compare(direct,package):
    raw=package/"results/matches.tsv"
    def normalized(path):
        # The date field records execution date. Keep every other column and duplicate multiplicity.
        return Counter(tuple(r[:10]+r[11:]) for r in records(path))
    if normalized(direct)!=normalized(raw):raise ValueError(f"Direct and packaged match tables differ: {direct}")
    q=summary(raw,package/"results")
    q.update(all_original_records_equal_except_date_and_order=True,applications=sorted({r[3] for r in records(raw)}))
    return q


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--direct",type=Path)
    p.add_argument("--package",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if bool(a.direct)!=bool(a.package):p.error("Supply both direct TSV and packaged output")
    result=compare(a.direct,a.package) if a.direct else author_example()
    a.out.write_text(json.dumps(result,indent=2)+"\n")
