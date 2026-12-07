"""Build separately licensed GOA controls for reported P131 term names on chr21–22.

Use March 6 2023 Gene Ontology (CC BY 4.0) and human GOA, and the GSA-MiXeR
release coordinates. Positive protein annotations propagate via is_a and part_of.
The resulting sets have independent membership, restricted to chromosomes 21/22.
"""
import argparse
from collections import defaultdict
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path


TERMS = {"GOCC_NEURON_PROJECTION": "neuron projection",
         "GOCC_SOMATODENDRITIC_COMPARTMENT": "somatodendritic compartment",
         "GOBP_TRIGLYCERIDE_METABOLIC_PROCESS": "triglyceride metabolic process",
         "GOBP_REVERSE_CHOLESTEROL_TRANSPORT": "reverse cholesterol transport",
         "GOMF_DOPAMINE_BINDING": "dopamine binding",
         "GOBP_COMMISSURAL_NEURON_AXON_GUIDANCE": "commissural neuron axon guidance"}


def make(args):
    parents = defaultdict(set)
    aliases = {}
    name_ids = {}
    for block in args.obo.read_text().split("\n[Term]\n")[1:]:
        fields = defaultdict(list)
        for line in block.split("\n\n")[0].splitlines():
            if ": " in line:
                k, v = line.split(": ", 1)
                fields[k].append(v)
        if "true" in fields["is_obsolete"]:
            continue
        ident = fields["id"][0]
        name_ids[fields["name"][0]] = ident
        for alias in fields["alt_id"]:
            aliases[alias] = ident
        parents[ident].update(v.split()[0] for v in fields["is_a"])
        parents[ident].update(v.split()[1] for v in fields["relationship"] if v.startswith("part_of "))

    @lru_cache(maxsize=None)
    def ancestors(ident):
        return {ident}.union(*(ancestors(p) for p in parents[ident]))

    with args.genes.open() as raw:
        coordinates = list(csv.DictReader(raw, delimiter="\t"))
    regional = [r for r in coordinates if r["CHR"] in ("21", "22")]
    by_symbol = {r["GENE"]: r for r in regional if r["GO"] == "coding_genes"}
    target = {name_ids[n]: k for k, n in TERMS.items()}
    hits = defaultdict(set)
    with gzip.open(args.gaf, "rt") as raw:
        for line in raw:
            if line.startswith("!"):
                continue
            db, _, symbol, qualifiers, go, _, _, _, _, _, _, kind, taxon, *_ = line.rstrip("\n").split("\t")
            if db != "UniProtKB" or kind != "protein" or "NOT" in qualifiers.split("|") or taxon.split("|")[0] != "taxon:9606":
                continue
            for match in target.keys() & ancestors(aliases.get(go, go)):
                hits[target[match]].add(symbol)
    args.out.mkdir(parents=True, exist_ok=True)
    fields = list(coordinates[0])

    def write(name, rows):
        with (args.out / name).open("w", newline="") as dst:
            writer = csv.DictWriter(dst, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    write("gene-regional.tsv", regional)
    tests = list(regional)
    groups = []
    for ident, label in target.items():
        members = sorted(hits[label] & by_symbol.keys())
        groups.append({"study_term": label, "go_id": ident, "human_GOA_proteins_by_symbol": len(hits[label]),
                       "matched_coding_genes_chr21_22": len(members), "included_in_regional_test": len(members) >= 2})
        if len(members) >= 2:
            tests.extend(dict(by_symbol[symbol], GO=label) for symbol in members)
    write("gene-tests.tsv", tests)
    report = {"release_date": "2023-03-06", "fit_coding_genes": len(by_symbol),
              "geneset_source": "Human UniProtKB positive GOA GAF annotations; exact official symbols intersecting release coordinates. Ancestors via is_a or part_of. No original MSigDB or DrugBank sets used.",
              "groups": groups}
    (args.out / "STUDY-ANNOTATIONS.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("obo", "gaf", "genes", "out"):
        parser.add_argument("--" + argument, required=True, type=Path)
    make(parser.parse_args())
