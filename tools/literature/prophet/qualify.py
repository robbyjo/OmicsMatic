"""Compare direct Philosopher output with OmicsMatic on restored PXD083610 control search results."""
import argparse
import csv
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET


def name(node):
    return node.tag.rsplit("}", 1)[-1]


def canonical(node):
    """Keep all scientific element attributes, including modification positions and probabilities."""
    return name(node), tuple(sorted(node.attrib.items())), tuple(sorted(canonical(c) for c in node))


def identities(xml, kind):
    records = Counter()
    counts = Counter()
    for _, node in ET.iterparse(xml, events=("end",)):
        tag = name(node)
        if tag == "peptideprophet_result":
            counts["probabilities"] += 1
        if tag == "protein":
            counts["proteins"] += 1
        if tag != kind:
            continue
        if kind == "spectrum_query":
            key = (node.attrib["spectrum"], node.attrib["assumed_charge"])
        else:
            key = tuple(sorted((c.attrib["protein_name"], c.attrib["probability"])
                               for c in node if name(c) == "protein"))
        signature = hashlib.sha256(repr(canonical(node)).encode()).hexdigest()
        records[key, signature] += 1
        counts["records"] += 1
        node.clear()
    return records, dict(counts)


def xml_comparison(reference, packaged, kind):
    a, counts = identities(reference, kind)
    b, other = identities(packaged, kind)
    return dict(direct=counts, packaged=other, direct_only=sum((a-b).values()),
                packaged_only=sum((b-a).values()))


def table(path):
    with path.open(newline="") as src:
        rows = csv.DictReader(src, delimiter="\t")
        fields = rows.fieldnames
        data = list(rows)
    assert fields and len(set(fields)) == len(fields) and data
    assert all(None not in r and None not in r.values() for r in data)
    return fields, data


KEYS = {"psm": ["Spectrum", "Peptide", "Charge"], "peptide": ["Peptide"],
        "ion": ["Peptide Sequence", "Modified Sequence", "Charge"],
        "protein": ["Protein"]}


def report_comparison(reference, packaged, kind):
    fields, a = table(reference)
    other, b = table(packaged)
    assert fields == other
    def index(rows):
        groups = defaultdict(list)
        for row in rows:
            groups[tuple(row[f] for f in KEYS[kind])].append(row)
        return groups
    left, right = index(a), index(b)
    differences = Counter()
    common_differences = Counter()
    candidate_set_differences = 0
    def candidate_sets(rows):
        return Counter(tuple(sorted({row["Protein"], *(p.strip() for p in row.get("Mapped Proteins","").split(",") if p.strip())}))
                       for row in rows)
    exact_rows = 0
    for key in left.keys() | right.keys():
        x, y = left.get(key, []), right.get(key, [])
        # Keep duplicate rows and compare per-column multisets within each identifier.
        exact_rows += sum((Counter(tuple(row.values()) for row in x) &
                           Counter(tuple(row.values()) for row in y)).values())
        if kind != "protein" and candidate_sets(x) != candidate_sets(y):
            candidate_set_differences += 1
        for field in fields:
            c, d = Counter(r[field] for r in x), Counter(r[field] for r in y)
            if c != d:
                differences[field] += 1
                if x and y:
                    common_differences[field] += 1
    return dict(direct_rows=len(a), packaged_rows=len(b), exact_rows=exact_rows,
                direct_only_keys=len(left.keys()-right.keys()), packaged_only_keys=len(right.keys()-left.keys()),
                differing_keys_by_column=dict(differences), differing_shared_keys_by_column=dict(common_differences), differing_candidate_protein_sets=(None if kind=="protein" else candidate_set_differences))


def compare(root, joint, run):
    direct, packed = root/"direct", root/run/"results"
    models = {}
    for xml in sorted((direct/"validated").glob("*.pep.xml")):
        models[xml.name] = xml_comparison(xml, packed/"peptides"/xml.name, "spectrum_query")
    assert len(models) == (2 if joint else 1)
    if joint:
        models["proteins.prot.xml"] = xml_comparison(direct/"proteins.prot.xml", packed/"proteins.prot.xml", "protein_group")
    reports = {}
    for kind in KEYS:
        if kind == "protein" and not joint:
            continue
        reports[kind] = report_comparison(direct/(kind+".tsv"), packed/(kind+".tsv"), kind)
    return dict(models=models, reports=reports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--packaged-name", default="packaged")
    args = parser.parse_args()
    direct_repeat = {kind: report_comparison(args.root/"mini/direct"/(kind+".tsv"),
                                             args.root/"mini/repeat"/(kind+".tsv"), kind)
                     for kind in ("psm","peptide","ion")}
    full_repeat = {kind: report_comparison(args.root/"direct"/(kind+".tsv"),
                                           args.root/"direct-repeat"/(kind+".tsv"),kind) for kind in KEYS}
    print(json.dumps(dict(full_upstream_filter_repeat=full_repeat, separate_protein=compare(args.root, True, args.packaged_name),
                          upstream_filter_repeat=direct_repeat,
                          combined_peptide=compare(args.root/"mini", False, args.packaged_name)), indent=2))
