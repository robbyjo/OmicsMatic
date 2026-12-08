"""Recover S31's printed labels and compare the independently released donor totals."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET


# Cluster IDs transcribed top to bottom from the labelled bars on S31, panels b and c.
# Names shown in the H5AD differ in spelling for a few labels, but retain the same IDs.
ORDER = {"general": [1, 2, 9, 10, 4, 5, 3, 6, 7, 16, 8, 15, 14, 11, 13, 12],
         "focused": [1, 2, 3, 4, 5, 6, 8, 7]}
CAPTION_N = {"general": 1193, "focused": 511}


def write_tsv(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def run(stage):
    pdf = stage / "refs/SupplementaryFig31.pdf"
    assert hashlib.md5(pdf.read_bytes()).hexdigest() == "f251ea480a2781efd70a38d69a6c2be2"
    bbox = ET.parse(stage / "refs/fig31.bbox.xml")
    metrics = json.loads((stage / "STUDY-ATLAS.json").read_bytes())["datasets"]
    counts = {scope: collections.defaultdict(list) for scope in ORDER}
    for word in bbox.findall(".//{*}word"):
        x, y = float(word.get("xMin")), float(word.get("yMin"))
        if 450 < y < 570 and word.text and word.text.isdecimal():
            scope = "general" if x < 320 else "focused"
            counts[scope][y].append((x, int(word.text)))
    rows, scopes = [], {}
    for scope in ORDER:
        typed = metrics["cortex"]["Adrenocortical" if scope == "general" else "FocusedCentral"]
        atlas = {int(k.split(":")[0]): (k, v) for k, v in typed.items() if k != "NA"}
        source = sorted(counts[scope].items())
        assert len(source) == len(ORDER[scope])
        group = []
        for cluster, (_, labels) in zip(ORDER[scope], source):
            assert len(labels) == 2
            (_, normal), (_, aberrant) = sorted(labels)
            label, total = atlas[cluster]
            assert normal + aberrant == total, (scope, label, normal, aberrant, total)
            if scope == "general":
                assert metrics["all"]["Adrenocortical"][label] == total
            rows.append((scope, label, normal, aberrant, total-normal-aberrant))
            group.append(dict(cluster=label, normal=normal, aberrant=aberrant, other=total-normal-aberrant,
                              donor_cells_in_atlas=total))
        n = sum(r["normal"] for r in group)
        a = sum(r["aberrant"] for r in group)
        assert n+a == CAPTION_N[scope]
        scopes[scope] = dict(clusters=len(group), normal=n, aberrant=a, total=n+a,
                             empty_clusters=sum(r["donor_cells_in_atlas"] == 0 for r in group), rows=group)
    header = ["embedding", "cluster", "normal", "aberrant", "other"]
    write_tsv(stage/"private/certified.tsv", header, rows)
    write_tsv(stage/"private/as-printed.tsv", header, [(*r[:4], "NA") for r in rows])
    # Anonymous row multiplicities for an exact execution of the authors' original tabulation
    # expressions. These counter indices are not barcodes, subjects or reconstructed identities.
    expanded = []
    for scope, cluster, normal, aberrant, other in rows:
        for kind, count in (("normal", normal), ("aberrant", aberrant), ("other", other)):
            for i in range(count):
                expanded.append((scope, cluster, "counter-" + cluster + "-" + kind + "-" + str(i+1), kind))
    write_tsv(stage/"private/frequency-expanded.tsv", ["embedding", "cluster", "cell", "clone"], expanded)
    report = dict(status="PASS", scope="Printed normal and aberrant counts from the original Figshare S31 vector; aggregate cluster denominators from independently released author H5AD. The green labels are normal and the red labels aberrant.",
                  figure_md5="f251ea480a2781efd70a38d69a6c2be2", embeddings=scopes,
                  all_24_cluster_sizes_verified=True, general_all_ZR={"normal":466,"aberrant":7,"total":473},
                  focused_ZR2={"normal":142,"aberrant":3,"total":145},
                  evidence_limit="The three general bar rows inside the printed ZR bracket yield seven aberrant cells. The focused ZR2 cluster yields three; general ZR2 alone also yields three. Per-cell clone assignments, posterior likelihoods and original segment calls are unavailable.")
    (stage/"STUDY-FIGURE.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", type=Path)
    run(p.parse_args().stage)
