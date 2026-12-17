# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent small-graph oracle and separate P044 published-ratio check."""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from openpyxl import load_workbook

NAME = "41586_2024_8307_MOESM7_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11711094.1/" + NAME
DIGEST = "17305b2bc55311b2d6ad8ffcbf9002cc93673010f83775876488d2332c4b67c3"


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(args, folder):
    def run(name, op, source, *rest):
        dest = folder / name
        subprocess.run([args.java, "-jar", args.jar, "protein-inference", op, "--input", source,
                        *rest, "--out", dest, "--no-config", "--no-log"], check=True, timeout=90)
        return dest

    evidence = folder / "evidence.tsv"
    design = folder / "design.tsv"
    confidence = folder / "q.tsv"
    design.write_text("sample\tvolume_factor\ns\t2.5\n")
    parts = ["sample\tpeptide\tproteins\tprecursor\tprecursor_q\tfragment\tarea\n"]
    qs = ["sample\tprotein_group\tq\n"]
    expected = {"unique": {}, "razor": {}}
    all_groups = {}
    controls = 0
    # All 7^3 nonempty assignments of three peptides to three candidate proteins.
    # Use an exhaustive rescan after each selection, independent of the Java priority set.
    for index, masks in enumerate(product(range(1, 8), repeat=3)):
        prefix = "g%03d_" % index
        links = defaultdict(set)
        for i, mask in enumerate(masks):
            names = [prefix + str(j) for j in range(3) if mask & (1 << j)]
            for n in names:
                links[n].add(i)
            base = f"s\t{prefix}p{i}\t{';'.join(names)}\t{prefix}c{i}"
            parts += [base + f"\t0.01\tf1\t{i+1}.2\n", base + "\t0.01\tf2\t0.8\n",
                      base + "x\t0.0101\tf1\t9000\n"]
        merged = defaultdict(list)
        for n, peptides in links.items():
            merged[frozenset(peptides)].append(n)
        candidates = {";".join(sorted(v)): k for k, v in merged.items()}
        remaining = set(range(3))
        keep = {}
        while remaining:
            winner = min(candidates, key=lambda k: (-len(remaining & candidates[k]), k))
            support = candidates[winner]
            keep[winner] = support
            remaining -= support
        for name in candidates:
            all_groups[name] = "SELECTED" if name in keep else "COVERED"
        for name in keep:
            qs.append(f"s\t{name}\t0.01\n")
            for policy in expected:
                expected[policy][name] = None
        for i in range(3):
            owners = [k for k in keep if i in keep[k]]
            for policy in expected:
                active = owners
                if policy == "razor":
                    maximum = max(len(keep[k]) for k in owners)
                    active = [k for k in owners if len(keep[k]) == maximum]
                if len(active) == 1:
                    name = active[0]
                    expected[policy][name] = (expected[policy][name] or 0) + (i+2)*Decimal("2.5")
        controls += 1
    evidence.write_text("".join(parts))
    confidence.write_text("".join(qs))
    groups = run("cover", "group", evidence)
    observed = rows(groups / "groups.tsv")
    assert len(observed) == len(all_groups)
    assert {r["protein_group"]: r["status"] for r in observed} == all_groups
    assert len(rows(groups / "required-q.tsv")) == len(qs)-1
    for policy in expected:
        dest = run(policy, "quantify", evidence, "--design", design, "--protein-q", confidence, "--shared", policy)
        records = rows(dest / "protein-groups.tsv")
        assert len(records) == len(expected[policy])
        matrix = {r["Protein IDs"]: None if r["s"] == "NA" else Decimal(r["s"]) for r in records}
        assert matrix == expected[policy]

    local = args.source / NAME
    if local.is_file():
        data = local.read_bytes()
    else:
        with urlopen(URL, timeout=90) as stream:
            data = stream.read(20000000)
    if len(data) != 19237713 or sha256(data).hexdigest() != DIGEST:
        raise ValueError("Check the version and integrity of P044 source data for Figure 3")
    workbook = load_workbook(BytesIO(data), data_only=True, read_only=True)
    try:
        # The pinned workbook has formatting far beyond its 550 paired tissue ratios.
        block = list(workbook["Fig.3d"].iter_rows(min_row=1, max_row=551, min_col=16, max_col=18, values_only=True))
        assert block[0][::2] == ("FC", "logFC") and len(block) == 551
        source = folder / "ratios.tsv"
        source.write_text("row_id\tfold_change\treported_log2\n" +
                          "".join(f"r{i}\t{fc}\t{log}\n" for i,(fc,_,log) in enumerate(block[1:], 2)))
    finally:
        workbook.close()
    results = rows(run("ratios", "ratios", source) / "ratios.tsv")
    assert [r["row_id"] for r in results] == ["r"+str(i) for i in range(2,552)]
    error = max(abs(float(r["calculated_log2"])-block[i][2]) for i,r in enumerate(results, 1))
    assert error < 1e-12
    return dict(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(), graphs=controls,
                candidate_groups=len(all_groups), selected_groups=len(qs)-1, matrix_cells=2*(len(qs)-1),
                published_tissue_ratios=len(results), max_log2_error=error, source=URL, sha256=DIGEST,
                scope="Synthetic graph and area checks. P044 Figure 3d tests log conversion only.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so verification assertions are active")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "source", "out"):
        parser.add_argument("--"+arg, required=True, type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        report = check(args, Path(tmp))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
