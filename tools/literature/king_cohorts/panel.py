# SPDX-License-Identifier: GPL-3.0-or-later
"""Controlled two-cohort overlap on public chromosome 1 calls. Keep derived rows private."""
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np


DOCS = Path(__file__).resolve().parents[3] / "docs/literature"
PREFIX = "1000G.EUR.QC.1"
MAGIC = b"\x6c\x1b\x01"
BIN_BP = 4000
N_DISTINCT = 24


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _inputs(data):
    ld = json.loads((DOCS / "cellect/ORIGINAL-REFERENCES.json").read_bytes())
    expression = json.loads((DOCS / "allelicseries/ADAPTER-REFERENCES.json").read_bytes())
    files = {Path(r["path"]).name: r for r in ld["files"] if Path(r["path"]).stem == PREFIX}
    files.update({r["name"]: r for r in expression["files"] if r["name"] == "expression.gz"})
    if set(files) != {PREFIX + ext for ext in (".bed", ".bim", ".fam")} | {"expression.gz"}:
        raise ValueError("Missing chromosome 1 or GEUVADIS reference pins")
    for name, pin in files.items():
        if (data / name).stat().st_size != pin["bytes"] or sha(data / name) != pin["sha256"]:
            raise ValueError("Size or SHA-256 differs for " + name)
    return {name: pin["sha256"] for name, pin in files.items()}


def _intersection(data):
    with gzip.open(data / "expression.gz", "rt", encoding="utf-8") as stream:
        header = next(stream).split()
    if header[:4] != ["TargetID", "Gene_Symbol", "Chr", "Coord"]:
        raise ValueError("Unexpected GEUVADIS expression header")
    columns = set(header[4:])
    fam = (data / (PREFIX + ".fam")).read_text(encoding="utf-8").splitlines()
    ids = [line.split()[1] for line in fam]
    matches = np.array([i for i, iid in enumerate(ids) if iid in columns])
    if not (len(ids) == len(set(ids)) == 489 and len(columns) == len(header) - 4 == 462
            and len(matches) == 344):
        raise ValueError("Unexpected reference roster or expression overlap")
    return len(fam), len(columns), matches


def _decode(panel, indices):
    shifts = (2 * (indices % 4)).astype(np.uint8)
    return (panel[:, indices // 4] >> shifts) & 3


def _select(data, panel, matches, subset):
    # Use distinct people for all QC. The four copies never affect variant selection.
    good = np.empty(len(panel), dtype=bool)
    for start in range(0, len(panel), 8192):
        block = slice(start, start + 8192)
        codes = _decode(panel[block], matches)
        called = (codes != 1).sum(axis=1)
        a1 = 2 * (codes == 0).sum(axis=1) + (codes == 2).sum(axis=1)
        sample = codes[:, subset]
        copies = 2 * (sample == 0).sum(axis=1) + (sample == 2).sum(axis=1)
        good[block] = ((called * 100 >= 99 * len(matches)) &
                       (10 * np.minimum(a1, 2 * called - a1) >= called) &
                       (sample != 1).all(axis=1) & (copies > 0) & (copies < 2 * N_DISTINCT))

    winners = {}
    n_rows = 0
    with (data / (PREFIX + ".bim")).open(encoding="utf-8") as stream:
        for i, line in enumerate(stream):
            n_rows += 1
            if not good[i]:
                continue
            chrom, name, cm, bp, a, b = line.split()
            if (chrom != "1" or not name.startswith("rs") or not name[2:].isdigit()
                    or a not in {"A","C","G","T"} or b not in {"A","C","G","T"} or a == b):
                continue
            position = int(bp)
            group = (position - 1) // BIN_BP
            distance = abs(2 * position - (2 * group + 1) * BIN_BP - 1)
            candidate = (distance, i, name, line)
            if group not in winners or candidate < winners[group]:
                winners[group] = candidate
    if n_rows != len(panel):
        raise ValueError("BED and BIM marker counts differ")
    chosen = [winners[key] for key in sorted(winners)]
    indices = np.array([row[1] for row in chosen])
    if (len(chosen) < 40000 or len({row[2] for row in chosen}) != len(chosen)
            or not np.all(np.diff(indices) > 0)):
        raise ValueError("Check chromosome 1 density, marker identities and ordering")
    return indices, "".join(row[3] for row in chosen).encode("utf-8")


def _cohorts(calls):
    # Four deliberate copies. Their two pseudonyms share neither FID nor IID.
    group_b = [13, 16, 17, 6, 18, 19, 20, 21, 2, 22, 0, 23]
    order = []
    for person in range(16):
        order.append(("A", person))
        if person < len(group_b):
            order.append(("B", group_b[person]))
    fam, roster, truth = [], ["FID\tIID\tGROUP\n"], ["FID1\tID1\tFID2\tID2\tDECISION\n"]
    labels = {}
    for i, (group, person) in enumerate(order, 1):
        pair = f"F{i:03d}\tI{i:03d}"
        labels[group, person] = (i, pair)
        fam.append(f"{pair}\t0\t0\t0\t-9\n")
        roster.append(f"{pair}\t{group}\n")
    before = after = 0
    for person in sorted(set(range(16)) & set(group_b)):
        ai, a = labels["A", person]
        bi, b = labels["B", person]
        before += bi < ai
        after += bi > ai
        truth.append(f"{a}\t{b}\tsame-person\n")
    if (before, after) != (2, 2) or len({p for _, p in order}) != N_DISTINCT:
        raise ValueError("Incorrect count or ordering of deliberate overlaps")
    expanded = calls[:, [p for _, p in order]]
    packed = np.zeros((len(calls), len(order) // 4), dtype=np.uint8)
    for offset in range(4):
        packed |= expanded[:, offset::4] << (2 * offset)
    if not np.array_equal(_decode(packed, np.arange(len(order))), expanded):
        raise ValueError("Repacking changed genotype calls")
    return {"cohort.bed": MAGIC + packed.tobytes(), "cohort.fam": "".join(fam).encode("ascii"),
            "roster.tsv": "".join(roster).encode("ascii"), "truth.tsv": "".join(truth).encode("ascii")}


def build(data: Path, dest: Path) -> dict:
    """Select 24 distinct people in FAM order and generate 28 pseudonymous cohort records."""
    pins = _inputs(data)
    n, expression_columns, matches = _intersection(data)
    # Choose one midpoint per equal-sized interval of the intersection, before reading calls.
    subset = (2 * np.arange(N_DISTINCT) + 1) * len(matches) // (2 * N_DISTINCT)
    raw = np.fromfile(data / (PREFIX + ".bed"), dtype=np.uint8)
    if raw[:3].tobytes() != MAGIC:
        raise ValueError("Expected a variant-major BED file")
    panel = raw[3:].reshape(-1, (n + 3) // 4)
    selected, bim = _select(data, panel, matches, subset)
    calls = _decode(panel[selected], matches[subset])
    if len({col.tobytes() for col in calls.T}) != N_DISTINCT or np.any(calls == 1):
        raise ValueError("Expected 24 distinct, completely called genotype vectors")
    files = _cohorts(calls)
    files["cohort.bim"] = bim
    dest.mkdir(parents=True, exist_ok=True)
    if any((dest / name).exists() for name in files):
        raise FileExistsError("Choose a new panel destination")
    for name, payload in files.items():
        with (dest / name).open("xb") as out:
            out.write(payload)
    return dict(sha256=pins, chromosome=1, source_variants=len(panel), source_samples=n,
                expression_columns=expression_columns, intersection=len(matches), interval_bp=BIN_BP,
                selected_variants=len(selected), variants=len(selected), missing_calls=0,
                distinct_samples=N_DISTINCT, samples=28, group_a=16, group_b=12, overlaps=4,
                b_before_a=2, b_after_a=2, cross_cohort_pairs=16 * 12,
                outputs={name: sha(dest / name) for name in sorted(files)})
