# SPDX-License-Identifier: GPL-3.0-or-later
"""Build a public chromosome 1 benchmark independent of the paper's original PCs."""
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DOCS = ROOT / "docs/literature"
PREFIX = "1000G.EUR.QC.1"
BIN = 80000


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inputs(folder):
    cellect = json.loads((DOCS / "cellect/ORIGINAL-REFERENCES.json").read_bytes())
    geuvadis = json.loads((DOCS / "allelicseries/ADAPTER-REFERENCES.json").read_bytes())
    records = [r for r in cellect["files"] if Path(r["path"]).stem == PREFIX]
    records += [r for r in geuvadis["files"] if r["name"] == "expression.gz"]
    if len(records) != 4:
        raise ValueError("Expected the chromosome 1 BED trio and GEUVADIS archive")
    pins = {}
    for entry in records:
        name = entry.get("name") or Path(entry["path"]).name
        file = folder / name
        if file.stat().st_size != entry["bytes"] or sha(file) != entry["sha256"]:
            raise ValueError("Size or SHA-256 differs for " + name)
        pins[name] = entry["sha256"]
    return pins


def prepare(folder, dest):
    pins = inputs(folder)
    with gzip.open(folder / "expression.gz", "rt", encoding="utf-8") as data:
        labels = next(data).split()
    assert labels[:4] == ["TargetID", "Gene_Symbol", "Chr", "Coord"]
    expression = set(labels[4:])
    families = (folder / (PREFIX + ".fam")).read_text().splitlines()
    pairs = [line.split()[:2] for line in families]
    assert len(set(iid for fid, iid in pairs)) == len(pairs) == 489 and len(expression) == len(labels)-4 == 462
    fit = np.array([iid in expression for fid, iid in pairs])
    assert fit.sum() == 344
    n = len(pairs)
    packed = np.fromfile(folder / (PREFIX + ".bed"), dtype=np.uint8)
    assert bytes(packed[:3]) == b"\x6c\x1b\x01"
    panel = packed[3:].reshape(-1, (n+3)//4)
    counts = np.empty(len(panel), dtype=np.int32)
    alleles = np.empty_like(counts)
    # Restrict selection and frequency estimation to fit donors. Never inspect targets here.
    idx = np.flatnonzero(fit)
    shifts = (2*(idx % 4)).astype(np.uint8)
    for start in range(0, len(panel), 8192):
        part = slice(start, start+8192)
        codes = (panel[part, :][:, idx//4] >> shifts) & 3
        counts[part] = (codes != 1).sum(axis=1)
        alleles[part] = 2*(codes == 0).sum(axis=1)+(codes == 2).sum(axis=1)
    good = (counts*100 >= 99*len(idx)) & (10*np.minimum(alleles,2*counts-alleles) >= counts)
    winners = {}
    with (folder / (PREFIX + ".bim")).open() as markers:
        for i, line in enumerate(markers):
            if not good[i]:
                continue
            chrom, name, cm, bp, a, b = line.split()
            assert chrom == "1"
            if not name.startswith("rs") or not name[2:].isdigit() or a+b not in {
                    "AC","CA","AG","GA","TC","CT","TG","GT"}:
                continue
            position = int(bp)
            group = (position-1)//BIN
            distance = abs(2*position-(2*group+1)*BIN-1)
            candidate = (distance,i,line,name)
            if group not in winners or candidate < winners[group]:
                winners[group] = candidate
    assert i+1 == len(panel)
    selected = sorted(winners.values(), key=lambda x:x[1])
    ordinals = [w[1] for w in selected]
    assert 1000 < len(selected) < 3200 and len({w[3] for w in selected}) == len(selected)
    dest.mkdir()
    (dest / "panel.bed").write_bytes(b"\x6c\x1b\x01"+panel[ordinals].tobytes())
    (dest / "panel.bim").write_bytes("".join(w[2] for w in selected).encode())
    (dest / "panel.fam").write_bytes(("\n".join(families)+"\n").encode())
    (dest / "variants.txt").write_bytes("".join(w[3]+"\n" for w in selected).encode())
    samples = ["fid\tiid\tfit\tfrequency_reference\n"]
    targets = ["fid\tiid\n"]
    for (fid,iid), use in zip(pairs,fit):
        role = "yes" if use else "no"
        samples.append(f"{fid}\t{iid}\t{role}\t{role}\n")
        if not use:
            targets.append(f"{fid}\t{iid}\n")
    (dest / "samples.tsv").write_bytes("".join(samples).encode())
    (dest / "targets.tsv").write_bytes("".join(targets).encode())
    return dict(sha256=pins, chromosome=1, expression_columns=len(expression),
                source_variants=len(panel), source_samples=n, selected_variants=len(selected),
                fitted=int(fit.sum()), targets=int((~fit).sum()), interval_bp=BIN,
                missing_in_fit=int((len(idx)-counts[ordinals]).sum()),
                outputs={p.name:sha(p) for p in sorted(dest.iterdir())})
