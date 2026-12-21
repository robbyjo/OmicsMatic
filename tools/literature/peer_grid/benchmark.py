# SPDX-License-Identifier: GPL-3.0-or-later
"""Measured GEUVADIS control using the existing APEX P212 cis panel in one cohort."""
import csv
import gzip
import hashlib
import math
from pathlib import Path
import subprocess
import tempfile

STEM = "GEUVADIS.445_samples."
PFILE = STEM + "GRCh38.20170504.maf01.filtered.nodup.chr18"
PINS = {
    "P212-leads.txt": "73f36ca2f028b7baec78f21c7a09387ba16983aab835a71037e028a8d0a217a4",
    STEM + "covariates.txt": "9272de9fff68985b34f78fbdb5c4e393ae776949f70d2463b04d8c4bd94a27cf",
    STEM + "expression.bed.gz": "2e05f173907e4ba1e9fa4d5c5ad5389d2852f5aaf0eda72dc5c9d6865a80f562",
    PFILE + ".pgen": "71b72570eb7326ae97084a7b2576cf759e269800001636c5dc51318943465173",
    PFILE + ".psam": "e8e757f42399bd7ee7065f365a4b3e7c5134170b71219ad5280331efb3bc14a4",
    PFILE + ".pvar": "98ce39cf8cb71f7d2080d1577315780aaf0d2d4748c9e6a8ccfd9cb642d89ba8",
}
WINDOW = 1_000_000
BINS = 64
FIXED = [f"PC{i}" for i in range(1, 6)] + ["sex"]
INFERRED = [f"InferredCov{i}" for i in range(1, 21)]
CALLS = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2, "./.": None, ".": None}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def alignment(reference, observed):
    require(len(observed) == len(set(observed)) == 445 and set(observed) == set(reference),
            "Require the same 445 unique donors in each input")
    index = {key: i for i, key in enumerate(observed)}
    return [index[key] for key in reference]


def select(refs):
    """Reproduce apex/geuvadis_inputs.py selection, retaining expression ID versions."""
    with gzip.open(refs / (STEM + "expression.bed.gz"), "rt") as stream:
        reader = csv.reader(stream, delimiter="\t")
        samples = next(reader)[4:]
        expr = {}
        for row in reader:
            if row[0] == "chr18":
                gene = row[3].split(".")[0]
                require(gene not in expr and len(row) == 449, "Invalid chromosome 18 gene row")
                expr[gene] = row
    with (refs / "P212-leads.txt").open(encoding="utf-8") as stream:
        targets = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Chr"] == "18" and row["Gene"] in expr:
                targets.setdefault(row["Gene"], []).append(row)
    genes = sorted(targets, key=lambda g: (-len(targets[g]), g))[:8]
    require(len(genes) == 8, "P212 panel selection changed")
    genes.sort(key=lambda g: (int(expr[g][1]), g))
    variants = []
    with (refs / (PFILE + ".pvar")).open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, vid, ref, alt, _, status, info = line.rstrip().split("\t")
            if chrom != "chr18" or status != "PASS" or not set(ref + alt) <= set("ACGT"):
                continue
            fields = dict(s.split("=", 1) for s in info.split(";") if "=" in s)
            if .05 <= float(fields["AF"]) <= .95:
                variants.append((int(pos), vid, ref, alt))

    selected = set()
    for gene in genes:
        tss = int(expr[gene][2])
        left = tss - WINDOW
        published = {(int(r["Position"]), *sorted([r["EA"], r["NEA"]])) for r in targets[gene]}
        best = {}
        for v in variants:
            if abs(v[0] - tss) > WINDOW:
                continue
            if (v[0], *sorted(v[2:])) in published:
                selected.add(v)
            j = min(BINS-1, (v[0]-left)*BINS//(2*WINDOW))
            key = (abs(v[0] - (left + (j+.5)*2*WINDOW/BINS)), v)
            if j not in best or key < best[j]:
                best[j] = key
        selected.update(v for _, v in best.values())
    ordered = sorted(selected)
    require(len(ordered) == len({v[1] for v in ordered}) == 468, "Unexpected P212 variant panel")
    # A variant selected for one gene also contributes to any other eligible window.
    pairs = [(expr[g][3], v[1]) for g in genes for v in ordered if abs(v[0]-int(expr[g][2])) <= WINDOW]
    require(len(pairs) == len(set(pairs)) == 797, "Unexpected P212 cis pairs")
    return samples, [expr[g] for g in genes], ordered, pairs


def alt_dosages(refs, work, plink, variants, samples):
    """Count GT alternate copies. Impute missing calls by the within-variant mean only."""
    ids = work / "selected.txt"
    ids.write_bytes("".join(v[1] + "\n" for v in variants).encode())
    prefix = work / "panel"
    subprocess.run([plink, "--threads", "2", "--memory", "768", "--pfile", refs / PFILE,
                    "--extract", ids, "--export", "vcf", "id-paste=iid", "--out", prefix],
                   cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    expected = {v[1]: v for v in variants}
    doses = {}
    missing = 0
    with prefix.with_suffix(".vcf").open() as stream:
        header = next(line for line in stream if line.startswith("#CHROM"))
        order = alignment(samples, header.rstrip().split("\t")[9:])
        for line in stream:
            row = line.rstrip().split("\t")
            chrom, pos, vid, ref, alt = row[:5]
            require(len(row) == 454 and chrom in {"chr18", "18"} and vid not in doses
                    and expected.get(vid) == (int(pos), vid, ref, alt) and row[8] == "GT",
                    "Check exported markers, alleles and GT format")
            calls = [CALLS[row[9+i].replace("|", "/")] for i in order]
            observed = [g for g in calls if g is not None]
            require(len(set(observed)) > 1, "Monomorphic or unobserved panel variant")
            missing += len(calls) - len(observed)
            mean = sum(observed) / len(observed)
            doses[vid] = [mean if g is None else g for g in calls]
    require(doses.keys() == expected.keys(), "Incomplete GT export")
    return doses, missing


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def prepare(refs: Path, folder: Path, plink: Path):
    refs, folder, plink = refs.resolve(), folder.resolve(), plink.resolve()
    for name, expected in PINS.items():
        require(sha(refs / name) == expected, f"Check pinned GEUVADIS or P212 input {name}")
    folder.mkdir(parents=True, exist_ok=True)
    require(not any(folder.iterdir()), "Use an empty benchmark folder")
    samples, genes, variants, pairs = select(refs)
    with (refs / (PFILE + ".psam")).open() as stream:
        psam = list(csv.DictReader(stream, delimiter="\t"))
    gen_order = alignment(samples, [r["#IID"] for r in psam])
    with (refs / (STEM + "covariates.txt")).open() as stream:
        cov_order = alignment(samples, stream.readline().split())
        rows = [line.split() for line in stream]
    cov = {r[0]: r[1:] for r in rows}
    require(len(rows) == 26 and set(cov) == set(FIXED + INFERRED), "Unexpected supplied covariates")
    require(all(len(row) == 445 and all(math.isfinite(float(x)) for x in row)
                for row in list(cov.values()) + [r[4:] for r in genes]), "Check expression or covariate values")
    require(all(cov["sex"][j] == psam[i]["SEX"] for i, j in zip(gen_order, cov_order)),
            "Inconsistent sex annotation")
    labels = [f"S{i:03}" for i in range(1, 446)]
    with tempfile.TemporaryDirectory(dir=folder, prefix="controls-") as tmp:
        doses, missing = alt_dosages(refs, Path(tmp), plink, variants, samples)
    write(folder/"expression.tsv", ["feature_id", *labels], [r[3:] for r in genes])
    write(folder/"genotypes.tsv", ["variant_id", *labels], ([v[1], *doses[v[1]]] for v in variants))
    write(folder/"pairs.tsv", ["gene_id", "variant_id"], pairs)
    for filename, columns, headers in (("covariates.tsv", FIXED, FIXED),
                                       ("factors.tsv", INFERRED, [f"PEER{i}" for i in range(1, 21)])):
        write(folder/filename, ["sample_id", *headers],
              ([label, *(cov[col][j] for col in columns)] for label, j in zip(labels, cov_order)))
    return dict(samples=len(labels), genes=len(genes), variants=len(variants), pairs=len(pairs),
                grid=[0, 5, 10, 15, 20], fixed=FIXED, supplied_factors=INFERRED,
                gene_ids=[r[3] for r in genes], window_bp=WINDOW,
                scope="One GEUVADIS cohort on the APEX P212 panel. PEER columns are supplied "
                      "InferredCov values of unverified provenance. This is a sensitivity benchmark.",
                dosage="ALT copies from diploid GT. Missing calls use the pooled within-variant mean.",
                mean_imputed=missing, input_sha256=dict(PINS), plink_sha256=sha(plink),
                tables_sha256={f.name: sha(f) for f in sorted(folder.glob("*.tsv"))})
