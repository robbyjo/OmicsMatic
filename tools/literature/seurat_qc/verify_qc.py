# SPDX-License-Identifier: GPL-3.0-or-later
"""Cross-check the R053 settings against original R functions and every GEO count."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import tarfile
import urllib.request
from collections import Counter
from pathlib import Path

SOURCES = {
    "GSE260657_RAW.tar": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE260nnn/GSE260657/suppl/GSE260657_RAW.tar",
        "a3ed99119d70c0286086857804342dd0b544f929dc1bc9341e7579d46e44a40e"),
    "seurat.R": (
        "https://raw.githubusercontent.com/satijalab/seurat/v5.1.0/R/utilities.R",
        "9449b050185bbdda587f133d43f2564313c6da1046a32cf766e6064f94673b29"),
    "object.R": (
        "https://raw.githubusercontent.com/satijalab/seurat-object/v5.0.2/R/assay5.R",
        "dd2cc5df3e84d96852923aac868c96146d6beacccd2919e2b6b1b208c702f934"),
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def prepare(src, geo, download):
    src.mkdir(exist_ok=True, parents=True)
    for name, (url, digest) in SOURCES.items():
        if not (src/name).is_file() and download:
            with urllib.request.urlopen(url, timeout=120) as stream, (src/name).open("xb") as out:
                shutil.copyfileobj(stream, out)
        if not (src/name).is_file() or sha(src/name) != digest:
            raise ValueError(f"Missing or modified {name}. Restore the pinned file or use --download with a fresh directory")
    geo.mkdir()
    with tarfile.open(src/"GSE260657_RAW.tar", "r:") as t:
        for i in range(1, 16):
            name = f"GSM{8121893+i}_athero_human_{i}.txt.gz"
            if not t.getmember(name).isfile():
                raise ValueError(name)
            with t.extractfile(name) as original, (geo/name).open("xb") as out:
                shutil.copyfileobj(original, out)


def qc_java(java, jar, geo, dest):
    dest.mkdir(parents=True)
    sources = sorted(geo.glob("GSM*_athero_human_*.txt.gz"))
    if len(sources) != 15:
        raise ValueError("Expect the 15 original compressed sample count files")
    samples = dest/"samples.tsv"
    lines = ["dataset\tfile"] + [p.name.split("_")[0]+"\t"+str(p.resolve()) for p in sources]
    samples.write_bytes(("\n".join(lines)+"\n").encode())
    for policy in ("include", "exclude"):
        subprocess.run([java,"-Xmx900m","-jar",jar,"seurat-groups","qc","--samples",samples,
                        "--profile","r053","--spike-ins",policy,"--out",dest/policy,
                        "--no-config","--no-log"], check=True, timeout=600)


def records(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify_matrix(source, folder, decisions, exclude):
    # Independently reconstruct every expected coordinate from the original R-format file.
    # Byte comparisons include all zero positions implicitly via dimensions, nnz and row indices.
    selected = [r["keep"] == "true" for r in decisions]
    names = [r["cell"] for r in decisions]
    expected_cells = [c for c, keep in zip(names, selected, strict=True) if keep]
    if (folder/"cells.tsv").read_text().splitlines() != expected_cells:
        raise ValueError(f"Reordered or missing cells in {folder}")
    columns = [bytearray() for _ in expected_cells]
    ids = []
    index = []
    for keep in selected:
        index.append((index[-1] if index else 0) + int(keep))
    strings = [b" " + str(c).encode() + b" " for c in index]
    nnz = 0
    with gzip.open(source, "rb") as inp:
        if [x.strip(b'"').decode() for x in inp.readline().rstrip().split(b"\t")] != names:
            raise ValueError(f"Sample order mismatch in {source}")
        for line in inp:
            gene, *fields = line.rstrip().split(b"\t")
            gene = gene.strip(b'"')
            if len(fields) != len(names):
                raise ValueError("Ragged GEO count row")
            if exclude and gene.startswith(b"ERCC-"):
                continue
            ids.append(gene + b"\t" + gene + b"\n")
            row = str(len(ids)).encode()
            for j, field in enumerate(fields):
                if field != b"0" and selected[j]:
                    columns[index[j]-1].extend(row + strings[j] + field + b"\n")
                    nnz += 1
    if (folder/"genes.tsv").read_bytes() != b"".join(ids):
        raise ValueError(f"Feature order mismatch in {folder}")
    with (folder/"matrix.mtx").open("rb") as matrix:
        if matrix.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Invalid matrix type")
        line = matrix.readline()
        while line.startswith(b"%"):
            line = matrix.readline()
        if list(map(int, line.split())) != [len(ids), len(columns), nnz]:
            raise ValueError("Dimension mismatch")
        for cell, data in zip(expected_cells, columns, strict=True):
            if matrix.read(len(data)) != data:
                raise ValueError(f"Counts differ for {folder.name} {cell}")
        if matrix.read(1):
            raise ValueError("Unexpected trailing matrix data")
    return nnz


def audit(geo, expected, dest):
    reference = records(expected)
    report = {}
    for policy in ("include", "exclude"):
        folder = dest/policy
        controls = [r for r in reference if r["policy"] == policy]
        cells = records(folder/"cell-qc.tsv")
        samples = records(folder/"sample-qc.tsv")
        worst = 0
        for a, b in zip(controls, cells, strict=True):
            for key in ("dataset", "cell", "nCount_RNA", "nFeature_RNA", "keep"):
                if a[key] != (b[key].upper() if key == "keep" else b[key]):
                    raise ValueError(f"Disagreement on {key} at {a['dataset']} {a['cell']}")
            x, y = float(a["percent.mt"]), float(b["percent.mt"])
            if not math.isclose(x, y, abs_tol=1e-12, rel_tol=0):
                raise ValueError("Mitochondrial percentage mismatch")
            worst = max(worst, abs(x-y))
        total = 0
        if len(samples) != 15 or len(cells) != 7690:
            raise ValueError("Unexpected cohort size")
        for path, summary in zip(sorted(geo.glob("*.txt.gz")), samples, strict=True):
            sid = path.name.split("_")[0]
            group = [r for r in cells if r["dataset"] == sid]
            if (sid != summary["dataset"] or int(summary["cells"]) != len(group)
                    or int(summary["retained"]) != sum(r["keep"] == "true" for r in group)):
                raise ValueError(f"Summary mismatch in {path.name}")
            total += verify_matrix(path, folder/sid, group, policy == "exclude")
        report[policy] = dict(retained=sum(r["keep"] == "true" for r in cells),
                              reasons=Counter(r["reason"] for r in cells),
                              max_percent_mt_error=worst, verified_matrix_nonzeros=total)
    cross = Counter()
    for a, b in zip(records(dest/"include/cell-qc.tsv"), records(dest/"exclude/cell-qc.tsv"), strict=True):
        if a["changed"] != b["changed"] or (a["changed"] == "true") != (a["keep"] != b["keep"]):
            raise ValueError("Incorrect sensitivity flag")
        for r in (a,b):
            if r["include_reason"] != a["reason"] or r["exclude_reason"] != b["reason"]:
                raise ValueError("Incorrect reasons")
        cross[a["keep"]+"_"+b["keep"]] += 1
    report.update(samples=15, cells=7690, include_exclude=cross, tolerance=1e-12)
    (dest/"checks.json").write_bytes((json.dumps(report, indent=2)+"\n").encode())
    return report


def verify_scale(java, jar, geo, dest, rscript):
    genes = ["ACTB", "GAPDH", "LIPA", "MT-ND1", "CD74"]
    panel = dest/"panel.tsv"
    panel.write_bytes(("gene\n" + "\n".join(genes) + "\n").encode())
    subprocess.run([rscript,"--vanilla",Path(__file__).with_name("scale_reference.R"),
                    geo/"GSM8121908_athero_human_15.txt.gz",panel,dest/"scaled-"],check=True)
    details = {}
    for policy in ("include", "exclude"):
        sample = dest/policy/"GSM8121908"
        folder = dest/("bridge-"+policy)
        subprocess.run([java,"-Xmx1g","-jar",jar,"seurat-groups","scale",
                        "--matrix",sample/"matrix.mtx","--genes",sample/"genes.tsv","--cells",sample/"cells.tsv",
                        "--normalize","log","--features",panel,"--out",folder,"--no-log","--no-config"],check=True)
        output = records(folder/"scaled.tsv")
        controls = records(dest/("scaled-"+policy+".tsv"))
        if [r["cell"] for r in output] != [r["cell"] for r in controls]:
            raise ValueError("Cell order differs from the R panel")
        errors = [abs(float(x[n])-float(y[n])) for x, y in zip(output, controls, strict=True) for n in genes]
        if not all(e <= 1e-10 for e in errors):
            raise ValueError("Scaling disagrees with R")
        details[policy] = dict(dataset="GSM8121908",genes=genes,cells=len(output),entries=len(errors),
                               max_error=max(errors),scaled_sha256=sha(folder/"scaled.tsv"))
    (dest/"downstream.json").write_bytes((json.dumps(details, indent=2)+"\n").encode())
    return details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    geo = args.out/"geo"
    prepare(args.sources, geo, args.download)
    expected = args.out/"expected.tsv"
    subprocess.run([args.rscript, "--vanilla", Path(__file__).with_name("seurat_reference.R"),
                    args.sources, geo, expected], check=True)
    qc_java(args.java, args.jar, geo, args.out/"java")
    print(audit(geo, expected, args.out/"java"))
    print(verify_scale(args.java, args.jar, geo, args.out/"java", args.rscript))


if __name__ == "__main__":
    main()
