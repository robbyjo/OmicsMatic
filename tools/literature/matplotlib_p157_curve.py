"""Recover the P157 Figure 1a coordinates and check the released protein-QTL discovery curve."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import zipfile
from pathlib import Path


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def figure(pdf):
    import pymupdf

    if sha(pdf) != "99f480ce712540030924f1691ecc0ab80e1e15906f50678d995b875c8e67bfcd":
        raise ValueError("Expected the versioned PMC11525184.1 study PDF")
    with pymupdf.open(pdf) as doc:
        page = doc[2]
        drawings = page.get_drawings()
        # Independently printed ticks span x=0..20 and y=0..1.
        x0, x20 = (drawings[i]["rect"].x0 for i in (7, 27))
        y0, y1 = (drawings[i]["rect"].y0 for i in (28, 33))
        points = []
        for op, a, b in drawings[34]["items"]:
            if op != "l" or (points and points[-1] != a):
                raise ValueError("Unexpected path in Figure 1a")
            if not points:
                points.append(a)
            points.append(b)
        if len(points) != 118 or "2,932" not in " ".join(page.get_text().split()):
            raise ValueError("Unexpected study plot or annotation")
        return {"pdf_sha256": sha(pdf), "page": 3, "tested_genes": 2932, "axis_anchors_points": [x0,x20,y0,y1],
                "vertices": [{"index": (p.x-x0)/(x20-x0)*200, "fraction": (p.y-y0)/(y1-y0)} for p in points]}


def release(path):
    expected = "b8abc06a3fff5794a7020f1fe860d2578926255b0d04f301fedf4bcaa7b06b50"
    if sha(path) != expected:
        raise ValueError("Expected the original hum0343.v3 QTL ZIP")
    studies, minima = {}, {}
    with zipfile.ZipFile(path) as archive:
        for item in archive.infolist():
            if item.is_dir() or "/hum0343.v3.pqtl.v1/" not in item.filename:
                continue
            values = {}
            digest = hashlib.sha256()
            count = 0
            with archive.open(item) as member:
                stream = gzip.GzipFile(fileobj=member) if item.filename.endswith(".gz") else member
                with stream:
                    header = stream.readline()
                    digest.update(header)
                    fields = header.rstrip().split(b"\t")
                    gene, p = fields.index(b"gene_id"), fields.index(b"pval_nominal")
                    for line in stream:
                        digest.update(line)
                        cells = line.rstrip(b"\r\n").split(b"\t")
                        key, value = cells[gene], float(cells[p])
                        if not (key and math.isfinite(value) and 0 <= value <= 1):
                            raise ValueError("Invalid published association")
                        values[key] = min(value, values.get(key, 1))
                        count += 1
            studies[item.filename] = {"rows": count, "genes": len(values), "uncompressed_sha256": digest.hexdigest()}
            minima[item.filename] = values
    a, b = minima.values()
    if a != b:
        raise ValueError("Release editions disagree on feature minima")
    return studies, a


def compare(zip_path, vertices, native):
    data = json.loads(vertices.read_bytes())
    studies, minima = release(zip_path)
    with native.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    total = len(minima)
    if len(rows) != 201 or total != data["tested_genes"]:
        raise ValueError("Study denominator or threshold grid differs")
    direct = [sum(value < 10**(-i/10) for value in minima.values()) for i in range(201)]
    for i, (count, row) in enumerate(zip(direct, rows)):
        if (int(row["index"]) != i or float(row["neg_log10_threshold"]) != i/10
                or int(row["count"]) != count or int(row["tested"]) != total
                or int(row["count_lower"]) != count or int(row["count_upper"]) != count
                or abs(float(row["fraction"]) - count/total) > 1e-14):
            raise ValueError(f"Unexpected release comparison at threshold {i}")
    vs = data["vertices"]
    xerr = max(abs(v["index"]-round(v["index"])) for v in vs)
    yerr = [abs(v["fraction"] - direct[round(v["index"])]/total) for v in vs]

    def interpolate(x):
        for a, b in zip(vs, vs[1:]):
            if x <= b["index"]:
                return a["fraction"] + (b["fraction"]-a["fraction"])*(x-a["index"])/(b["index"]-a["index"])
        return vs[-1]["fraction"]

    errors = [abs(interpolate(i) - count/total) for i, count in enumerate(direct)]
    return {"archive_sha256": sha(zip_path), "pdf_sha256": data["pdf_sha256"], "editions": studies,
            "tested": total, "largest_observed_minimum_p": max(minima.values()), "thresholds_matching_direct": len(rows),
            "published_vertices": len(vs), "max_vertex_x_error_index_units": xerr,
            "max_vertex_fraction_difference": max(yerr), "max_interpolated_fraction_difference": max(errors),
            "counts": {str(i/10): direct[i] for i in (0,10,20,50,80,100,200)}, "native_table_sha256": sha(native)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="operation", required=True)
    fig = sub.add_parser("figure")
    fig.add_argument("--pdf", required=True, type=Path)
    analysis = sub.add_parser("compare")
    for name in ["archive", "vertices", "discovery"]:
        analysis.add_argument("--" + name, required=True, type=Path)
    for cmd in (fig, analysis):
        cmd.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    result = figure(args.pdf) if args.operation == "figure" else compare(args.archive, args.vertices, args.discovery)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
