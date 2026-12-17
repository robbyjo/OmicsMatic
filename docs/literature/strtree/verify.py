"""Check geometric assignment with original Shapely 2.0.6 and a separate counts oracle."""
from collections import Counter
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import shapely as sh


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rectangle(x, y, size):
    return [(x, y), (x+size, y), (x+size, y+size), (x, y+size)]


def example():
    rng = random.Random(736)
    big = sh.Polygon(rectangle(0, 0, 8), [rectangle(2, 2, 2)])
    overlap = sh.Polygon(rectangle(6, 1, 4))
    concave = sh.Polygon([(0, 9), (3, 9), (3, 11), (1, 11), (1, 13), (0, 13)])
    cells = [big, overlap, concave, sh.Polygon(rectangle(10, 1, 2))]
    cells += [sh.Polygon(rectangle(20 + i*2, 20 + j*2, 1.25))
              for i in range(12) for j in range(12)]
    spots = [(0, 0), (0, 4), (2, 3), (3, 3), (7, 2), (5, 5), (6, 1),
             (10, 2), (11, 1), (2, 12), (1, 12), (2, 10), (12, 3),
             (math.nextafter(2, 0), 3), (math.nextafter(2, 4), 3)]
    spots.extend([(rng.uniform(19, 45), rng.uniform(19, 45)) for _ in range(2400)])
    slope = sh.Polygon([(0, 0), (5, 5), (1, 6)])
    diagonal = [(1, 1), (2, 2), (5, 5), (0.3, 0.3), (1, 2), (5, 1),
                (1, math.nextafter(1, 2)), (1, math.nextafter(1, 0))]
    other = [sh.Polygon(rectangle(0, 0, 8)), sh.Polygon(rectangle(10, 0, 8))]
    # Exactly four versus five unique molecules, including distinct IDs at identical positions.
    return {"one": (cells, spots), "two": (other, [(1, 1)]*4 + [(11, 1)]*5),
            "three": ([slope], diagonal)}


def inputs(work, data):
    polygons, points = work / "vertices.tsv", work / "points.tsv"
    with polygons.open("w", newline="") as a, points.open("w", newline="") as b:
        a.write("section\tcell\tring\tx\ty\n")
        b.write("section\tmolecule\tgene\tx\ty\n")
        for section, (cells, spots) in data.items():
            for i, poly in enumerate(cells):
                assert poly.is_valid
                for r, ring in enumerate([poly.exterior, *poly.interiors]):
                    vertices = list(ring.coords)
                    if i % 2:
                        vertices = vertices[:-1][::-1]
                    for x, y in vertices:
                        a.write(f"{section}\tC{i}\t{r}\t{x}\t{y}\n")
            for j, (x, y) in enumerate(spots):
                b.write(f"{section}\tM{j}\tG{j%4}\t{x}\t{y}\n")
    return polygons, points


def run(opt, out, cells, points, predicate, code):
    command = [opt.java, "-jar", opt.jar, "strtree", "assign", "--cells", cells,
               "--molecules", points, "--out", out, "--no-config", "--no-log"]
    if predicate:
        command.extend(["--predicate", predicate])
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == code, (result.returncode, result.stderr, result.stdout)
    status = json.loads((out / "analysis-status.json").read_text())["status"]
    if code:
        tag = {2: "FAIL2", 3: "SKIP3"}[code]
        assert tag in result.stderr and tag in (out / "WARNINGS.md").read_text()
        assert status == {2: "failed", 3: "skipped"}[code] and not list(out.glob("*.tsv"))
    else:
        assert status == "completed-with-warnings" and "Ambiguous" in result.stderr


def rows(out, name):
    with (out / (name + ".tsv")).open(newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(out, data, predicate):
    expected = {}
    hits, counts, totals = {}, Counter(), {}
    for sec, (polys, spots) in data.items():
        tree = sh.STRtree(polys)
        pts = sh.points(spots)
        strict = set(map(tuple, tree.query(pts, predicate="within").T.tolist()))
        inclusive = set(map(tuple, tree.query(pts, predicate="covered_by").T.tolist()))
        assert strict.issubset(inclusive)
        match = strict if predicate == "within" else inclusive
        for i in range(len(polys)):
            totals[sec, f"C{i}"] = 0
        selected = [[] for _ in spots]
        touches = set()
        for j, i in inclusive:
            interior = (j, i) in strict
            hit = (j, i) in match
            hits[sec, f"M{j}", f"C{i}"] = ("inside" if interior else "boundary", str(hit).lower())
            touches.add(j)
            if hit:
                selected[j].append(f"C{i}")
        for j, owners in enumerate(selected):
            gene = f"G{j%4}"
            cell = ""
            if len(owners) == 1:
                status = "assigned"
                cell, = owners
                totals[sec, cell] += 1
                counts[sec, cell, gene] += 1
            elif owners:
                status = "ambiguous"
            elif j in touches:
                status = "boundary_excluded"
            else:
                status = "outside"
            expected[sec, f"M{j}"] = (gene, len(owners), status, cell)
    assert totals["two", "C0"] == 4 and totals["two", "C1"] == 5
    retained = {k for k, n in totals.items() if n > 4}
    filtered = {k: n for k, n in counts.items() if k[:2] in retained}
    comparisons = [
        ("hits", hits, lambda r: ((r["section"], r["molecule"], r["cell"]),
                                  (r["location"], r["matches_predicate"]))),
        ("assignments", expected, lambda r: ((r["section"], r["molecule"]),
                                             (r["gene"], int(r["matches"]), r["status"], r["cell"]))),
        ("cells", {k: (n, str(k in retained).lower()) for k, n in totals.items()},
         lambda r: ((r["section"], r["cell"]), (int(r["assigned"]), r["retained"]))),
        ("counts", filtered, lambda r: ((r["section"], r["cell"], r["gene"]), int(r["count"]))),
    ]
    for name, values, parse in comparisons:
        table = rows(out, name)
        assert len(table) == len(values) and dict(map(parse, table)) == values, name
    return dict(cells=len(totals), points=len(expected), hits=len(hits), retained=len(retained),
                expression_rows=len(filtered), status=Counter(r[2] for r in expected.values()))


def main():
    if not __debug__ or sh.__version__ != "2.0.6":
        raise RuntimeError("Use Shapely 2.0.6 and run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "work", "receipt"):
        parser.add_argument("--" + name, type=Path, required=True)
    opt = parser.parse_args()
    opt.work.mkdir()
    data = example()
    polygons, points = inputs(opt.work, data)
    checks = {}
    for mode in ("within", "covered_by"):
        out = opt.work / mode
        run(opt, out, polygons, points, None if mode == "within" else mode, 0)
        checks[mode] = compare(out, data, mode)
    run(opt, opt.work / "absent", opt.work / "missing.tsv", points, None, 3)
    duplicate = opt.work / "duplicate.tsv"
    duplicate.write_bytes(points.read_bytes() + b"one\tM0\tG0\t0\t0\n")
    run(opt, opt.work / "duplicate", polygons, duplicate, None, 2)
    receipt = dict(jar_sha256=sha(opt.jar), source="shapely.STRtree", shapely=sh.__version__,
                   geos=sh.geos_version_string, vertices_sha256=sha(polygons), points_sha256=sha(points),
                   comparisons=checks, missing_exit=3, duplicate_exit=2, fixture="synthetic")
    with opt.receipt.open("x", encoding="utf8") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")
    print(checks)


if __name__ == "__main__":
    main()
