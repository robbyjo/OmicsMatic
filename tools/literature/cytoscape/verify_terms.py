"""Verify term-network against the public DAVID Supplementary Table 6 from P098.

Requires Python 3.11+. Use --prepare FILE to inspect the exact input on its own.
For the full check, specify --jar and --out instead. All Java runs use temporary
directories. No live annotation service, graphical application or network is used.
"""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import hashlib
import io
from itertools import combinations, pairwise
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET

CELLS = "02204948a2b72adb387f6eedd0dd793341ce326c284f9b6fad29e0f4d933afd7"
TERMS = "ea4e732a81891d6ef3cbc6923d44173d1cfffcd7de52fb21bd857553d8de9fbc"
HEADER = ("cluster", "Term", "Count", "Genes", "Benjamini", "Bonferroni", "FDR")
# The published rank colours were measured in tools/literature/david_p098_figure.py.
COLORS = ("#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00",
          "#ffff33", "#a65628", "#f781bf", "#b3cde3", "#a6d854")
# Each count tuple gives distinct terms, strict edges, isolates and exact threshold ties.
CASES = {
    "primary": (10, "0.5", "Benjamini", (72, 351, 1, 6)),
    "boundary": (10, "0.49999999999999999999", "Benjamini", (72, 357, 1, 0)),
    "isolates": (10, "1", "Bonferroni", (72, 0, 72, 8)),
    "all": (53, "0.5", "Benjamini", (362, 1155, 8, 118)),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def extract(cells):
    data = cells.read_bytes()
    require(hashlib.sha256(data).hexdigest() == CELLS,
            "Source checksum differs. Restore Supplementary-Table-6-cells.tsv from P098-REFERENCES.json")
    sheet = defaultdict(dict)
    for cell in csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"):
        sheet[int(cell["source_row"])][cell["source_column"]] = cell["source_value"]
    records = []
    rank = 0
    for _, row in sorted(sheet.items()):
        if row["A"].startswith("Annotation Cluster "):
            rank += 1
            require(row["A"] == f"Annotation Cluster {rank}", "Unexpected cluster order")
        elif row["A"] == "Category":
            require(tuple(row[k] for k in "BCFLKM") == HEADER[1:], "Unexpected source columns")
        elif row["A"] == "GOTERM_BP_ALL":
            records.append(dict(zip(HEADER, [rank] + [row[k] for k in "BCFLKM"], strict=True)))
    require(rank == 53 and len(records) == 370, "Expected all 53 clusters and 370 occurrences")
    stream = io.StringIO()
    writer = csv.DictWriter(stream, HEADER, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    payload = stream.getvalue().encode()
    require(hashlib.sha256(payload).hexdigest() == TERMS, "Unexpected derived table bytes")
    return records, payload


def expected(records, limit, threshold, adjusted):
    terms, ranks = {}, defaultdict(list)
    for row in records:
        if row["cluster"] > limit:
            continue
        key, label = row["Term"].split("~", 1)
        genes = {item.strip() for item in row["Genes"].split(",")}
        require("" not in genes and len(genes) == int(row["Count"]), f"Invalid source membership for {key}")
        term = (label, genes, float(row[adjusted]))
        require(terms.setdefault(key, term) == term, f"Conflicting repeated term {key}")
        ranks[key].append(row["cluster"])

    edges = {}
    degree = Counter()
    ties = 0
    cutoff = Fraction(threshold)
    for a, b in combinations(sorted(terms), 2):
        x, y = terms[a][1], terms[b][1]
        common, union = len(x & y), len(x | y)
        similarity = Fraction(common, union)
        ties += similarity == cutoff
        if similarity > cutoff:
            edges[a, b] = (common, union)
            degree.update((a, b))
    return terms, ranks, edges, degree, ties


def read_tsv(path, columns):
    require(path.is_file(), f"Missing Java product {path.name}")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        names = reader.fieldnames
        require(names and len(set(names)) == len(names) and set(columns.split()) <= set(names),
                f"Incorrect {path.name} header")
        for row in reader:
            require(None not in row and None not in row.values(), f"{path.name} row {reader.line_num} has wrong width")
            yield row


def positive(value):
    result = float(value)
    require(math.isfinite(result) and result > 0, f"Invalid positive dimension {value}")
    return result


def increasing(values, name):
    """Check monotonicity, allowing roundoff in closely spaced source probabilities."""
    for (a, x), (b, y) in pairwise(sorted(values)):
        require((a < b and x < y) or math.isclose(x, y, rel_tol=1e-13),
                f"{name} mapping disagrees at {a} and {b}")


def check_svg(path, positions, widths):
    require(path.is_file(), "Missing network.svg")
    root = ET.parse(path).getroot()
    require(root.tag.rsplit("}", 1)[-1] == "svg", "Expected SVG document")
    seen_nodes, seen_edges = set(), set()

    def identify(x, y):
        hits = [key for key, (a, b, _, _) in positions.items()
                if abs(a - float(x)) <= 0.002 and abs(b - float(y)) <= 0.002]
        require(len(hits) == 1, f"Unmatched SVG coordinate {x},{y}")
        return hits[0]

    for element in root.iter():
        tag = element.tag.rsplit("}", 1)[-1]
        attrs = element.attrib
        classes = attrs.get("class", "").split()
        if tag == "circle" and "node" in classes:
            key = identify(attrs["cx"], attrs["cy"])
            _, _, diameter, color = positions[key]
            require(key not in seen_nodes and attrs["fill"].lower() == color
                    and abs(positive(attrs["r"]) - diameter / 2) <= 0.002, f"Wrong SVG node {key}")
            seen_nodes.add(key)
        elif tag == "line" and "edge" in classes:
            pair = tuple(sorted(identify(attrs["x" + i], attrs["y" + i]) for i in ("1", "2")))
            require(pair not in seen_edges and pair in widths
                    and abs(positive(attrs["stroke-width"]) - widths[pair]) <= 0.002, f"Wrong SVG edge {pair}")
            seen_edges.add(pair)
    require(seen_nodes == positions.keys() and seen_edges == widths.keys(), "SVG omits nodes or edges")
    return len(seen_nodes), len(seen_edges)


def check_case(destination, records, limit, threshold, adjusted, counts):
    terms, ranks, edges, degree, ties = expected(records, limit, threshold, adjusted)
    isolates = len(terms) - len(degree)
    require((len(terms), len(edges), isolates, ties) == counts, "Unexpected P098 source graph")
    positions = {}
    sizes = []
    maximum = -math.log10(min(term[2] for term in terms.values()))
    fields = "id label cluster clusters adjusted_p genes degree diameter color x y"
    for row in read_tsv(destination / "nodes.tsv", fields):
        key = row["id"]
        require(key in terms and key not in positions, f"Unexpected or duplicate node {key}")
        label, genes, p = terms[key]
        clusters = sorted(set(ranks[key]))
        require(row["label"] == label and int(row["cluster"]) == clusters[0]
                and row["clusters"] == ",".join(map(str, clusters)), f"Node label or rank mismatch for {key}")
        require(int(row["genes"]) == len(genes) and int(row["degree"]) == degree[key]
                and math.isclose(float(row["adjusted_p"]), p, rel_tol=1e-13), f"Node statistic mismatch for {key}")
        x, y, diameter = float(row["x"]), float(row["y"]), positive(row["diameter"])
        color = row["color"].lower()
        require(math.isfinite(x) and math.isfinite(y) and re.fullmatch(r"#[0-9a-f]{6}", color),
                f"Invalid node position or color for {key}")
        if clusters[0] <= 10:
            require(color == COLORS[clusters[0] - 1], f"Wrong cluster color for {key}")
        weight = -math.log10(p) / maximum
        area = 18 ** 2 + (44 ** 2 - 18 ** 2) * weight
        require(math.isclose(diameter ** 2, area, rel_tol=1e-11), f"Wrong node area for {key}")
        positions[key] = x, y, diameter, color
        sizes.append((-p, diameter))
    require(positions.keys() == terms.keys(), "Missing term nodes, including possible isolates")
    increasing(sizes, "diameter")
    for a, b in combinations(positions, 2):
        x1, y1, d1, _ = positions[a]
        x2, y2, d2, _ = positions[b]
        require(math.hypot(x1 - x2, y1 - y2) + 0.002 >= (d1 + d2) / 2, f"Overlapping nodes {a} and {b}")

    widths = {}
    for row in read_tsv(destination / "edges.tsv", "source target shared union jaccard width"):
        pair = tuple(sorted((row["source"], row["target"])))
        require(pair in edges and pair not in widths, f"Unexpected or duplicate edge {pair}")
        shared, union = edges[pair]
        require(int(row["shared"]) == shared and int(row["union"]) == union
                and math.isclose(float(row["jaccard"]), shared / union, rel_tol=1e-13),
                f"Incorrect overlap for {pair}")
        widths[pair] = positive(row["width"])
        require(math.isclose(widths[pair], 4 * shared / union, rel_tol=1e-12), f"Wrong line width for {pair}")
    require(widths.keys() == edges.keys(), "Missing qualifying edges")
    increasing([(Fraction(*edges[pair]), w) for pair, w in widths.items()], "width")
    circles, lines = check_svg(destination / "network.svg", positions, widths)
    return dict(clusters=limit, threshold=threshold, adjusted=adjusted, nodes=len(terms), edges=len(edges),
                pairs=math.comb(len(terms), 2), isolates=isolates, on_threshold=ties,
                multiple_clusters=sum(len(set(values)) > 1 for values in ranks.values()),
                svg_nodes=circles, svg_edges=lines)


def verify(args, records, payload):
    jar = args.jar.resolve()
    java = str(Path(args.java).resolve()) if Path(args.java).is_file() else args.java
    report = dict(jar_sha256=sha(jar), cells_sha256=CELLS, terms_sha256=TERMS, cases={})
    with tempfile.TemporaryDirectory(prefix="p098-terms-") as directory:
        root = Path(directory)
        terms = root / "terms.tsv"
        terms.write_bytes(payload)
        for name, (limit, threshold, adjusted, counts) in CASES.items():
            destination = root / name
            command = [java, "-jar", jar, "term-network", "--input", terms, "--clusters", str(limit),
                       "--threshold", threshold, "--adjusted", adjusted, "--out", destination]
            subprocess.run(command, cwd=root, check=True)
            require(sha(terms) == TERMS, "The derived input changed during verification")
            report["cases"][name] = check_case(destination, records, limit, threshold, adjusted, counts)
    require(sha(jar) == report["jar_sha256"], "The Java package changed during verification")
    report["status"] = "PASS"
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", required=True, type=Path)
    parser.add_argument("--prepare", type=Path, metavar="FILE", help="Only derive the verified input TSV")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--out", type=Path, metavar="JSON")
    args = parser.parse_args()
    if args.prepare:
        if args.jar or args.out:
            parser.error("Choose --prepare FILE or both --jar and --out")
    elif not args.jar or not args.out:
        parser.error("Use --jar and --out together, or --prepare FILE")
    output = args.prepare or args.out
    if output.exists() or not output.parent.is_dir():
        parser.error("Choose a new output file in an existing directory")
    try:
        records, payload = extract(args.cells)
        if not args.prepare:
            payload = (json.dumps(verify(args, records, payload), indent=2) + "\n").encode()
        with output.open("xb") as stream:
            stream.write(payload)
    except FileNotFoundError as exc:
        print(f"SKIP3. {exc}. Check the cells file, Java executable and packaged JAR.", file=sys.stderr)
        return 3
    except subprocess.CalledProcessError as exc:
        code = 3 if exc.returncode == 3 else 2
        print(f"Java exited with {exc.returncode}. Check the term-network package and inputs above.", file=sys.stderr)
        return code
    except (OSError, ValueError, KeyError, ArithmeticError, ET.ParseError, csv.Error) as exc:
        print(f"FAIL2. {exc}. Verify P098 checksums, table columns and the Java package.", file=sys.stderr)
        return 2
    print(f"Verified P098 {'input' if args.prepare else 'network controls'}. See {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
