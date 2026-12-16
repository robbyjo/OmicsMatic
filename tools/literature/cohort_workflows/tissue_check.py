"""Check Java region assignments and negative-binomial fits against sp and MASS for R046."""
import argparse
import csv
from collections import Counter
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import re
from urllib.request import urlopen
from http.client import HTTPException


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command):
    try:
        p = subprocess.run(command, capture_output=True, text=True, timeout=180)
    except (FileNotFoundError, PermissionError) as exc:
        flag = "--rscript" if command[1] == "--vanilla" else "--java"
        raise FileNotFoundError(f"Cannot start {command[0]}. Specify an available executable with {flag}.") from exc
    if p.returncode == 3:
        raise FileNotFoundError(p.stderr or p.stdout)
    require(p.returncode == 0, p.stdout[-500:] + p.stderr[-500:])


def fetch(path, expected):
    base = ("https://raw.githubusercontent.com/Teichlab/PanGIAtlas/"
            "55e0f463eafb240c5b65f49c89c028c5de9b3287/"
            "notebooks/5_disease_analysis/10_image_quantification/")
    url = base + ("tables/" if path.suffix == ".csv" else "") + path.name
    try:
        with urlopen(url, timeout=90) as response:
            payload = response.read(12 * 1024 * 1024)
    except (OSError, HTTPException) as exc:
        raise FileNotFoundError(f"Could not download {url}. Restore it under --sources. {exc}") from exc
    require(hashlib.sha256(payload).hexdigest() == expected, "Unexpected study file at " + url)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as target:
        target.write(payload)


def check(args):
    if not args.jar.is_file():
        raise FileNotFoundError("Supply a built OmicsMatic JAR")
    require(not args.out.exists(), "Output directory already exists")
    root = Path(__file__).resolve().parent
    pins = {
        "cells.csv": "6186c9ef23e557b0e6b1d1f10ccc6d4c88ee06fdd87d73268d904cfa6d5e2285",
        "regions.csv": "01fa4cde840cc380c4f5ebc538328560b90cae4a20acb93e093d0874d0bd3867",
        "3_compare_T_cells_R.ipynb": "fff5b7e83decfc089bb4be4b67b41aa36e0939579225812565460d47ec73c606",
        "2_cell_quantification_v2_all.ipynb": "2c74e2f60c2ff3bb2c4579b4b940291bbe2d300a4409578c1d1bfdeacd9d46ba",
    }
    for name, expected in pins.items():
        path = args.sources / name
        if not path.exists() and args.download:
            fetch(path, expected)
        if not path.is_file():
            raise FileNotFoundError(f"Restore {path} or add --download to fetch public inputs")
        require(sha(args.sources / name) == expected, "Restore the pinned PanGIAtlas file " + name)
    notebook = json.loads((args.sources / "3_compare_T_cells_R.ipynb").read_text(encoding="utf-8"))
    published = []
    printed = []
    for cell in notebook["cells"]:
        if "glm.nb(" in "".join(cell["source"]):
            for output in cell.get("outputs", []):
                text = "".join(output.get("data", {}).get("text/plain", []))
                published.extend(map(float, re.findall(r"init.theta = ([0-9.]+)", text)))
                if "Coefficients:" in text:
                    table = text.split("Coefficients:", 1)[1].strip().splitlines()[1:]
                    printed.append([line.replace("< ", "<").split()[:5] for line in table if line.startswith(
                        ("(Intercept)", "glandMUC6+", "log(area_um2)", "image_id"))])
    require(len(printed) == len(published) == 7, "Notebook model count changed")
    args.out.mkdir(parents=True, exist_ok=False)
    controls = args.out / "controls"
    run([args.rscript, "--vanilla", root / "check_tissue.R", args.sources, controls])
    differences = {}
    counts = {}
    files = {}

    def compare(label, actual, expected, fields, tolerance):
        for key in fields.split():
            error = abs(float(actual[key]) - float(expected[key]))
            require(error <= tolerance, f"{label} {key} differs by {error}")
            differences[label] = max(differences.get(label, 0), error)
            counts[label] = counts.get(label, 0) + 1

    def analyze(op, filename, case, *extra):
        dest = args.out / case
        src = controls / (filename + ".tsv")
        run([args.java, "-jar", args.jar, "study-stats", op, "--input", src,
             "--out", dest, "--no-config", "--no-log", *extra])
        files[case] = {p.name: sha(p) for p in dest.glob("*.tsv")}
        return read(dest / "results.tsv")

    hit = analyze("regions", "cells", "membership", "--polygons", controls / "polygons.tsv",
                  "--scale", "0.4983437248734626")
    require(hit == read(controls / "hits.tsv") and len(hit) == 645, "Region membership changed")
    totals = read(args.out / "membership" / "counts.tsv")
    require(len(totals) == 187, "Missing regions")
    for i, row in enumerate(totals, 1):
        require(int(row["region"]) == i and
                int(row["total"]) == sum(int(h["region"]) == i for h in hit), "Regional count differs")
    with (args.sources / "cells.csv").open(encoding="utf-8-sig", newline="") as stream:
        annotation = [r["annot"] for r in csv.DictReader(stream)]
    by_region = Counter((int(h["region"]), annotation[int(h["cell"]) - 1]) for h in hit)
    with (args.sources / "regions.csv").open(encoding="utf-8-sig", newline="") as stream:
        regions = list(csv.DictReader(stream))
    headers = ["counts_" + name for name in sorted(set(annotation))]
    require(len(headers) == 5 and len(regions) == len(totals), "Changed tissue table layout")
    for i, row in enumerate(regions, 1):
        for key in headers:
            compare("subgroup", {"n": by_region[i, key[7:]]}, {"n": row[key]}, "n", 0)
    expected = read(controls / "models.tsv")
    require(len(expected) == 22, "Incomplete model controls")
    for i, theta in enumerate(published, 1):
        extra = ["--adjust", "image_id"] if i == 7 else []
        actual = analyze("nb-counts", f"data{i}", f"fit{i}", "--reference", "Control", *extra)
        controls_i = [r for r in expected if int(r["model"]) == i]
        compare("published", actual[0], {"theta": theta}, "theta", 1e-8)
        for row, ref, recorded in zip(actual, controls_i, printed[i - 1], strict=True):
            term = recorded[0].replace("gland", "group").replace("area_um2", "area")
            require(term == row["term"], "Published coefficient name differs")
            for key, value in zip(("beta", "se", "z", "p"), recorded[1:], strict=True):
                if value.startswith("<"):
                    require(key == "p" and 0 <= float(row[key]) < float(value[1:]), "P bound failed")
                    counts["printed_p_bound"] = counts.get("printed_p_bound", 0) + 1
                    continue
                # The notebook printed rounded estimates. Check against half the last printed unit.
                tolerance = 0.5 * 10 ** Decimal(value).as_tuple().exponent
                compare("printed_" + key, row, {key: value}, key, tolerance * 1.000001)
            require(row["term"] == ref["term"] and int(row["n"]) == 187, "Model design changed")
            compare("coefficients", row, ref, "beta se", 1e-6)
            compare("wald", row, ref, "z p", 1e-8)
            compare("dispersion_likelihood", row, ref, "theta loglik", 1e-8)
    return dict(jar_sha256=sha(args.jar), files=files, checks=counts, max_abs_difference=differences,
                cells=19671, assignments=len(hit), regions=len(totals), models=len(published),
                comparator_sha256=sha(Path(__file__)), reference_script_sha256=sha(root / "check_tissue.R"),
                source_sha256=pins)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "sources", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--download", action="store_true",
                        help="Fetch missing public study inputs from the pinned PanGIAtlas revision")
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    options = parser.parse_args()
    try:
        print(json.dumps(check(options), indent=2))
    except FileNotFoundError as exc:
        print(f"SKIP3. Check Java and R with sp 2.2-4 and MASS 7.3-65. {exc}", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, ArithmeticError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check source pins, data and runtime. Retry with a new directory. {exc}", file=sys.stderr)
        sys.exit(2)
