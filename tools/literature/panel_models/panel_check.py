"""Check Java study statistics against pinned R functions and R033 effect estimates."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command):
    p = subprocess.run(command, capture_output=True, text=True, timeout=180)
    if p.returncode == 3:
        raise FileNotFoundError(p.stderr)
    require(p.returncode == 0, p.stdout[-500:] + p.stderr[-500:])


def check(args):
    root = Path(__file__).resolve().parent
    pins = json.loads((root / "methods.json").read_text(encoding="utf-8"))
    for name, info in pins.items():
        require(sha(args.sources / name) == info["sha256"], "Source changed. Restore " + info["url"])
    if not args.jar.is_file():
        raise FileNotFoundError("Supply a built OmicsMatic JAR")
    args.out.mkdir(parents=True, exist_ok=False)
    controls = args.out / "controls"
    run([args.rscript, "--vanilla", root / "check_panel.R", args.sources, controls])
    differences = {}
    counts = {}
    files = {}

    def compare(key, actual, expected, tol):
        error = abs(float(actual) - float(expected))
        require(error < tol, f"{key} outside tolerance, difference {error}")
        differences[key] = max(differences.get(key, 0), error)
        counts[key] = counts.get(key, 0) + 1

    def analyze(op, src, *extra):
        dest = args.out / src.stem
        run([args.java, "-jar", args.jar, "study-stats", op, "--input", src,
             "--out", dest, "--no-config", "--no-log", *extra])
        files[src.stem] = {"input": sha(src), "results": sha(dest / "results.tsv")}
        if op == "forest":
            svg = dest / "forest.svg"
            group_nodes = ET.parse(svg).findall("{http://www.w3.org/2000/svg}g")
            require(len(group_nodes) == len(read(dest / "results.tsv")), "Unexpected plot group count")
            files[src.stem]["svg"] = sha(svg)
        return read(dest / "results.tsv")

    for i in range(1, 6):
        result = analyze("balance", controls / f"balance{i}.tsv",
                         "--id", "id", "--target", "ref", "--values", "sex,age,education")
        for k, (actual, expected) in enumerate(zip(result, read(controls / f"weights{i}.tsv"), strict=True), 1):
            require(int(actual["id"]) == k, "Weight order changed")
            compare("weight", actual["weight"], expected["weight"], 1e-8)
        result = analyze("dominance", controls / f"dominance{i}.tsv")
        reference = read(controls / f"importance{i}.tsv")
        for actual, expected in zip(result, reference[:-1], strict=True):
            require(actual["predictor"] == expected["predictor"], "Predictor order changed")
            compare("r2", actual["r2"], expected["r2"], 1e-12)
            compare("percent", actual["percent"], expected["perc"], 1e-9)
            compare("rank", actual["rank"], expected["rank"], 1e-12)
        compare("total", sum(float(x["r2"]) for x in result), reference[-1]["r2"], 1e-12)

    result = analyze("forest", controls / "cohorts.tsv", "--pool", "fixed")
    for actual, expected in zip(result, read(controls / "fixed.tsv"), strict=True):
        for field in ("effect", "se", "lower", "upper"):
            compare("fixed_" + field, actual[field], expected[field], 1e-12)

    for snv in ("rs1169299", "rs8107974", "rs2237884", "rs7766070"):
        src = args.study / (snv + ".tsv")
        expected = read(src)
        require(len(expected) == 6, "Incomplete R033 ancestry panel")
        result = analyze("forest", src)
        total = sum(1 / float(row["se"])**2 for row in expected)
        for a, e in zip(result, expected, strict=True):
            require(a["group"] == e["group"] and a["pooled"] == "false", "Unexpected ancestry or pooling")
            b, se = float(e["effect"]), float(e["se"])
            compare("R033_effect", a["effect"], b, 1e-14)
            compare("R033_se", a["se"], se, 1e-14)
            compare("R033_weight", a["weight_fraction"], 1 / se**2 / total, 1e-12)
            for j, field in [(-1, "lower"), (1, "upper")]:
                compare("R033_interval", a[field], b + j * 1.959963984540054 * se, 1e-12)
    return dict(jar_sha256=sha(args.jar), files=files, checks=counts, max_abs_difference=differences,
                comparator_sha256=sha(Path(__file__)), reference_script_sha256=sha(root / "check_panel.R"),
                source_pins_sha256=sha(root / "methods.json"), study_extractor_sha256=sha(root / "forest_study.py"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "sources", "study", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    options = parser.parse_args()
    try:
        print(json.dumps(check(options), indent=2))
    except FileNotFoundError as exc:
        print(f"SKIP3. Install Java and R or restore the required files. {exc}", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, ET.ParseError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check source pins, data and runtime. Retry with a new directory. {exc}", file=sys.stderr)
        sys.exit(2)
