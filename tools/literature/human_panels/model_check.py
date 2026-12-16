"""Check Java study statistics against pinned R implementations for R040 and R042."""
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
    run([args.rscript, "--vanilla", root / "check_models.R", args.sources / "mr_methods.R", controls])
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

    for name, extra in [("unadjusted", []), ("adjusted", ["--adjust", "age,sex"])]:
        fit = analyze("vqtl", "vqtl", name, "--outcome", "y", "--genotype", "g",
                      "--by", "marker", "--id", "id", *extra)
        for i, (x, y) in enumerate(zip(fit, read(controls / (name + ".tsv")), strict=True), 1):
            require(int(x["by_marker"]) == i, "Unexpected variance group order")
            compare("brown_forsythe", x, y, "bf_f bf_p", 1e-10)
            compare("deviation", x, y, "drm_beta drm_se drm_t drm_p", 1e-10)
    result = analyze("pair-meta", "cohorts", "pairs", "--effect", "beta", "--se", "se",
                     "--id", "study", "--by", "contrast")
    for x, y in zip(result, read(controls / "pool.tsv"), strict=True):
        require(x["model"] == y["model"] and x["by_contrast"] == y["contrast"], "Model or order changed")
        compare(x["model"], x, y, "effect se p tau2", 1e-10 if x["model"] == "fixed" else 1e-5)
    for i, reference in enumerate(read(controls / "pca.tsv"), 1):
        observed, = analyze("mr-pca", f"mr{i}", f"pca{i}", "--ld", controls / f"ld{i}.tsv")
        compare("pca_selection", observed, reference, "variants components", 0)
        compare("pca_ivw", observed, reference, "beta se p", 1e-9)
    return dict(jar_sha256=sha(args.jar), files=files, checks=counts, max_abs_difference=differences,
                comparator_sha256=sha(Path(__file__)), reference_script_sha256=sha(root / "check_models.R"),
                source_pins_sha256=sha(root / "methods.json"))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "sources", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    options = parser.parse_args()
    try:
        print(json.dumps(check(options), indent=2))
    except FileNotFoundError as exc:
        print(f"SKIP3. Install Java, R and mixmeta 1.2.0 or restore the required files. {exc}", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, ET.ParseError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check source pins, data and runtime. Retry with a new directory. {exc}", file=sys.stderr)
        sys.exit(2)
