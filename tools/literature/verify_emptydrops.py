"""Reproducible count matrices and comparisons with the original STARsolo release binaries."""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import tempfile
from pathlib import Path

BASIC = "4,0.99,10,10,40,12,0.01,10,0.05,512"
CASES = {"mixed": BASIC, "strict": BASIC.replace("0.05", "0.001"),
         "cap": "4,1,10,10,40,12,0.01,2,0.05,512",
         "median": "4,0.75,8,10,40,12,0.08,8,0.05,512",
         "varied": "4,0.99,10,20,110,8,0.01,16,0.1,1024",
         "last-high": BASIC, "short": "", "defaults": ""}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def data(folder, name):
    folder.mkdir()
    large = name == "defaults"
    cells = [{0: 20, 1: 10, 2: 20}, {0: 100, 7: 900}, {0: 100, 1: 850}, {},
             {1: 305, 3: 495}, {6: 50}, {4: 175, 5: 525},
             {0: 2, 1: 5, 2: 7, 3: 8, 4: 8, 5: 8}, {4: 2, 5: 27}, {7: 12}, {6: 11}]
    if name == "varied":
        cells.extend([{0: i+1, 1: 4, 2: 5, 3: 6, 4: 7, 5: 8} for i in range(10)])
    if large:
        cells = [{0: 10000 + i} for i in range(35)] + [
            {6: 600}, {0: 25, 1: 50, 2: 75, 3: 100, 4: 125, 5: 150}, {7: 499}]
        cells.extend([{0: 8}] * (45000 - len(cells)))
    if name == "varied":
        cells.extend([{gene: 1} for gene in range(6) for _ in range(2 * gene)])
    for gene in range(6):
        cells.extend([{gene: 1}] * (gene + 1))
    cells.extend([{}, {1: 1}, {}, {}])
    if name == "last-high":
        cells.extend([{6: 2750}, {}])
    (folder / "features.tsv").write_bytes("".join(
        f"ID{i}\tGENE{i}\tGene Expression\n" for i in range(9)).encode())
    (folder / "barcodes.tsv").write_bytes("".join(
        f"BC{i:06d}\n" for i in range(len(cells))).encode())
    entries = [(g + 1, c + 1, n) for c, cell in enumerate(cells) for g, n in cell.items()]
    text = f"%%MatrixMarket matrix coordinate integer general\n%\n9 {len(cells)} {len(entries)}\n"
    (folder / "matrix.mtx").write_bytes((text + "".join(
        f"{g} {c} {n}\n" for g, c, n in reversed(entries))).encode())


def matrix(path):
    lines = [s.split() for s in path.read_text().splitlines() if s and not s.startswith("%")]
    rows, cols, size = map(int, lines[0])
    entries = sorted(list(map(int, row)) for row in lines[1:])
    if len(entries) != size:
        raise ValueError(f"Truncated matrix {path}")
    return [rows, cols, entries]


def observed(folder):
    return {"barcodes": (folder / "barcodes.tsv").read_text().splitlines(),
            "features": (folder / "features.tsv").read_text().splitlines(),
            "matrix": matrix(folder / "matrix.mtx")}


def reference(star, case, params, folder):
    dest = folder / "filtered"
    command = [star, "--runThreadN", "1", "--runMode", "soloCellFiltering",
               "raw/", "filtered/", "--soloCellFilter", "EmptyDrops_CR"]
    if params:
        command.extend(params.split(","))
    proc = subprocess.run(command, cwd=folder, capture_output=True, timeout=120)
    log = (folder / "Log.out").read_text()
    if proc.returncode:
        raise RuntimeError(f"{star} {case} {proc.returncode} {proc.stderr[-180:]} {log[-340:]}")
    m = re.search(r"nUMImax=(\d+); nUMImin=(\d+); nCellsSimple=(\d+)", log)
    c = re.search(r"minUMI=(\d+); number of candidate cells=(\d+)", log)
    a = re.search(r"additional non-ambient cells=(\d+)", log)
    return dict(observed(dest), simple=int(m[3]), threshold=int(m[2]), robust=int(m[1]),
                candidates=int(c[2]) if c else 0, rescued=int(a[1]) if a else 0)


def original(star):
    version = subprocess.check_output([star, "--version"], text=True).strip()
    result = {}
    for key, params in CASES.items():
        with tempfile.TemporaryDirectory() as td:
            folder = Path(td)
            data(folder / "raw", key)
            result[key] = reference(star, key, params, folder)
    return dict(version=version, sha256=sha(star), cases=result)

DEFAULTS = "3000,0.99,10,45000,90000,500,0.01,20000,0.01,10000"


def probe(source, target, harness):
    # Expose the upstream internal probabilities without modifying any calculation.
    text = (source / "SoloFeature_emptyDrops_CR.cpp").read_text()
    marker = "uint32 extraCells=0;"
    if text.count(marker) != 1:
        raise ValueError("Check STAR 2.7.9a source revision")
    text = text.replace(marker, """
        for (const auto& q:pValues)
            cout<<"test "<<q.index<<" "<<q.p<<" "<<q.padj<<"\\n";
        for (auto v:ambProfileLogP) cout<<"log "<<v<<"\\n";
    """ + marker)
    (target / "filter.cpp").write_text(text)
    (target / "SoloFeature.h").write_bytes(harness.read_bytes())
    (target / "serviceFuns.cpp").write_text("")
    exe = target / "reference"
    subprocess.run(["g++", "-std=c++14", "-O1", "-I", source, target / "filter.cpp", "-o", exe],
                   cwd=target, check=True)
    reference_rows = {}
    for key, params in CASES.items():
        with tempfile.TemporaryDirectory() as td:
            folder = Path(td) / "raw"
            data(folder, key)
            counts = (folder / "matrix.mtx").read_text().splitlines()
            selected = sorted({int(r.split()[1]) - 1 for r in counts[3:]})
            payload = (params or DEFAULTS).replace(",", " ") + "\n" + "\n".join(counts[2:]) + "\n"
            proc = subprocess.run([exe], input=payload, capture_output=True, text=True, check=True)
            stats, keep, weights = {}, [], []
            for row in proc.stdout.splitlines():
                fields = row.split()
                if fields[0] == "cell":
                    keep.append(int(fields[1]))
                elif fields[0] == "test":
                    stats[str(selected[int(fields[1])])] = list(map(float, fields[2:]))
                elif fields[0] == "log":
                    weights.append(float(fields[1]))
            reference_rows[key] = dict(selected=keep, tests=stats, log_weights=weights)
    return reference_rows

def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(command, refs, mode):
    if set(refs) != {"probe", "2.7.10a", "2.7.11b"}:
        raise ValueError("Need both original binaries and the 2.7.9a routine")
    matches = {}
    for name, params in CASES.items():
        with tempfile.TemporaryDirectory() as td:
            folder = Path(td)
            data(folder / "raw", name)
            out = folder / "java"
            options = ["--mode", mode, "--raw", "raw", "--out", out]
            if params:
                options.extend(["--parameters", params])
            subprocess.run([*command, "starsolo-tools", "emptydrops", *options], cwd=folder, check=True)
            found = observed(out / "filtered")
            summary, = table(out / "summary.tsv")
            values = {k: int(summary[k]) for k in ("simple", "threshold", "robust", "candidates", "rescued")}
            for version in (("2.7.10a", "2.7.11b") if mode=="standalone" else ()):
                expected = refs[version]["cases"][name]
                for k, value in {**found, **values}.items():
                    if value != expected[k]:
                        raise ValueError(f"{version} {name} {k} mismatch: {str(value)[:320]} vs {str(expected[k])[:320]}")
            if mode == "standalone":
                calls = table(out / "calls.tsv")
                omitted = [r for r in calls if r["call"]=="OMITTED_BY_STAR"]
                if len(omitted) != 1 or "STANDALONE COMPATIBILITY" not in (out/"WARNINGS.md").read_text():
                    raise ValueError("Expected explicit standalone omission")
                matches[name] = dict(**values, barcode_count=len(calls), retained=len(found["barcodes"]),
                                     omitted=omitted[0]["barcode"], matrix_sha256=sha(out/"filtered"/"matrix.mtx"),
                                     barcodes_sha256=sha(out/"filtered"/"barcodes.tsv"), calls_sha256=sha(out/"calls.tsv"))
                continue
            source = refs["probe"][name]
            if [int(b[2:]) for b in found["barcodes"]] != source["selected"]:
                raise ValueError(f"{name} 2.7.9a barcode mismatch")
            calls = table(out / "calls.tsv")
            tests = {str(int(q["column"])-1): [float(q["p_value"]), float(q["adjusted_p"])]
                     for q in calls if q["p_value"] != "NA"}
            if tests != source["tests"]:
                raise ValueError(f"{name} P value mismatch {tests} vs {source['tests']}")
            actual = []
            if tests:
                for r in table(out / "ambient.tsv"):
                    p = float(r["probability"])
                    actual.append(math.log(p) if p else 0.)
            delta = max((abs(x-y) for x,y in zip(actual,source["log_weights"],strict=True)),default=0.)
            if not math.isfinite(delta) or delta > 1e-12:
                raise ValueError(f"{name} ambient profile mismatch")
            matches[name] = dict(**values, barcode_count=len(calls), retained=len(found["barcodes"]),
                                 max_log_weight_error=delta, matrix_sha256=sha(out/"filtered"/"matrix.mtx"),
                                 barcodes_sha256=sha(out/"filtered"/"barcodes.tsv"),
                                 calls_sha256=sha(out/"calls.tsv"))
    return matches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--releases", type=Path, help="2.7.9a, 2.7.10a and 2.7.11b source trees")
    source.add_argument("--reference", type=Path, help="Results from --save-reference on Linux")
    parser.add_argument("--save-reference", type=Path)
    opts = parser.parse_args()
    folder = Path(__file__).resolve().parent / "starsolo_emptydrops"
    versions = json.loads((folder / "versions.json").read_text())["versions"]
    if opts.releases:
        releases = opts.releases.resolve(strict=True)
        for version, files in versions.items():
            for name, pin in files.items():
                if sha(releases / version / name) != pin:
                    raise ValueError(f"Unexpected {version}/{name}")
        refs = {v: original(releases / v / "bin/Linux_x86_64_static/STAR")
                for v in ("2.7.10a", "2.7.11b")}
        with tempfile.TemporaryDirectory() as td:
            refs["probe"] = probe(releases / "2.7.9a/source", Path(td), folder / "probe.cpp")
    else:
        refs = json.loads(opts.reference.read_text())
    for v in ("2.7.10a", "2.7.11b"):
        if refs[v]["sha256"] != versions[v]["bin/Linux_x86_64_static/STAR"] or refs[v]["version"] != v:
            raise ValueError(f"Unexpected {v} reference")
    if opts.save_reference:
        with opts.save_reference.open("x") as file:
            json.dump(refs, file, indent=2)
    cmd = [opts.java, "-jar", opts.jar.resolve(strict=True)]
    report = {mode: compare(cmd, refs, mode) for mode in ("full", "standalone")}
    report.update(status="PASS", jar_sha256=sha(opts.jar), versions_sha256=sha(folder / "versions.json"),
                  original_outputs_sha256=hashlib.sha256(json.dumps(refs, sort_keys=True).encode()).hexdigest(),
                  probability_pairs=sum(len(x["tests"]) for x in refs["probe"].values()),
                  binary_comparisons=2*len(CASES))
    with opts.out.open("x") as file:
        json.dump(report, file, indent=2)
        file.write("\n")


if __name__ == "__main__":
    main()
