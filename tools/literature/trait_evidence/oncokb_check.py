"""Recheck R012, R017 and independent public controls on the analysis host.

No web annotation, credential, or downloaded annotation catalogue is used.
Input workbooks and row-level results must stay in the analyst's workspace.
"""
import argparse
import csv
from collections import Counter
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
from xml.etree import ElementTree as ET
import zipfile

TOOLS = Path(__file__).resolve().parents[1] / "oncokb"
sys.path.insert(0, str(TOOLS))
from r012_tables import FILES, ORIGIN, KEEP
import r017_forward
import r017_prepare
import r017_verify

WORKBOOK = "41588_2026_2661_MOESM4_ESM.xlsx"
URL = ORIGIN + "PMC13447111.1/" + WORKBOOK
DIGEST = "eed8ee39f069ff4240c25a57cb27cbc38281dcea4a0452c06af2445a7eed42a2"
IMPACT = {
    "data_clinical_sample.txt": "e47edd63e97e35013e7c52dd06ce81330c2c9f62d589159ff7367d16d2fee272",
    "data_gene_panel_matrix.txt": "b17131e8dc59be3da4654ce1c8c1ed77dfed26c4f59f2bd84b4aaafec38a8865",
    "data_gene_panel_impact341.txt": "2d089c1305f7964a4f4e7746f2fd9135cbc3fe6ff1cafaf27eb3a55f8af7da0f",
    "data_gene_panel_impact410.txt": "cdb51eeebc0986a3c69bd6410009fe9323669c389432ab0a6846319c13eb34da",
    "data_mutations.txt": "2623a33b3357c017a426cb188a26c11037c4f79c502025b7ab20db5711dbbb3e",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text())


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def check(*args):
    return subprocess.run(args, check=True, stdout=subprocess.PIPE).stdout


def fetch(inputs, name, url, expected, download):
    target = inputs / name
    if not target.is_file():
        if not download:
            raise FileNotFoundError(name)
        with urllib.request.urlopen(url, timeout=120) as src:
            data = src.read()
        assert hashlib.sha256(data).hexdigest() == expected, name
        with target.open("xb") as f:
            f.write(data)
    assert sha(target) == expected, name


def study_sites(book):
    assert sha(book) == DIGEST
    with zipfile.ZipFile(book) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet3.xml"))
    rows = []
    for i, row in enumerate(sheet.findall(".//{*}sheetData/{*}row"), 1):
        cells = row.findall("{*}c")
        assert [c.attrib["r"] for c in cells] == [f"{col}{i}" for col in "ABC"]
        assert all(c.get("t") == "s" for c in cells)
        rows.append([strings[int(c.findtext("{*}v"))] for c in cells])
    assert rows.pop(0) == ["Gene", "Variant", "OncoKB classification"]
    all_sites = {(g, p) for g, p, label in rows}
    filtered = {(g, p) for g, p, label in rows if label in KEEP}
    labels = Counter(label for g, p, label in rows)
    assert labels == {"Likely Oncogenic": 1801, "Oncogenic": 622, "Resistance": 55}
    assert len(all_sites) == 2316 and len(filtered) == 2270
    details = dict(source=URL, sha256=DIGEST, labels=labels, rows=len(rows),
                   genes=len({g for g, p in all_sites}), unique_keys=len(all_sites),
                   two_label_keys=len(filtered), resistance_only=len(all_sites - filtered))
    return details, {"all_sites": all_sites, "two_labels": filtered}


def prepare(inputs, stage, download):
    for name, (folder, digest) in FILES.items():
        fetch(inputs, name, ORIGIN + folder + "/" + name, digest, download)
    fetch(inputs, WORKBOOK, URL, DIGEST, download)
    for name, (url, digest) in r017_prepare.SOURCES.items():
        fetch(inputs, name, url, digest, download)
        shutil.copyfile(inputs / name, stage / name)
    for name, digest in IMPACT.items():
        base = r017_forward.PANEL if name.startswith("data_gene_panel_impact") else r017_forward.STUDY
        target = inputs / "impact-source"
        target.mkdir(exist_ok=True)
        if not (target / name).is_file() and download:
            url, oid, _ = r017_forward.href(base + name)
            assert oid == digest
            fetch(target, name, url, digest, True)
        assert sha(target / name) == digest, name
    shutil.copytree(inputs / "impact-source", stage / "impact-source",
                    ignore=lambda folder, names: set(names) - IMPACT.keys())
    # The original input reader normally queries DataHub even for cached files.
    # Only replace URL resolution. A preverified local file is required here.
    def cached(path):
        source = stage / "impact-source" / Path(path).name
        return None, IMPACT[source.name], source.stat().st_size

    r017_prepare.prepare(stage)
    original = r017_forward.href
    try:
        r017_forward.href = cached
        r017_forward.prepare(stage)
    finally:
        r017_forward.href = original
    result = json.loads(check(sys.executable, "-B", TOOLS / "r012_tables.py", inputs,
                              "--export-private", stage / "specimens"))
    check("Rscript", "--vanilla", TOOLS / "r012_metafor.R", inputs / next(iter(FILES)),
          stage / "meta.json")
    shutil.copyfile(inputs / "Table_1.xlsx", stage / "cup-Table_1.xlsx")
    shutil.copyfile(stage / "specimens/cup-positive-protein.tsv", stage / "cup-positive-protein.tsv")
    check(sys.executable, "-B", TOOLS / "r017_cup.py", stage)
    for operation in ("published", "original", "matrix_transport"):
        check("Rscript", "--vanilla", TOOLS / f"r017_{operation}.R", stage)
    for mode in ("forward", "forward-cup"):
        check("Rscript", "--vanilla", TOOLS / "r017_forward.R", stage, mode)
    alterations = result["R012"]["cohort_comparisons"]["alterations"]
    assert alterations["cohort_sign_label_matches"] == result["R012"]["gene_rows"] == 4757
    assert alterations["bh_partitions"] == 272 and alterations["partitioned_bh"]["max_abs"] < 1e-12
    r = read(stage / "meta.json")
    for group, n, atol in (("alterations", 4757, 1e-10), ("burden", 125, 4e-5)):
        assert r[group]["published_rows"] == n and r[group]["metafor_fixed_effect_fits"] == 32
        for field in ("base_R_max_abs_effect", "base_R_max_abs_p", "base_R_max_abs_bh",
                      "metafor_max_abs_effect", "metafor_max_abs_p"):
            assert r[group][field] < atol, (group, field)
    summary, sites = study_sites(inputs / WORKBOOK)
    for name, keys in sites.items():
        root = stage / name
        src = root / "forward"
        shutil.copytree(stage / "forward", src, ignore=shutil.ignore_patterns("catalogue.tsv"))
        shutil.copyfile(stage / "gam_utils.r", root / "gam_utils.r")
        with (src / "catalogue.tsv").open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["gene", "mut"])
            writer.writerows(sorted(keys))
        check("Rscript", "--vanilla", TOOLS / "r017_forward.R", root, "forward")
    published = read(stage / "published-comparison.json")
    assert published["all_published_panel_positive_sums_matched"] and published["panel_count"] == 113
    assert published["total_cells_both_classes"] == 84299224
    assert published["MSK468_cross_release_mismatches"] == 0
    assert published["final_cohort_samples"] == 74136
    return dict(table_checks=result, r_check=read(stage / "meta.json"),
                released_matrices=published, table_3=summary)


def compare_catalogue(stage, jar, name):
    """Compare to the paper's filter operations, changing only the site list."""
    root = stage / name
    target = root / "genie"
    command = ["java", "-Xmx1800m", "-jar", jar, "oncokb", "genie-matrix"]
    for key in ("maf", "genes", "samples", "panels", "catalogue"):
        command.extend(["--" + key, root / "forward" / (key + ".tsv")])
    check(*command, "--out", target, "--no-log", "--no-config")
    reference = root / "oracle-forward"
    tmb = r017_verify.compare(target / "tmb.tsv", reference / "tmb.tsv", False)
    assert tmb["rows"] == 8057
    results = {}
    panels = sorted(target.glob("panel-*"))
    assert [p.name for p in panels] == ["panel-001", "panel-002"]
    for panel in panels:
        for kind in ("missense", "truncating"):
            label = panel.name + "-" + kind
            results[label] = r017_verify.compare(panel / (kind + ".tsv"), reference / (label + ".tsv"), True)
    cells = sum(v["values"] for v in results.values())
    assert cells == 6324806
    totals = {kind: sum(v["totals"][0] for key, v in results.items() if key.endswith(kind))
              for kind in ("missense", "truncating")}
    return dict(panels=results, tmb=tmb, cells=cells, positives=totals)


def delta(stage):
    # Changing the lookup can change the hotspot-first sample order.
    # Align the two scenarios by sample ID before comparing cell counts.
    def matrix(panel, kind, mode):
        path = stage / mode / "genie" / panel / (kind + ".tsv")
        stream = r017_verify.rows(path)
        columns = next(stream)
        data = {row[0]: "".join(row[1:]) for row in stream}
        return columns, data

    changed = affected = count = 0
    for panel in ("panel-001", "panel-002"):
        for kind in ("missense", "truncating"):
            x, full = matrix(panel, kind, "all_sites")
            y, limited = matrix(panel, kind, "two_labels")
            assert x == y and full.keys() == limited.keys()
            if kind == "truncating":
                assert full == limited
                continue
            count += len(full)
            for sample, row in full.items():
                if row != limited[sample]:
                    affected += 1
                    for a, b in zip(row, limited[sample], strict=True):
                        assert a >= b
                        changed += a != b
    assert count == 8057
    return dict(samples=count, changed_hotspot_cells=changed,
                samples_with_changed_hotspots=affected, changed_truncating_cells=0)


def diagnostics(stage, jar):
    bad = stage / "bad.tsv"
    bad.write_text("sample\tannotation\nS1\tvalue\n")
    checks = [
        ("select-annotated", ["--input", stage / "absent.tsv"], 3),
        ("select-annotated", ["--input", bad], 2),
        ("genie-matrix", [], 3),
        ("annotate-original", ["--instance", "demo", "--input", stage / "absent.tsv",
                               "--annotator", stage / "absent-annotator"], 3),
    ]
    results = []
    for i, (cmd, argv, expected) in enumerate(checks):
        out = stage / f"check-{i}"
        run = subprocess.run(["java", "-jar", jar, "oncokb", cmd, *argv, "--out", out,
                              "--no-config", "--no-log"], capture_output=True)
        assert run.returncode == expected, (cmd, expected, run.returncode)
        assert (out / "WARNINGS.md").is_file() and (out / "analysis-status.json").is_file()
        status = read(out / "analysis-status.json")
        assert status["exit_code"] == expected
        assert ("SKIP3" if expected == 3 else "FAIL2") in (out / "WARNINGS.md").read_text()
        assert not any((out / f).exists() for f in ("selected.tsv", "annotated.tsv", "panels.tsv"))
        results.append(dict(command=cmd, condition="malformed" if expected == 2 else "missing", code=expected))
    return results


def compare(stage, jar):
    checks = diagnostics(stage, jar)
    select = json.loads(check(sys.executable, "-B", TOOLS / "r012_package.py",
                              jar, stage / "specimens", stage / "burdens"))
    assert select["cases"]["literal_table"]["observed_driver_events"] == 179
    r017_verify.run(stage, jar, "qualified")
    matrices = read(stage / "validation-qualified.json")
    assert matrices["package_sha256"] == select["jar_sha256"] == sha(jar)
    for mode in ("forward", "forward-cup"):
        result = matrices["comparisons"][mode]
        assert result["metadata_samples_without_a_maf_record"] == 666
        assert sum(result["panel-%03d-%s" % (p, k)]["values"]
                   for p in (1, 2) for k in ("missense", "truncating")) == 6324806
    sites = {name: compare_catalogue(stage, jar, name) for name in ("all_sites", "two_labels")}
    sites["difference"] = delta(stage)
    assert (sites["all_sites"]["positives"]["missense"] - sites["two_labels"]["positives"]["missense"]
            == sites["difference"]["changed_hotspot_cells"])
    assert sites["difference"]["changed_hotspot_cells"] == sites["difference"]["samples_with_changed_hotspots"] == 18
    assert sites["all_sites"]["positives"] == dict(missense=8023, truncating=15649)
    return dict(jar_sha256=sha(jar), checker_sha256=sha(Path(__file__)),
                diagnostics=checks, export_checks=select,
                matrix_checks=matrices, site_checks=sites)


def preflight():
    for program in ("java", "Rscript", "/usr/bin/Rscript"):
        if not shutil.which(program):
            raise FileNotFoundError(program)
    cmd = 'cat(setdiff(c("readxl","metafor","jsonlite","reshape2"),rownames(installed.packages())))'
    missing = check("Rscript", "--vanilla", "-e", cmd).decode().split()
    if missing:
        raise FileNotFoundError("R packages " + ", ".join(missing))


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--download", action="store_true", help="Fetch missing public papers, data and sources")
    args = parser.parse_args()
    jar, stage, inputs = (path.resolve() for path in (args.jar, args.out, args.inputs))
    os.umask(0o077)
    if not jar.is_file():
        raise FileNotFoundError("packaged --jar")
    if args.download:
        inputs.mkdir(parents=True, exist_ok=True)
    if not inputs.is_dir():
        raise FileNotFoundError("--inputs directory (or specify --download)")
    preflight()
    stage.mkdir(parents=True, exist_ok=False)
    report = prepare(inputs, stage, args.download)
    report.update(compare(stage, jar))
    save(stage / "comparison.json", report)
    print("Passed. Aggregate checks are in comparison.json. Keep all detailed outputs private.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, urllib.error.URLError, TimeoutError) as exc:
        missing = (exc.filename or str(exc)) if isinstance(exc, FileNotFoundError) else "public download"
        print(f"SKIP3. Missing {missing}. Restore the inputs or install the required runtime if permitted. "
              "Retry in a fresh directory.", file=sys.stderr)
        raise SystemExit(3)
    except Exception:
        print("FAIL2. Reject partial outputs. Check input hashes, column names, R package versions and "
              "available memory before retrying in a fresh directory.", file=sys.stderr)
        raise
