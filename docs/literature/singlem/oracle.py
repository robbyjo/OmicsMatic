# SPDX-License-Identifier: GPL-3.0-or-later
"""Check SingleM 0.18.0 binning statistics on prepared coverage data only."""
import ast
import csv
import gzip
import hashlib
import io
import logging
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np


WHEEL_SHA256 = "345cc5dcd1312a80612843306cf95c2e81ee3188ea30c033a0c67bad979b9b05"
DOMAINS = ("d__Archaea", "d__Bacteria")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


class Package:
    def __init__(self, marker, domains):
        self.marker = marker
        self.domains = [d.removeprefix("d__") for d in domains]

    def graftm_package_basename(self):
        return self.marker

    def target_domains(self):
        return self.domains


class Table(list):
    """Only the add(records) interface is needed by exclude_off_target_hits."""
    add = list.extend


def original(wheel):
    data = wheel.read_bytes()
    require(digest(data) == WHEEL_SHA256, "Use the original singlem-0.18.0-py3-none-any.whl from PyPI")
    logger = logging.Logger("singlem-filter")
    logger.addHandler(logging.NullHandler())
    scope = {"np": np, "sys": sys, "OtuTable": Table, "logging": logger,
             "OTU_TABLE_OUTPUT_FORMAT": "standard", "ARCHIVE_TABLE_OUTPUT_FORMAT": "archive"}
    # Compile selected definitions unchanged, excluding unrelated imports and command execution.
    targets = {
        "singlem/condense.py": ["_tmean"],
        "singlem/otu_table_collection.py": ["OtuTableCollection.exclude_off_target_hits"],
        "singlem/appraiser.py": ["AppraisalBuildingBlock", "Appraiser.print_appraisal"],
    }
    hashes = {}
    with ZipFile(io.BytesIO(data)) as archive:
        for filename, names in targets.items():
            text = archive.read(filename)
            hashes[filename] = digest(text)
            source = ast.parse(text, filename)
            for name in names:
                node = source
                for part in name.split("."):
                    node, = [child for child in node.body if getattr(child, "name", None) == part]
                exec(compile(ast.Module([node], type_ignores=[]), filename, "exec"), scope)
    return SimpleNamespace(block=scope["AppraisalBuildingBlock"], filter=scope["exclude_off_target_hits"],
                           report=scope["print_appraisal"], hashes=hashes)


def read_panel(path):
    panel = {}
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(next(rows) == ["marker", "domain"], "Incorrect panel header")
        for name, domain in rows:
            targets = panel.setdefault(name, [])
            require(name.strip() and domain in DOMAINS and domain not in targets, "Invalid marker/domain pair")
            targets.append(domain)
    require(all(any(d in ds for ds in panel.values()) for d in DOMAINS), "Both target domains are required")
    return panel


def reference(api, panel, rows):
    packages = [Package(m, ds) for m, ds in panel.items()]
    records = [SimpleNamespace(sample_name=s, marker=m, taxonomy=t, coverage=float(v), status=status)
               for s, m, t, v, status in rows]
    retained = api.filter(records, packages)
    # Only the post-matching labels are supplied. The original report consumes binned samples
    # in their first-hit order followed by the remaining eligible samples.
    by_sample = {}
    for r in retained:
        if r.status == "binned":
            by_sample.setdefault(r.sample_name, [])
    for r in retained:
        by_sample.setdefault(r.sample_name, []).append(r)
    results = []
    for sample, group in by_sample.items():
        blocks = {key: api.block(packages) for key in ("binned", "not_found")}
        for r in group:
            blocks[r.status].add_otu(r)
        results.append(SimpleNamespace(metagenome_sample_name=sample,
                                       num_binned=blocks["binned"].est_num_found(),
                                       num_not_found=blocks["not_found"].est_num_found()))
    stream = io.StringIO()
    api.report(None, SimpleNamespace(appraisal_results=results), packages, doing_binning=True, output_io=stream)
    defined = {d: sum(r.num_binned[d] + r.num_not_found[d] > 0 for r in results) for d in DOMAINS}
    unclassified = sum(r.taxonomy in ("", "Root", "Root; ") for r in records)
    metrics = dict(markers=len(panel), marker_domain_pairs=sum(map(len, panel.values())),
                   archaea_markers=sum(DOMAINS[0] in p for p in panel.values()),
                   bacteria_markers=sum(DOMAINS[1] in p for p in panel.values()),
                   input_rows=len(rows), unclassified_rows=unclassified,
                   off_target_rows=len(records) - len(retained) - unclassified,
                   retained_rows=len(retained), binned_rows=sum(r.status == "binned" for r in retained),
                   not_found_rows=sum(r.status == "not_found" for r in retained),
                   samples=len(results), positive_samples=sum(any(r.num_binned.values()) or
                                                             any(r.num_not_found.values()) for r in results),
                   zero_denominators=2 * len(results) - sum(defined.values()),
                   archaea_percent_samples=defined[DOMAINS[0]], bacteria_percent_samples=defined[DOMAINS[1]])
    return stream.getvalue().encode("utf8"), metrics


def check_case(java, jar, api, tmp, case, panel, rows):
    folder = tmp / case
    folder.mkdir()
    markers, counts, dest = folder / "markers.tsv", folder / "counts.tsv", folder / "out"
    markers.write_bytes(("marker\tdomain\n" + "".join(f"{m}\t{d}\n" for m, ds in panel.items() for d in ds)).encode())
    counts.write_bytes(("sample\tmarker\ttaxonomy\tcoverage\tstatus\n"
                        + "".join("\t".join(row) + "\n" for row in rows)).encode())
    expected, metrics = reference(api, panel, rows)
    p = subprocess.run([java, "-jar", jar, "singlem", "appraise", "--markers", markers,
                        "--counts", counts, "--out", dest], cwd=folder, capture_output=True, timeout=120)
    require(p.returncode == 0, f"{case} exit {p.returncode}. {p.stderr[-1000:].decode(errors='replace')}")
    actual = (dest / "appraisal.tsv").read_bytes()
    if actual != expected:
        for i, (left, right) in enumerate(zip(expected.splitlines(), actual.splitlines()), 1):
            require(left == right, f"{case} line {i}. Expected {left!r}, observed {right!r}")
        raise ValueError(f"{case} appraisal length or line endings differ")
    with (dest / "summary.tsv").open(encoding="utf8", newline="") as stream:
        summary = csv.reader(stream, delimiter="\t")
        require(next(summary) == ["metric", "value"], f"{case} summary header")
        pairs = [(key, int(value)) for key, value in summary]
    require(len(pairs) == len(metrics) and dict(pairs) == metrics, f"{case} summary differs. {pairs}")
    return dict(metrics=metrics, rows=len(expected.splitlines()) - 1,
                markers_sha256=digest(markers.read_bytes()), counts_sha256=digest(counts.read_bytes()),
                original_sha256=digest(expected), java_sha256=digest(actual))


def generated_panel(n):
    # Synthetic names and target memberships. No reference data are inferred from them.
    return {f"m{i}": [d for j, d in enumerate(DOMAINS) if i % 3 != j] for i in range(n)}


def generated_counts(panel):
    # Include repeated measurements, omitted markers and different outliers in each category.
    rows = []
    for i, (marker, domains) in enumerate(panel.items()):
        if i % 11 == 0:
            continue
        for d in domains:
            tax = f"Root; {d}; p__example"
            rows.append(("late", marker, tax, str((i * 5) % 23 + 0.125), "not_found"))
            rows.append(("first", marker, tax, str(900 if i % 13 == 0 else i % 7 + 1), "binned"))
            if i % 3:
                rows.append(("first", marker, tax, "1.75", "binned"))
            rows.append(("first", marker, tax, str((i + 1) % 9), "not_found"))
    return rows


def check(java, jar, wheel, markers, tmp):
    """Return JSON-compatible comparisons. Use an existing empty scratch directory."""
    java, jar, wheel, tmp = (Path(x).resolve(strict=True) for x in (java, jar, wheel, tmp))
    require(tmp.is_dir() and not any(tmp.iterdir()), "Provide an empty comparison directory")
    api = original(wheel)
    single = {"a": [DOMAINS[0]], "b": [DOMAINS[1]]}
    archaea, bacteria = ("Root; " + d for d in DOMAINS)
    cases = {}

    def run(name, panel, rows):
        cases[name] = check_case(java, jar, api, tmp, name, panel, rows)

    run("empty", single, [])
    run("filtered", single, [("x", "a", tax, "5", "binned") for tax in
                             ("", "Root", "Root; ", bacteria, "Root; d__Eukaryota")])
    run("rounded_zero", single, [("x", "a", archaea, "0.5", status) for status in ("not_found", "binned")])
    run("rounding", single, [
        ("only missing", "a", archaea, "2.5", "not_found"),
        ("B", "b", bacteria, "13", "not_found"), ("A", "b", bacteria, "1.25", "binned"),
        ("A", "b", bacteria, "2.25", "binned"), ("A", "a", archaea, "1", "binned"),
        ("A", "a", archaea, "15", "not_found"), ("B", "b", bacteria, "3", "binned"),
        ("B", "a", archaea, "1", "binned"), ("B", "a", archaea, "7", "not_found"),
        ("blank", "b", bacteria, "0", "not_found"), ("dropped", "b", archaea, "20", "binned")])
    eight = {f"m{i}": DOMAINS for i in range(8)}
    run("pairwise", eight, [("S", m, bacteria, "1e16" if m == "m0" else "1", "binned") for m in eight])
    large = {f"m{i}": DOMAINS for i in range(165)}
    run("recursive", large, generated_counts(large))
    supplied = Path(markers) if markers is not None else None
    panel = read_panel(supplied) if supplied else generated_panel(59)
    run("panel", panel, generated_counts(panel))
    if len(panel) != 59:
        extra = generated_panel(59)
        run("synthetic_59", extra, generated_counts(extra))
    return dict(status="verified", singlem="0.18.0", wheel_sha256=WHEEL_SHA256,
                source_sha256=api.hashes, python=sys.version.split()[0], numpy=np.__version__,
                supplied_markers_sha256=digest(supplied.read_bytes()) if supplied else None,
                coverage="synthetic prepared counts", cases=cases,
                compared_rows=sum(result["rows"] for result in cases.values()))
