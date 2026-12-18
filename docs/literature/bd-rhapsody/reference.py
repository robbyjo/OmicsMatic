# SPDX-License-Identifier: GPL-3.0-or-later
"""Reference checks on the pinned BD 4.0 donor demo and GEO WTA 1.9.1 tables.

Only the original sample tag calls are used to reconstruct the reference splits.
Agreement here gives no information about the accuracy of new tag predictions.
"""

import csv
import gzip
import hashlib
import io
import math
import statistics
from collections import Counter
from fractions import Fraction
from pathlib import Path
from zipfile import ZipFile

PREFIX = "SampleMultiplexDemo/SampleMultiplexDemo_"
LEGACY = "GSM7744280_PBMC_WTA-ST"
MEX = ("matrix.mtx", "barcodes.tsv", "features.tsv")
POOLED = "All_Cells"
OTHER = "Multiplet_and_Undetermined"
CELL_COLUMNS = "cell tag sample molecules detected mitochondrial percent_mt decision".split()
METRIC_COLUMNS = "group cells molecules mean_molecules median_molecules mean_detected median_detected targets".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _originals(inputs):
    with ZipFile(inputs / "SampleMultiplexDemo.zip") as demo:
        data = {
            "calls.csv": demo.read(PREFIX + "Sample_Tag_Calls.csv"),
            "reads.csv": demo.read(PREFIX + "Sample_Tag_ReadsPerCell.csv"),
        }
        with ZipFile(io.BytesIO(demo.read(PREFIX + "RSEC_MolsPerCell_MEX.zip"))) as mex:
            for name in MEX:
                data["mex/" + name + ".gz"] = mex.read(name + ".gz")
    return data


def prepare(inputs: Path, folder: Path):
    """Copy only the approved inputs to a new location inside the caller's scratch directory."""
    data = _originals(inputs)
    (folder / "mex").mkdir()
    for name, payload in data.items():
        with (folder / name).open("xb") as out:
            out.write(payload)


def _vendor_csv(data):
    return csv.DictReader(line for line in data.decode("utf-8-sig").splitlines()
                          if line and not line.startswith("#"))


def _tags(data):
    labels = {}
    for row in _vendor_csv(data):
        cell = row["Cell_Index"]
        require(cell and cell not in labels, "Duplicate or absent cell index in BD tag calls")
        labels[cell] = (row["Sample_Tag"], row["Sample_Name"])
    return labels


def _dense(inputs):
    counts = {}
    with gzip.open(inputs / (LEGACY + "_RSEC_MolsPerCell.csv.gz"), "rt", encoding="utf-8-sig") as handle:
        rows = csv.reader(line for line in handle if line.strip() and not line.startswith("#"))
        header = next(rows, [])
        require(header and header[0] == "Cell_Index", "Missing WTA cell index header")
        genes = header[1:]
        require(all(genes) and len(genes) == len(set(genes)), "Invalid WTA genes")
        for row in rows:
            require(len(row) == len(header) and row[0] and row[0] not in counts, "Invalid WTA cell row")
            nonzero = {gene: int(n) for gene, n in zip(genes, row[1:]) if n != "0"}
            require(all(x > 0 for x in nonzero.values()), "Invalid WTA counts")
            counts[row[0]] = nonzero
    return genes, counts


def _mex(read):
    """Reconstruct sparse maps by barcode and gene, independent of coordinate order."""
    cells = read("barcodes.tsv").splitlines()
    features = [line.split("\t") for line in read("features.tsv").splitlines()]
    require(all(len(r) == 3 and r[0] == r[1] and r[2] == "Gene Expression" for r in features),
            "Unexpected gene IDs or feature types")
    genes = [r[1] for r in features]
    for names in (cells, genes):
        require(names and all(names) and len(names) == len(set(names)), "Empty or repeated MEX IDs")
    data = {cell: {} for cell in cells}
    lines = io.StringIO(read("matrix.mtx"))
    require(lines.readline().strip() == "%%MatrixMarket matrix coordinate integer general",
            "Expected integer coordinate matrix")
    entries = (s for s in lines if s.strip() and not s.startswith("%"))
    n, m, size = map(int, next(entries, "").split())
    require((n, m) == (len(genes), len(cells)), "MEX dimension mismatch")
    count = 0
    for row in entries:
        i, j, value = map(int, row.split())
        require(1 <= i <= n and 1 <= j <= m and value > 0, "Invalid MEX entry")
        column = data[cells[j - 1]]
        gene = genes[i - 1]
        require(gene not in column, "Repeated MEX coordinate")
        column[gene] = value
        count += 1
    require(count == size, "MEX entry count mismatch")
    return genes, data


def _vendor_mex(payload):
    with ZipFile(io.BytesIO(payload)) as archive:
        return _mex(lambda name: gzip.decompress(archive.read(name + ".gz")).decode("utf-8"))


def _summary(counts):
    molecules = [sum(row.values()) for row in counts.values()]
    detected = [len(row) for row in counts.values()]
    return dict(cells=len(counts), molecules=sum(molecules), nonzero=sum(detected),
                mean_molecules=statistics.mean(molecules), median_molecules=statistics.median(molecules),
                mean_detected=statistics.mean(detected), median_detected=statistics.median(detected),
                targets=len({gene for row in counts.values() for gene in row}))


def _match(actual, expected, label, rounded=False):
    tolerance = 0.005000001 if rounded else 1e-10
    require(math.isclose(float(actual), expected, rel_tol=0, abs_tol=tolerance),
            f"Mismatch in {label}, found {actual}, expected {expected}")


def _check_vendor_summary(payload, expected, group):
    # The pooled reads-and-molecules section also includes non-putative cells.
    lines = payload.decode("utf-8-sig").splitlines()
    start = lines.index("#Cells#") + 1
    row = next(csv.DictReader(lines[start:]))
    require(row["Bioproduct_Type"] == "mRNA", "Unexpected BD bioproduct type")
    fields = dict(cells="Putative_Cell_Count", mean_molecules="Mean_Molecules_per_Cell",
                  median_molecules="Median_Molecules_per_Cell", mean_detected="Mean_Bioproducts_per_Cell",
                  median_detected="Median_Bioproducts_per_Cell", targets="Total_Bioproducts_Detected")
    for key, field in fields.items():
        _match(row[field], expected[key], group + " " + field, rounded=True)
    if group != POOLED:
        start = lines.index("#Reads and Molecules#") + 1
        reported = next(csv.DictReader(lines[start:]))
        _match(reported["Total_RSEC_Molecules"], expected["molecules"], group + " RSEC molecules")
    return {field: row[field] for field in fields.values()}


def _groups(counts, labels):
    require(labels.keys() == counts.keys(), "Mismatched tag calls and pooled cell IDs")
    groups = {POOLED: counts}
    for cell, values in counts.items():
        tag = labels[cell][0]
        group = OTHER if tag in ("Multiplet", "Undetermined") else tag
        groups.setdefault(group, {})[cell] = values
    return groups


def _check_vendor_splits(inputs, genes, labels, groups, summaries):
    report = {}
    with ZipFile(inputs / "SampleMultiplexDemo.zip") as archive:
        tags = Counter(tag for tag, _ in labels.values())
        for row in _vendor_csv(archive.read(PREFIX + "Sample_Tag_Metrics.csv")):
            tag = row["Sample_Tag"]
            n = len(labels) if tag == "All_Tags" else tags[tag]
            _match(row["Cells_Called"], n, tag + " cells")
            _match(row["Pct_of_Putative_Cells_Called"], 100 * n / len(labels), tag + " percent", rounded=True)
        for group, values in groups.items():
            if group == POOLED:
                summary = archive.read(PREFIX + "Metrics_Summary.csv")
            else:
                with ZipFile(io.BytesIO(archive.read(PREFIX + group + ".zip"))) as split:
                    stem = "SampleMultiplexDemo_" + group + "_"
                    names, matrix = _vendor_mex(split.read(stem + "RSEC_MolsPerCell_MEX.zip"))
                    # Native splits keep all rows. The vendor removes exactly the undetected genes.
                    require(set(names) == {gene for row in values.values() for gene in row},
                            f"{group} vendor feature set differs from the detected genes")
                    require(matrix == values, f"{group} vendor split differs from pooled counts")
                    summary = split.read(stem + "Metrics_Summary.csv")
            report[group] = {
                "cells_section": _check_vendor_summary(summary, summaries[group], group),
                "omitted_zero_rows": len(genes) - summaries[group]["targets"],
            }
    return report


def _java_table(path, header, keys):
    with path.open(encoding="utf-8", newline="") as src:
        rows = csv.DictReader(src, delimiter="\t")
        require(rows.fieldnames == header, f"Unexpected {path.name} columns")
        seen = set()
        for row in rows:
            key = row[header[0]]
            require(None not in row and None not in row.values() and key in keys and key not in seen,
                    f"Unexpected row or repeated key in {path.name}")
            seen.add(key)
            yield key, row
        require(seen == keys, f"Missing rows in {path.name}")


def _compare(folder, genes, counts, labels, groups, summaries):
    total_mt = 0
    has_mt = any(g.startswith("MT-") for g in genes)
    for cell, rec in _java_table(folder / "cells.tsv", CELL_COLUMNS, counts.keys()):
        expected = counts[cell]
        require((rec["tag"], rec["sample"]) == labels[cell], f"Tag or name mismatch for cell {cell}")
        total = sum(expected.values())
        mt = sum(n for gene, n in expected.items() if gene.startswith("MT-"))
        total_mt += mt
        require((int(rec["molecules"]), int(rec["detected"]), int(rec["mitochondrial"]))
                == (total, len(expected), mt), f"Incorrect cellular metrics for cell {cell}")
        if total and has_mt:
            _match(rec["percent_mt"], 100 * mt / total, f"percent_mt of cell {cell}")
        else:
            require(rec["percent_mt"] == "NA", "No mitochondrial fraction without depth and MT- annotations")
        require(rec["decision"] == "keep", f"Unexpected filtering for cell {cell}")

    for group, rec in _java_table(folder / "metrics.tsv", METRIC_COLUMNS, groups.keys()):
        for key in METRIC_COLUMNS[1:]:
            _match(rec[key], summaries[group][key], group + " " + key)

    files = [folder / "cells.tsv", folder / "metrics.tsv"]
    dirs = folder / "groups"
    require({p.name for p in dirs.iterdir()} == set(groups) - {POOLED}, "Wrong tag split directories")
    for name, expected in groups.items():
        if name == POOLED:
            continue
        path = dirs / name
        actual_genes, actual = _mex(lambda f: (path / f).read_text(encoding="utf-8"))
        require(actual_genes == genes and list(actual) == list(expected), f"{name} order or labels changed")
        require(actual == expected, f"{name} gene-by-cell counts differ")
        files.extend(path / f for f in MEX)
    hashes = {f.relative_to(folder).as_posix(): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    return dict(features=len(genes), mitochondrial=total_mt, tags=dict(Counter(t for t, _ in labels.values())),
                groups=summaries, files_sha256=hashes)


def _calibrate(reads, tags):
    # Fit the centered least-squares trend with exact fractions. No reference
    # assignment participates in estimation or selection of passing tags.
    peaks = {t: [] for t in tags}
    noise = Counter()
    points = []
    for values in reads.values():
        depth = sum(values.values())
        for t, v in values.items():
            if 4 * v > 3 * depth:
                peaks[t].append(v)
                noise.update({other: x for other, x in values.items() if other != t})
                points.append((depth, depth - v))
    thresholds = {t: min(counts, default=None) for t, counts in peaks.items()}
    if not points:
        return thresholds, peaks, noise, points, Fraction(0), Fraction(0), "unavailable"
    mean_x, mean_y = (Fraction(sum(series), len(points)) for series in zip(*points))
    variance = sum((x - mean_x) ** 2 for x, _ in points)
    if variance == 0:
        return thresholds, peaks, noise, points, Fraction(0), mean_y, "constant_depth"
    slope = sum((x - mean_x) * (y - mean_y) for x, y in points) / variance
    return thresholds, peaks, noise, points, slope, mean_y - slope * mean_x, "ols"


def _diagnostic(payload, folder, labels):
    records = _vendor_csv(payload)
    columns = records.fieldnames[1:]
    tags = [column.removesuffix("_Read_Count") for column in columns]
    reads = {}
    for row in records:
        cell = row["cell"]
        require(cell not in reads, "Duplicate cell in BD tag read table")
        reads[cell] = {t: int(row[c]) for t, c in zip(tags, columns)}
    require(reads.keys() == labels.keys(), "Missing BD tag reads or calls")
    thresholds, peaks, noise, points, slope, intercept, mode = _calibrate(reads, tags)
    total_noise = sum(noise.values())
    weights = {t: Fraction(noise[t], total_noise) if total_noise else Fraction(0) for t in tags}

    model = folder / "tag-model.tsv"
    model_columns = ("tag high_quality_singlets minimum_reads noise_reads noise_fraction total_noise "
                     "fit_singlets noise_slope noise_intercept fit_mode").split()
    for tag, rec in _java_table(model, model_columns, set(tags)):
        require(rec["fit_mode"] == mode, "Wrong tag model fit mode")
        require(rec["minimum_reads"] == (str(thresholds[tag]) if peaks[tag] else ""),
                f"Wrong threshold for {tag}")
        for key, expected in dict(high_quality_singlets=len(peaks[tag]), noise_reads=noise[tag],
                                  noise_fraction=weights[tag], total_noise=total_noise,
                                  fit_singlets=len(points), noise_slope=slope, noise_intercept=intercept).items():
            _match(rec[key], expected, f"{tag} {key}")

    predictions = folder / "tag-predictions.tsv"
    columns = ("cell total_reads top_tags top_reads high_quality raw_off_top expected_noise "
               "off_top_residual passing_tags prediction").split() + [t + "_residual" for t in tags]
    calls = {}
    bounded = 0
    for cell, rec in _java_table(predictions, columns, reads.keys()):
        counts = reads[cell]
        depth = sum(counts.values())
        top = max(counts.values())
        best = [t for t in tags if top and counts[t] == top]
        unbounded = slope * depth + intercept
        estimate = min(depth, max(0, unbounded))
        bounded += estimate != unbounded
        for key, expected in dict(total_reads=depth, top_reads=top, raw_off_top=depth - top,
                                  expected_noise=estimate, off_top_residual=depth - top - estimate).items():
            _match(rec[key], expected, f"{cell} {key}")
        passing = []
        for t in tags:
            corrected = counts[t] - weights[t] * estimate
            _match(rec[t + "_residual"], corrected, f"{cell} {t} corrected count")
            if thresholds[t] is not None and corrected > thresholds[t]:
                passing.append(t)
        calls[cell] = "Undetermined" if not passing else passing[0] if len(passing) == 1 else "Multiplet"
        require(rec["top_tags"] == ",".join(best) and rec["high_quality"] == str(4 * top > 3 * depth).lower()
                and rec["passing_tags"] == ",".join(passing) and rec["prediction"] == calls[cell],
                f"Prediction diagnostics disagree for cell {cell}")

    confusion = {}
    matches = 0
    for cell, prediction in calls.items():
        supplied = labels[cell][0]
        confusion.setdefault(supplied, Counter())[prediction] += 1
        matches += prediction == supplied
    return dict(cells=len(calls), matches=matches, differences=len(calls) - matches,
                predicted=dict(Counter(calls.values())), confusion={k: dict(v) for k, v in confusion.items()},
                fit_singlets=len(points), fit_mode=mode, slope=float(slope), intercept=float(intercept),
                total_noise=total_noise, bounded=bounded, thresholds=thresholds,
                files_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (model, predictions)})


def verify(inputs: Path, folder: Path, demo: Path, legacy: Path):
    """Check every label, matrix entry and cell summary on each control."""
    for name, data in _originals(inputs).items():
        require((folder / name).read_bytes() == data, f"Modified input {name}")
    with ZipFile(inputs / "SampleMultiplexDemo.zip") as archive:
        genes, counts = _vendor_mex(archive.read(PREFIX + "RSEC_MolsPerCell_MEX.zip"))
        labels = _tags(archive.read(PREFIX + "Sample_Tag_Calls.csv"))
    groups = _groups(counts, labels)
    summaries = {key: _summary(values) for key, values in groups.items()}
    vendor = _check_vendor_splits(inputs, genes, labels, groups, summaries)
    current = _compare(demo, genes, counts, labels, groups, summaries)
    current["vendor_metrics"] = vendor
    current["diagnostic"] = _diagnostic((folder / "reads.csv").read_bytes(), demo, labels)

    genes, counts = _dense(inputs)
    labels = _tags(gzip.decompress((inputs / (LEGACY + "_Sample_Tag_Calls.csv.gz")).read_bytes()))
    groups = _groups(counts, labels)
    summaries = {key: _summary(values) for key, values in groups.items()}
    original = _compare(legacy, genes, counts, labels, groups, summaries)
    return dict(demo=current, legacy=original)
