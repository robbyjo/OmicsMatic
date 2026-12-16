"""Prepare public R017 Table 9 numerical controls on a private host.

The private TSVs contain released deidentified phenotype and predictor values.
Only the aggregate summary is suitable for transfer out of the working directory.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
SHA = "eed8ee39f069ff4240c25a57cb27cbc38281dcea4a0452c06af2445a7eed42a2"


def sheet(book, name, strings):
    with book.open(name) as stream:
        for _, row in ET.iterparse(stream, events=("end",)):
            if row.tag != NS + "row":
                continue
            values = []
            for c in row.iter(NS + "c"):
                col = re.match(r"[A-Z]+", c.get("r"))[0]
                index = 0
                for ch in col:
                    index = 26 * index + ord(ch) - 64
                values.extend([""] * (index - len(values) - 1))
                raw = c.findtext(NS + "v", "")
                values.append(strings[int(raw)] if c.get("t") == "s" else raw)
            yield values
            row.clear()


def prepare(source, output):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA:
        raise ValueError("R017 Supplementary Table SHA does not match the published release")
    output.mkdir(exist_ok=False)
    with zipfile.ZipFile(source) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        data = sheet(book, "xl/worksheets/sheet10.xml", strings)
        names = next(data)
        assert len(names) == 603 and len(set(names)) == 603
        n, positives = 0, 0
        sample_ids = set()
        prevalence = [0] * 600
        counts = collections.Counter()
        with gzip.open(output / "R017-public-design.tsv.gz", "wt") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(names[1:])
            for row in data:
                assert len(row) == len(names) and all(x != "" for x in row[1:])
                if not row[0] or row[0] in sample_ids:
                    raise ValueError("Duplicate or empty Table 9 sample label")
                sample_ids.add(row[0])
                binary, count = map(int, row[1:3])
                predictors = list(map(int, row[3:]))
                assert binary == int(count > 0) and set(predictors) <= {0, 1}
                prevalence = [a + b for a, b in zip(prevalence, predictors)]
                n += 1
                positives += binary
                counts[count] += 1
                writer.writerow(row[1:])
        assert n == 12925
        rows = sheet(book, "xl/worksheets/sheet11.xml", strings)
        fields = next(rows)
        assert fields == ["predictor", "type_predictor", "coef", "repetition", "analysis", "treatment_included"]
        groups = collections.defaultdict(list)
        for pred, typ, value, rep, family, treat in rows:
            groups[family, treat].append((pred, typ, float(value), int(rep)))
    summary = {}
    with (output / "R017-published-predictor-means.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["analysis", "treatment_included", "predictor", "type", "printed_values",
                         "signed_mean", "minimum", "maximum", "unique_printed_repetition_labels"])
        for (family, treat), records in sorted(groups.items()):
            features = collections.defaultdict(list)
            for name, typ, value, rep in records:
                assert value != 0
                features[name, typ].append((value, rep))
            label_counts = collections.Counter()
            for (name, typ), rr in sorted(features.items()):
                values = [v for v, _ in rr]
                unique = len({r for _, r in rr})
                assert len(values) == 10
                label_counts[unique] += 1
                writer.writerow([family, treat, name, typ, len(values), statistics.mean(values),
                                 min(values), max(values), unique])
            k = len(features)
            order = [r[0] for r in records[:k]]
            assert len(set(order)) == k
            same_order = all([r[0] for r in records[t*k:(t+1)*k]] == order for t in range(10))
            summary[f"{family} | treatment={treat}"] = dict(features=k, rows=len(records),
                       all_ten_column_blocks_same_order=same_order,
                       unique_repetition_labels_per_predictor=dict(sorted(label_counts.items())))
    # Keep natural workbook row order inside each outcome group; choose uniformly spaced rows.
    # Predictor selection uses only frequency, never association with outcomes.
    with gzip.open(output / "R017-public-design.tsv.gz", "rt") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        cohort = list(reader)
    by_outcome = {cl: [i for i, row in enumerate(cohort) if int(row[0]) == cl] for cl in (0, 1)}
    selected, folds = [], {}
    for cl, available in by_outcome.items():
        size = round(1500 * len(available) / n)
        for k in range(size):
            i = available[(2*k+1)*len(available)//(2*size)]
            selected.append(i)
            folds[i] = 1 + k % 5
    selected.sort()
    keep = sorted(sorted(range(600), key=lambda j: (-prevalence[j], j))[:50])
    for family, column in [("binomial", 0), ("gaussian", 1)]:
        with gzip.open(output / ("stability-" + family + ".tsv.gz"), "wt") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", "response"] + header[2:])
            for i, row in enumerate(cohort, 1):
                writer.writerow([f"record{i}", row[column]] + row[2:])
        with (output / (family + ".tsv")).open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", "fold", "response"]+[header[2+j] for j in keep])
            for k, i in enumerate(selected):
                writer.writerow([f"record{k+1}", folds[i], cohort[i][column]]+[cohort[i][2+j] for j in keep])
    return dict(source_sha256=SHA, published_samples=n, positive_binary_responses=positives,
                response_count_distribution=dict(sorted(counts.items())), published_predictors=len(prevalence),
                five_event_predictors=sum(x >= 5 for x in prevalence), published_coefficient_groups=summary,
                bounded_samples=len(selected), bounded_predictors=len(keep),
                bounded_positive=sum(int(cohort[i][0]) for i in selected),
                folds=dict(sorted(collections.Counter(folds.values()).items())),
                bounded_feature_names=[header[2+j] for j in keep])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook", type=Path)
    p.add_argument("private_directory", type=Path)
    a = p.parse_args()
    result = prepare(a.workbook, a.private_directory)
    (a.private_directory / "source-audit.json").write_text(json.dumps(result, indent=2) + "\n")
