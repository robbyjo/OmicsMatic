# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Shukla et al. Supplementary Tables 3 and 4. No participant-level file is bundled."""
from collections import Counter
import csv
import hashlib
import io
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

PUBLISHER = "https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.3344/MediaObjects/"
WORKBOOK = PUBLISHER + "41587_2015_BFnbt3344_MOESM6_ESM.xlsx"
CHECKSUM = "de935679c2942bfa6c5b9a0a5238419421ba3ce88d137ce762739d97b0f3c0ff"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sheets(path):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == CHECKSUM, "Study workbook SHA-256")
    with ZipFile(io.BytesIO(data)) as z:
        def rows(i):
            document = ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml"))
            result = {}
            for row in document.findall(".//{*}row"):
                values = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value is not None:
                        col = re.sub(r"\d", "", cell.get("r"))
                        values[col] = strings[int(value)] if cell.get("t") == "s" else value
                result[int(row.get("r"))] = values
            return result

        strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        return rows(3), rows(4)


def project_table(path, dest):
    table, summary = sheets(path)
    require(table[2]["AJ"].startswith("POLYSOLVER") and summary[4]["A"] == "POLYSOLVER", "Wrong block")
    cols = ("AK", "AL", "AM", "AN", "AO", "AP")
    fields = [k + "_" + h + str(i) for k in ("truth", "call") for h in "abc" for i in (1, 2)]
    expected = Counter()
    samples, persons = set(), set()
    with dest.open("x", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "person", *fields])
        for i in range(4, 510, 2):
            truth, diff = table[i], table[i+1]
            sample = truth["AJ"]
            require(sample not in samples and "AJ" not in diff, "Sample pairing")
            samples.add(sample)
            person = sample.split("_")[0]
            persons.add(person)
            original = [truth[k] for k in cols]
            predicted = [diff.get(k, truth[k]) for k in cols]
            # The other five algorithms repeat the reference genotype in each block.
            for start, block in [("A", "B C D E F G"), ("H", "I J K L M N"), ("O", "P Q R S T U"),
                                 ("V", "W X Y Z AA AB"), ("AC", "AD AE AF AG AH AI")]:
                require(truth[start] == sample and [truth[k] for k in block.split()] == original, "Truth mismatch")
            w.writerow([sample, person, *original, *predicted])
            t, p = Counter(original), Counter(predicted)
            expected["correct_copies"] += sum((t & p).values())
            expected["correct_species"] += len(t.keys() & p.keys())
            expected["incorrect_species"] += len(p.keys() - t.keys())
            expected["missed_species"] += len(t.keys() - p.keys())
            expected["perfect_accuracy"] += t == p
            expected["perfect_sensitivity"] += t.keys() <= p.keys()
            expected["perfect_precision"] += p.keys() <= t.keys()
            expected["homozygous"] += 6 - len(t)
            expected["correct_homozygous"] += sum(n == 2 and p[k] == 2 for k, n in t.items())
    expected["samples"] = len(samples)
    expected["persons"] = len(persons)
    require((len(samples), len(persons)) == (253, 183), "Cohort size")
    for k, col in zip(("correct_species", "incorrect_species", "missed_species"), "BCD"):
        require(expected[k] == int(summary[4][col]), k)
    require(abs(expected["correct_copies"] / 1518 - float(summary[4]["G"])) < 1e-12, "Table S4 accuracy")
    return expected, {k: float(summary[4][c]) for k, c in zip(
        ("sensitivity", "precision", "accuracy", "homozygous_success"), "EFGH")}


def check_benchmark(workbook, root, run):
    path = root / "benchmark.tsv"
    expected, published = project_table(workbook, path)
    dest = run("benchmark", "--input", path)

    def table(file):
        with file.open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    counts = {r["metric"]: r["value"] for r in table(dest / "summary.tsv")}
    for key, value in expected.items():
        require(int(counts[key]) == value, "Summary " + key)
    require(int(counts["total_copies"]) == 1518, "Total copies")
    for key, value in published.items():
        tolerance = {"precision": 0.0005, "sensitivity": 0.005}.get(key, 1e-12)
        require(abs(float(counts[key]) - value) < tolerance, "Supplementary Table 4 " + key)
    data = table(path)
    outputs = table(dest / "samples.tsv")
    sums = Counter()
    require(len(outputs) == len(data), "Sample output")
    for entry, got in zip(data, outputs):
        truth, calls = [Counter(value for key, value in entry.items() if key.startswith(prefix))
                        for prefix in ("truth_", "call_")]
        shared = len(truth.keys() & calls.keys())
        matches = sum((truth & calls).values())
        require(got["sample"] == entry["sample"] and got["person"] == entry["person"], "Identifiers")
        for k, value in [("sensitivity", shared / len(truth)), ("precision", shared / len(calls)),
                         ("accuracy", matches / 6)]:
            require(abs(float(got[k]) - value) < 1e-12, "Sample " + k)
            sums[k] += value
    for k, value in sums.items():
        require(abs(float(counts["mean_" + k]) - value / len(data)) < 1e-12, "Mean " + k)
    copies = {r["locus"]: int(r["correct_copies"]) for r in table(dest / "loci.tsv")}
    require(list(copies.values()) == [479, 495, 500], "A, B, C copy counts")
    return {"summary": counts, "correct_copies_by_locus": copies, "table4": published,
            "sample_rates_compared": len(data) * 3, "paper_perfect_precision_percent": 93.6,
            "worksheet_perfect_precision_percent": round(100 * expected["perfect_precision"] / len(data), 1)}
