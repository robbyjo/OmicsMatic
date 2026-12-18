# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck P032 spectral counts offline with Python 3.11+ and a local JAR.

The workbook columns describe published MaxQuant-based spectral counts.
PXD056255 contains a different identification export. Agreement is measured
at each threshold without choosing a replicate order or fitting a cutoff.
"""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import permutations, product
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET
from zipfile import BadZipFile, ZipFile


DESIGNS = ("2024-09-21-sdrf-2.sdrf.txt", "PXD056255_community_annotated.sdrf.tsv")
WORKBOOKS = ("journal.xlsx", "zenodo.xlsx")
PUBLISHED = "Bait Prey Spec SpecSum ctrlCounts".split()
RUN_COLUMNS = ("run state assay replicate spectra kept rejected decoy mixed contaminant "
               "below_probability shared residual_over_0_001").split()
ASSIGNMENTS = ("primary", "unique", "inclusive")
THRESHOLDS = ("0", "0.9", "0.99")
STATES = {"resting": "R_MED12", "stimulated": "S_MED12"}
ORDERS = tuple(permutations(range(3)))
NS = "{http://regis-web.systemsbiology.net/pepXML}"


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_files(folder):
    pins = json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    names = {item["name"] for item in pins}
    xml = {name for name in names if re.fullmatch(r"interact-lu\d+\.pep\.xml", name)}
    require(len(pins) == len(names) == 16 and len(xml) == 12
            and names == xml.union(DESIGNS, WORKBOOKS), "Unexpected P032 file list")
    for item in pins:
        path = folder / item["name"]
        require(path.stat().st_size == item["bytes"] and sha(path) == item["sha256"],
                f"Restore the pinned input {path.name} from sources.json")
    return xml


def published(path):
    with ZipFile(path) as workbook:
        strings = ["".join(s.itertext()) for s in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    result = []
    for row in sheet.findall(".//{*}row"):
        values = {}
        for cell in row.findall("{*}c"):
            column = re.match("[A-Z]+", cell.attrib["r"])[0]
            if column in {"A", "B", "D", "E", "H"}:
                require(cell.find("{*}f") is None, "Unexpected formula in a count column")
                raw = cell.findtext("{*}v")
                values[column] = strings[int(raw)] if cell.get("t") == "s" else raw
        if values:
            result.append([values[c] for c in "ABDEH"])
    require(result[0] == PUBLISHED, "Check the workbook column positions")
    return result[1:]


def source_counts(folder):
    journal, zenodo = (published(folder / name) for name in WORKBOOKS)
    require(journal == zenodo, "Workbook count fields or order differ")
    require(Counter(r[0] for r in journal) == {"R_MED12": 859, "S_MED12": 930}
            and len({(r[0], r[1]) for r in journal}) == 1789, "Unexpected published bait and prey keys")
    for _, _, spec, total, ctrl in journal:
        require(all(re.fullmatch(r"\d+\|\d+\|\d+", s) for s in (spec, ctrl))
                and sum(map(int, spec.split("|"))) == int(total), "Invalid published counts")
    return journal


def as_tsv(records):
    return "".join("\t".join(row) + "\n" for row in [PUBLISHED, *records]).encode("utf-8")


def design(path):
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            run = re.fullmatch(r"(lu\d+)\.raw", row["comment[data file]"])
            key = (STATES[row["characteristics[phenotype]"]], row["factor value[phenotype]"],
                   int(row["characteristics[biological replicate]"]))
            require(run and key not in result, "Duplicate SDRF assignment or invalid run")
            result[key] = run[1]
    keys = product(STATES.values(), ("MED12 IP", "IgG IP"), (1, 2, 3))
    require(set(result) == set(keys) and len(set(result.values())) == 12, "Incomplete study design")
    return result


def spectrum(hit):
    labels = [hit.attrib["protein"]] + [a.attrib["protein"] for a in hit.findall(NS + "alternative_protein")]
    require(len(labels) == int(hit.attrib["num_tot_proteins"]), "Inconsistent protein count")
    probability = float(hit.find(NS + "analysis_result/" + NS + "peptideprophet_result").attrib["probability"])
    require(0 <= probability <= 1, "Invalid exported probability")
    reverse = sum(name.startswith("rev_") for name in labels)
    if hit.attrib["is_rejected"] == "1":
        reason = "rejected"
    elif reverse:
        reason = "decoy" if reverse == len(labels) else "mixed"
    elif any(name.startswith("contam_") for name in labels):
        reason = "contaminant"
    else:
        accessions = []
        for label in labels:
            match = re.fullmatch(r"sp\|([^|]+)\|[^|]+_HUMAN", label)
            require(match, "Unexpected target protein identifier")
            accessions.append(match[1])
        require(len(set(accessions)) == len(accessions), "Repeated target accession")
        return "", probability, accessions
    return reason, probability, []


def scan(folder, layout):
    counts = {p: defaultdict(lambda: [0, 0, 0]) for p in THRESHOLDS}
    runs = {p: {} for p in THRESHOLDS}
    for run in sorted(layout.values()):
        totals = {p: Counter() for p in THRESHOLDS}
        path = folder / f"interact-{run}.pep.xml"
        with path.open("rb") as stream:
            for _, node in ET.iterparse(stream):
                if node.tag != NS + "spectrum_query":
                    continue
                hit, = node.findall(NS + "search_result/" + NS + "search_hit")
                require(hit.attrib["hit_rank"] == "1", "Expected a single first-ranked hit")
                reason, probability, ids = spectrum(hit)
                residual = (float(node.attrib["precursor_neutral_mass"])
                            - float(hit.attrib["calc_neutral_pep_mass"]) - float(hit.attrib["massdiff"]))
                for p, tally in totals.items():
                    tally["spectra"] += 1
                    tally["residual_over_0_001"] += abs(residual) > 0.001
                    decision = reason or ("kept" if probability >= float(p) else "below_probability")
                    tally[decision] += 1
                    if decision == "kept":
                        tally["shared"] += len(ids) > 1
                        for index, accession in enumerate(ids):
                            bucket = counts[p][run, accession]
                            bucket[0] += index == 0
                            bucket[1] += len(ids) == 1
                            bucket[2] += 1
                node.clear()
        for p in THRESHOLDS:
            runs[p][run] = {key: totals[p][key] for key in RUN_COLUMNS[4:]}
    return counts, runs


def comparisons(source, counts, layout):
    vectors = {}
    orders = defaultdict(lambda: [0, 0, 0])
    stats = {name: Counter(vectors=0, ordered_matches=0, unordered_matches=0, sum_matches=0,
                           published_total=0, observed_total=0, absolute_sum_difference=0)
             for name in ASSIGNMENTS}
    for bait, prey, spec, _, ctrl in source:
        for assay, values in (("MED12", spec), ("IgG", ctrl)):
            expected = tuple(map(int, values.split("|")))
            run_ids = [layout[bait, assay + " IP", i] for i in (1, 2, 3)]
            for column, name in enumerate(ASSIGNMENTS):
                observed = tuple(counts.get((run, prey), (0, 0, 0))[column] for run in run_ids)
                difference = sum(observed) - sum(expected)
                ordered = observed == expected
                unordered = sorted(observed) == sorted(expected)
                vectors[bait, prey, assay, name] = (
                    values, "|".join(map(str, observed)), ordered, unordered, difference == 0, difference)
                stats[name].update(vectors=1, ordered_matches=ordered, unordered_matches=unordered,
                                   sum_matches=difference == 0, published_total=sum(expected),
                                   observed_total=sum(observed), absolute_sum_difference=abs(difference))
                for order in ORDERS:
                    reordered = tuple(observed[i] for i in order)
                    key = "".join(str(i + 1) for i in order)
                    score = orders[bait, assay, name, key]
                    score[0] += 1
                    score[1] += expected == reordered
                    score[2] += sum(abs(x - y) for x, y in zip(expected, reordered))
    require(len(vectors) == 10734 and len(orders) == 72, "Incomplete comparison")
    return vectors, orders, stats


def sensitivity(orders):
    grouped = defaultdict(list)
    for (bait, assay, name, _), (_, exact, error) in orders.items():
        grouped[f"{bait}/{assay}/{name}"].append((exact, error))
    ranges = {}
    for key, values in grouped.items():
        hits, errors = zip(*values)
        ranges[key] = dict(exact=[min(hits), max(hits)], absolute_error=[min(errors), max(errors)])
    return ranges


def check(path, header, width, expected):
    seen = set()
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(next(reader, None) == header, f"Unexpected {path.name} header")
        for n, row in enumerate(reader, 2):
            key = tuple(row[:width])
            require(key in expected and key not in seen, f"Unexpected or duplicate {path.name} key at line {n}")
            seen.add(key)
            cells = [str(x).lower() if isinstance(x, bool) else str(x) for x in expected[key]]
            require(row[width:] == cells, f"Different {path.name} values at line {n}")
    require(len(seen) == len(expected), f"Missing {path.name} records")
    return sha(path)


def verify_profile(target, source, counts, totals, layout):
    vectors, orders, metrics = comparisons(source, counts, layout)
    states = {bait: state for state, bait in STATES.items()}
    runs = {(run,): [states[bait], assay, rep, *(totals[run][k] for k in RUN_COLUMNS[4:])]
            for (bait, assay, rep), run in layout.items()}
    comparisons_header = ("bait prey assay assignment published observed ordered unordered_equal "
                          "sum_equal observed_minus_published").split()
    files = {
        "runs.tsv": (RUN_COLUMNS, 1, runs),
        "proteins.tsv": (["run", "accession", *ASSIGNMENTS], 2, counts),
        "comparison.tsv": (comparisons_header, 4, vectors),
        "permutations.tsv": ("bait assay assignment order rows exact absolute_error".split(), 4, orders)
    }
    hashes = {name: check(target / name, *spec) for name, spec in files.items()}
    return dict(retained=sum(r["kept"] for r in totals.values()), run_totals=totals,
                protein_rows=len(counts), compared_vectors=len(vectors), permutations=len(orders),
                unordered_matches=sum(v["unordered_matches"] for v in metrics.values()),
                sum_matches=sum(v["sum_matches"] for v in metrics.values()), assignment_metrics=metrics,
                order_sensitivity=sensitivity(orders), files_sha256=hashes)


def verify(args, work, source):
    layout, second = (design(args.inputs / name) for name in DESIGNS)
    require(layout == second, "SDRF run keys disagree")
    published_file = work / "published.tsv"
    published_file.write_bytes(as_tsv(source))
    counts, runs = scan(args.inputs, layout)
    total = sum(r["spectra"] for r in runs["0"].values())
    require(total == 174196, "Unexpected number of P032 spectra")
    profiles = {}
    for p in THRESHOLDS:
        target = work / ("score-" + p)
        command = [args.java, "-jar", args.jar, "human-psm", "count", "--reports", args.inputs,
                   "--design", args.inputs / DESIGNS[0], "--check-design", args.inputs / DESIGNS[1],
                   "--min-probability", p, "--published", published_file, "--out", target]
        run = subprocess.run(command)
        if run.returncode == 3:
            raise FileNotFoundError("Missing Java analysis inputs")
        require(run.returncode == 0, f"Inspect Java diagnostics at probability {p}")
        status = json.loads((target / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["status"] == "completed" and status["exit_code"] == 0, "Incomplete Java run")
        profiles[p] = verify_profile(target, source, counts[p], runs[p], layout)
    return dict(status="verified", runs=len(layout), spectra=total, published_rows=len(source),
                published_sha256=sha(published_file), profiles=profiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    try:
        require(not args.out.exists(), "Choose a new --out path")
        args.inputs = args.inputs.resolve()
        if not args.prepare_only:
            if not args.jar or not args.jar.is_file():
                raise FileNotFoundError("Supply a readable --jar file")
            args.jar = args.jar.resolve()
        check_files(args.inputs)
        source = source_counts(args.inputs)
        if args.prepare_only:
            data = as_tsv(source)
        else:
            with tempfile.TemporaryDirectory(prefix="human-psm-") as tmp:
                result = verify(args, Path(tmp).resolve(), source)
            data = (json.dumps(result, indent=2, sort_keys=True) + "\n").encode("utf-8")
        with args.out.open("xb") as output:
            output.write(data)
    except (FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. Check pinned inputs, Java, JAR and permissions. {exc}", file=sys.stderr)
        return 3
    except (ValueError, KeyError, TypeError, IndexError, AttributeError, OSError, ET.ParseError,
            BadZipFile, csv.Error) as exc:
        print(f"FAIL2. Check inputs, Java tables and destination. {exc}", file=sys.stderr)
        return 2
    print("Prepared published triplets." if args.prepare_only else "Verified all three P032 comparisons.")
    print("WARNING. Different search exports. Triplet order is unconfirmed.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
