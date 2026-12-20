# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the public HeLa centroid control independently of Java and the licensed engine.

Use check(mzml_path, tsv_path, result_dir) after human-fragments match with
0.02 Da, charge-1 ions, 1.5 Da precursor mask, top 150, ratio .01,
minimum 1 peak and strict ambiguity handling. No installation or network needed.
"""
import base64
import csv
import hashlib
import math
import re
import struct
import xml.etree.ElementTree as ET
import zlib
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

_MZML = "200a0a14059259b4e32b8b8ede9bd32fbb37cc845fde2591f5be37c09e54e95d"
_TSV = "11c3fb6221b2eb1dce61e3dc939668010cf9eb72a3ecc3e89b7165596884c8b8"
_NS = "{http://psi.hupo.org/ms/mzml}"
_COLUMNS = ("scannum charge source_row modification_info peptide protein class source_rank peaks "
            "status b_count y_count b_intensity y_intensity pairs hyperscore rank tie_size").split()
_Candidate = namedtuple("Candidate", "row charge rank mass sequence mods direct localized reported")
_Result = namedtuple("Result", "status b y ib iy pairs score")
_PROTON = 1.0072764666
# Integer microdaltons. A bare cysteine carries no implicit mass shift.
_MASS = {
    "A": 71037114, "R": 156101111, "N": 114042927, "D": 115026943, "C": 103009185,
    "E": 129042593, "Q": 128058578, "G": 57021464, "H": 137058912, "I": 113084064,
    "L": 113084064, "K": 128094963, "M": 131040485, "F": 147068414, "P": 97052764,
    "S": 87032028, "T": 101047679, "U": 150953630, "W": 186079313, "Y": 163063320,
    "V": 99068414,
}


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _rows(path, expected=None):
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        _require(header and len(set(header)) == len(header), f"Invalid headers in {path.name}")
        _require(expected is None or header == expected, f"Unexpected {path.name} columns")
        for values in reader:
            yield dict(zip(header, values, strict=True))


def _candidates(path):
    scans = defaultdict(list)
    for i, row in enumerate(_rows(path), 1):
        localized = bool(row["score_without_delta_mass"])
        direct = float(row["score_without_delta_mass"] or row["hyperscore"])
        group = scans[int(row["scannum"])]
        c = _Candidate(i, int(row["charge"]), int(row["hit_rank"]), float(row["precursor_neutral_mass"]),
                       row["peptide"], row["modification_info"], direct, localized, int(row["num_matched_ions"]))
        _require(all((g.charge, g.mass) == (c.charge, c.mass) and g.rank != c.rank for g in group),
                 f"Expected one charge, one precursor mass and distinct hit ranks at row {i}")
        group.append(c)
    _require(len(scans) == 17410 and sum(map(len, scans.values())) == 158013, "Incomplete HeLa TSV")
    return scans


def _cv(element):
    return {p.attrib["accession"]: p.get("value") for p in element.findall(_NS + "cvParam")}


def _peaks(spectrum, first, coverage):
    # This pinned release stores both arrays as zlib-compressed little-endian doubles.
    n = int(spectrum.attrib["defaultArrayLength"])
    arrays = {}
    for array in spectrum.findall(f"{_NS}binaryDataArrayList/{_NS}binaryDataArray"):
        cv = _cv(array)
        (kind,) = {"MS:1000514", "MS:1000515"} & cv.keys()
        _require(kind not in arrays and {"MS:1000523", "MS:1000574"} <= cv.keys(), "Unexpected array")
        encoded = "".join(array.findtext(_NS + "binary").split())
        raw = zlib.decompress(base64.b64decode(encoded, validate=True))
        arrays[kind] = struct.unpack(f"<{n}d", raw)
    mass, intensity = arrays["MS:1000514"], arrays["MS:1000515"]
    _require(all(0 < x < math.inf and (i == 0 or mass[i - 1] < x) for i, x in enumerate(mass))
             and all(0 <= y < math.inf for y in intensity), "Invalid centroid data")
    precursor = first.mass / first.charge + _PROTON
    eligible = [(x, y) for x, y in zip(mass, intensity) if y > 0 and abs(x - precursor) > 1.5]
    base = max((y for _, y in eligible), default=1)
    above = [(x, y) for x, y in eligible if y >= base * .01]
    kept = sorted(above, key=lambda p: (-p[1], p[0]))[:150]
    kept.sort()
    coverage["input_peaks"] += n
    coverage["retained_peaks"] += len(kept)
    return [x for x, _ in kept], [y / base * 100 for _, y in kept]


def _groups(path, pending, coverage):
    seen = set()
    for _, spec in ET.iterparse(path, events=("end",)):
        if spec.tag != _NS + "spectrum":
            continue
        scan = int(re.search(r"(?:^|\s)scan=(\d+)(?:\s|$)", spec.attrib["id"])[1])
        _require(scan not in seen, f"Repeated native scan {scan}")
        seen.add(scan)
        cv = _cv(spec)
        level = cv["MS:1000511"]
        coverage[f"ms{level}"] += 1
        if level == "2" and scan in pending:
            _require("MS:1000127" in cv, f"Expected centroid MS2 for scan {scan}")
            group = pending.pop(scan)
            yield scan, group, _peaks(spec, group[0], coverage)
        spec.clear()
    _require(len(seen) == 21067, "Unexpected mzML spectrum count")
    for scan in sorted(pending):
        yield scan, pending[scan], None


def _ions(c):
    residues = [_MASS[aa] for aa in c.sequence]
    modified = set()
    for mod in c.mods.split(",") if c.mods else ():
        m = re.fullmatch(r"([1-9]\d*)C\(57\.02146\)", mod.strip())
        _require(m, f"Unexpected modification at row {c.row}")
        site = int(m[1]) - 1
        _require(site not in modified and c.sequence[site] == "C", f"Invalid cysteine at row {c.row}")
        modified.add(site)
        residues[site] += 57_021_460
    total = sum(residues) + 18_010_565
    prefix = 0
    for residue in residues[:-1]:
        prefix += residue
        yield "b", prefix / 1e6 + _PROTON
        yield "y", (total - prefix) / 1e6 + _PROTON


def _score(c, peaks):
    if peaks is None or not peaks[0]:
        return _Result("MISSING_SCAN" if peaks is None else "TOO_FEW_PEAKS", 0, 0, 0., 0., 0, None)
    mass, intensity = peaks
    # Query from the theoretical side. Each cleavage and series is a separate
    # vertex, even when masses coincide. A match needs degree one at both ends.
    edges = []
    degree = Counter()
    for series, target in _ions(c):
        begin = bisect_left(mass, target - .02)
        end = bisect_right(mass, target + .02)
        for peak in range(begin, end):
            edges.append((peak, series, end - begin))
            degree[peak] += 1
    isolated = {"b": [], "y": []}
    for peak, series, count in sorted(edges):
        if count == degree[peak] == 1:
            isolated[series].append(intensity[peak])
    b, y = len(isolated["b"]), len(isolated["y"])
    ib, iy = math.fsum(isolated["b"]), math.fsum(isolated["y"])
    score = None
    if b + y != len(edges):
        status = "AMBIGUOUS"
    elif not b and not y:
        status = "NO_MATCH"
    elif not b or not y:
        status = "MISSING_B" if not b else "MISSING_Y"
    else:
        status = "OK"
        score = math.log(math.factorial(b) * math.factorial(y)) + math.log(ib * iy)
    return _Result(status, b, y, ib, iy, len(edges), score)


def _compare(scan, c, n, result, actual):
    expected = (scan, c.charge, c.row, c.mods, c.sequence, "", "", c.rank, n, result.status,
                result.b, result.y, result.ib, result.iy, result.pairs,
                result.score if result.score is not None else "")
    worst = 0.
    for key, value in zip(_COLUMNS[:-2], expected, strict=True):
        if isinstance(value, float):
            diff = abs(float(actual[key]) - value)
            _require(diff <= 1e-9, f"Mismatch in {key} at source row {c.row}")
            worst = max(worst, diff)
        else:
            _require(actual[key] == str(value), f"Mismatch in {key} at source row {c.row}")
    if result.score is None:
        _require(not actual["rank"] and not actual["tie_size"], f"Unscored row {c.row} ranked")
    return worst


def _compare_ranks(scored, totals, comparison, errors, examples):
    if not scored:
        return
    # The score check uses integer factorials and accurate sums. Use the validated
    # unrounded doubles for *exact* ties, since regrouping logs can change the last bit.
    scores = [float(row["hyperscore"]) for _, _, row in scored]
    totals["ranked_groups"] += 1
    totals["tied_leaders"] += scores.count(max(scores)) > 1
    for (c, result, row), value in zip(scored, scores):
        rank = 1 + sum(other > value for other in scores)
        size = scores.count(value)
        _require(row["rank"] == str(rank) and row["tie_size"] == str(size),
                 f"Incorrect competition rank or tie size at row {c.row}")
        # Exported hit ranks may include localization. Keep that comparison
        # descriptive and independent of the strict b/y score and rank checks.
        comparison["rank_disagreements"] += rank != c.rank
        comparison["leaders_including_source_leader"] += rank == c.rank == 1
        comparison["matched_ion_count_disagreements"] += result.b + result.y != c.reported
        field = "score_without_delta_mass" if c.localized else "hyperscore"
        delta = abs(result.score - c.direct)
        errors.append(delta)
        comparison[field] += 1
        comparison["within_0.001"] += delta <= .001
        comparison["within_0.01"] += delta <= .01
        comparison["outside_0.01"] += delta > .01
        if delta > .01 and (len(examples) < 5 or delta > examples[0]["error"]):
            examples.append({"source_row": c.row, "field": field, "deposited": c.direct,
                             "calculated": result.score, "error": delta})
            examples.sort(key=lambda item: item["error"])
            del examples[:-5]


def check(spectra_path, tsv_path, result_dir):
    """Verify every match and summary metric. PASS only describes the Java comparison."""
    spectra, source, folder = map(Path, (spectra_path, tsv_path, result_dir))
    matches, summary = folder / "matches.tsv", folder / "summary.tsv"
    # Restrict XML decoding and decompression to the byte-pinned public control.
    hashes = {"spectra": _sha(spectra), "input": _sha(source)}
    _require(hashes == {"spectra": _MZML, "input": _TSV}, "Restore the original HeLa replicate 01 mzML and TSV")
    pending = _candidates(source)
    totals = Counter(dict.fromkeys(("scan_charges candidates scored tied_leaders ranked_groups "
                                    "ambiguous_pairs missing_scans spectra").split(), 0))
    coverage = Counter({"requested_scans": len(pending)})
    comparison = Counter()
    errors, examples = [], []
    worst = 0.
    output = _rows(matches, _COLUMNS)
    for scan, group, peaks in _groups(spectra, pending, coverage):
        totals["scan_charges"] += 1
        totals["missing_scans" if peaks is None else "spectra"] += 1
        n = 0 if peaks is None else len(peaks[0])
        rows = {}
        for _ in group:
            actual = next(output, None)
            _require(actual is not None, f"Missing matches at scan {scan}")
            key = int(actual["source_row"])
            _require(key not in rows, f"Duplicate source row {key}")
            rows[key] = actual
        scored = []
        for c in group:
            _require(c.row in rows, f"Missing source row {c.row} in scan {scan}")
            result = _score(c, peaks)
            actual = rows[c.row]
            worst = max(worst, _compare(scan, c, n, result, actual))
            totals["candidates"] += 1
            totals["status_" + result.status] += 1
            totals["ambiguous_pairs"] += result.pairs - result.b - result.y
            coverage["pairs"] += result.pairs
            coverage["isolated_b"] += result.b
            coverage["isolated_y"] += result.y
            coverage["modified_candidates"] += bool(c.mods)
            if result.score is not None:
                scored.append((c, result, actual))
                totals["scored"] += 1
        _compare_ranks(scored, totals, comparison, errors, examples)
    _require(next(output, None) is None, "Unexpected trailing matches")
    reported = {}
    for row in _rows(summary, ["metric", "value"]):
        key = row["metric"]
        _require(key not in reported, f"Repeated summary metric {key}")
        reported[key] = row["value"]
    _require(reported.keys() == totals.keys(), "Unexpected or missing summary fields")
    for key, count in totals.items():
        _require(reported[key] == str(count), f"Summary mismatch in {key}")
    _require(errors and totals["spectra"] > 0, "No scored HeLa controls")
    coverage["ms2_without_candidates"] = coverage["ms2"] - totals["spectra"]
    coverage["unranked_groups"] = totals["scan_charges"] - totals["ranked_groups"]
    errors.sort()
    deposited = dict(comparison, compared=len(errors), unscored=totals["candidates"] - len(errors),
                     mean_abs_error=math.fsum(errors) / len(errors), max_abs_error=errors[-1],
                     p95_abs_error=errors[math.ceil(.95 * len(errors)) - 1],
                     largest_disagreements=examples[::-1])
    return {"status": "PASS", "input_sha256": hashes, "totals": dict(totals),
            "coverage": dict(coverage), "max_abs_error": worst, "deposited": deposited,
            "output_sha256": {out.name: _sha(out) for out in (matches, summary)}}
