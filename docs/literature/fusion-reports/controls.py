# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison of report statistics with EnFusion 1.0.0."""

from collections import Counter
import csv
import hashlib
import math
import os
from pathlib import Path
import subprocess


_BASE = "https://raw.githubusercontent.com/nch-igm/EnFusion/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/"
_SCRIPTS = {
    "utils_import.R": "7ba44a9e4b2ba45171a6940f72312e24810ffadf155407b3cdbb5746dd1fdd34",
    "utils_equalize.R": "916591f47456910adda7528064a92c4da19dc977e9f87fe4572fbec54453e7da",
    "utils_add_ranks.R": "865f5e75df3e211195b747721292dc742f10d6830fb6d1438d4d92dfca26e88c",
    "utils_results.R": "5dbe69f533d3d9297d76dac06484ca2a06f288453f0d8cbfd8eb6cc32df54032",
}
_FIXTURES = {
    "FusionCatcher": ("fusioncatcher/final-list_candidate-fusion-genes.txt",
                      "a53826ce5ad55148ea5569d05c6df6cc49a4ddc47f784463ce329c9661f7f763"),
    "FusionMap": ("fusionmap/results/FusionDetection.FusionReport.Table.txt",
                  "115e7d96d11591448c07115b9dfe07f1fa4af5286bb4f3d3e76deb560f03d234"),
    "JAFFA": ("jaffa/jaffa_results.csv",
              "00147721ad1e348b118057ecee8e3a55f1efc20faf8305b2a9905fe4d4265200"),
    "MapSplice": ("mapsplice/fusions_well_annotated.txt",
                  "4d8be22ea78d51686a73227c143dae7eb603af24c264f4045c4d753fc2df0723"),
    "STAR-Fusion": ("starfusion/star-fusion.fusion_predictions.abridged.tsv",
                    "eab99e07e03a3ed045098cfb8a781be9422385689ac91791ea81224bd5e2e720"),
}
PINS = {name: (_BASE + "SCRIPTS/R/" + name, digest) for name, digest in _SCRIPTS.items()}
PINS.update({Path(name).name: (_BASE + "test_data/test/" + name, digest)
             for name, digest in _FIXTURES.values()})


def _check(condition, message):
    if not condition:
        raise ValueError("Report verification failed. " + message)


def _columns(caller, row):
    """Select only labels and support values in the five pinned report layouts."""
    if caller == "FusionCatcher":
        return row[0], row[1], (int(row[4]),)
    if caller == "FusionMap":
        return row[9], row[13], (int(row[2]),)
    if caller == "JAFFA":
        left, right = row[1].split(":")
        return left, right, (int(row[9]), int(row[10]))
    if caller == "MapSplice":
        return row[60].removesuffix(","), row[61].removesuffix(","), (int(row[4]),)
    if caller == "STAR-Fusion":
        left, right = row[0].split("--")
        return left, right, (int(row[1]),)
    raise ValueError("Unrecognized report type.")


def _public(files):
    records = {}
    for caller, path in files.items():
        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = csv.reader(stream, delimiter="," if caller == "JAFFA" else "\t")
            if caller != "MapSplice":
                next(rows)
            records[caller] = [_columns(caller, row) for row in rows]
    _check([len(rows) for rows in records.values()] == [355, 32, 491, 26, 37],
           "The five published report sizes differ.")
    return records


def _synthetic():
    # Reversed order, exact duplicates, ties, zeros, two-way overlap and
    # singletons. File order and descending support intentionally disagree.
    records = {}
    for index, caller in enumerate((*_FIXTURES, "Arriba", "CICERO")):
        rows = [("A", "B", 2), ("D", "C", 8), ("B", "A", 11),
                ("C", "D", 8), ("A", "B", 11), ("E", f"R{index}", 0)]
        if index < 2:
            rows.append(("G", "F", 7))
        records[caller] = []
        for a, b, count in rows:
            if index % 2:
                a, b = b, a
            if caller in ("CICERO", "JAFFA"):
                counts = (count // 2, count - count // 2)
            elif caller == "Arriba":
                counts = (count // 3, count // 3, count - 2 * (count // 3))
            else:
                counts = (count,)
            records[caller].append((a, b, counts))
    return records


def _fixed(size, fields, fill=None):
    values = [fill] * size if fill is not None else [f"f{i}" for i in range(1, size + 1)]
    for index, value in fields.items():
        values[index - 1] = value
    return values


def _report(caller, rows):
    """Sanitized controls with original count components and anonymous labels."""
    if caller == "Arriba":
        yield _fixed(24, {1: "#gene1", 2: "gene2", 12: "split_reads1", 13: "split_reads2",
                          14: "discordant_mates"})
        for a, b, (x, y, z) in rows:
            yield _fixed(24, {1: a, 2: b, 12: x, 13: y, 14: z}, "")
    elif caller == "CICERO":
        yield _fixed(28, {2: "geneA", 7: "geneB", 13: "readsA", 14: "readsB"})
        for a, b, (x, y) in rows:
            yield _fixed(28, {2: a + ",ignore", 7: b + ",ignore", 13: x, 14: y}, "")
    elif caller == "MapSplice":
        for a, b, (count,) in rows:
            yield _fixed(63, {5: count, 61: a + ",", 62: b + ",", 63: ""}, 0)
    elif caller == "JAFFA":
        yield ("fusion genes", "spanning pairs", "spanning reads", "base1", "base2", "gap (kb)",
               "inframe", "aligns", "rearrangement", "contig break")
        for a, b, (x, y) in rows:
            yield (a + ":" + b, x, y, "", "", "", "", "", "", "")
    elif caller == "FusionCatcher":
        yield ("Gene_1_symbol(5end_fusion_partner)", "Gene_2_symbol(3end_fusion_partner)",
               "Counts_of_common_mapping_reads", "Spanning_pairs", "Spanning_unique_reads",
               "Longest_anchor_found")
        for a, b, (count,) in rows:
            yield (a, b, "", count, 99, "")
    elif caller == "FusionMap":
        yield ("FusionID", "Strand", "SeedCount", "Chromosome1", "Chromosome2", "KnownGene1",
               "KnownTranscript1", "KnownExonNumber1", "KnownTranscriptStrand1", "KnownGene2",
               "KnownTranscript2", "KnownExonNumber2", "KnownTranscriptStrand2",
               "FusionJunctionSequence", "FusionGene", "SplicePattern", "SplicePatternClass",
               "FrameShift", "FrameShiftClass", "OnExonBoundary", "Filter")
        for a, b, (count,) in rows:
            yield _fixed(21, {3: count, 6: a, 10: b}, "")
    elif caller == "STAR-Fusion":
        yield ("#FusionName", "JunctionReadCount", "SpanningFragCount", "LeftBreakEntropy",
               "RightBreakEntropy", "FFPM")
        for a, b, (count,) in rows:
            yield (a + "--" + b, count, 99, "", "", "")


def _write(path, rows, delimiter="\t"):
    with path.open("x", newline="", encoding="utf-8") as stream:
        csv.writer(stream, delimiter=delimiter, lineterminator="\n").writerows(rows)


def _manifest(path, files):
    _write(path, [("caller", "file"), *files.items()])
    return path


def _reference(source, folder, rscript, records):
    labels = sorted({label for rows in records.values() for a, b, _ in rows for label in (a, b)})
    aliases = {label: f"L{i:06d}" for i, label in enumerate(labels)}
    expected, files = {}, {}
    for caller, rows in records.items():
        projected = [(aliases[a], aliases[b], counts) for a, b, counts in rows]
        for i, (a, b, counts) in enumerate(projected, 1):
            expected[caller, i] = (a, b, sum(counts))
        sep = "," if caller == "JAFFA" else "\t"
        files[caller] = caller + (".csv" if sep == "," else ".tsv")
        _write(folder / files[caller], _report(caller, projected), sep)
    manifest = _manifest(folder / "manifest.tsv", files)
    env = dict(os.environ, TMPDIR=str(folder), LC_ALL="C", LANG="C")
    library = source.parent / "root" / "Rlib"
    if library.is_dir():
        env["R_LIBS_USER"] = str(library)
    cmd = [str(rscript), "--vanilla", str(Path(__file__).with_name("reference.R").resolve()),
           str(source), str(folder)]
    result = subprocess.run(cmd, cwd=folder, env=env, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=120)
    if result.returncode:
        raise RuntimeError("EnFusion R comparison failed. " + result.stderr[-1800:])
    return aliases, expected, manifest


def _table(path, header):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        _check(reader.fieldnames == header.split(), f"Unexpected columns in {path.name}.")
        rows = list(reader)
    _check(all(None not in r and None not in r.values() for r in rows), f"Malformed {path.name}.")
    return rows


def _index(rows):
    result = {(row["caller"], int(row["row"])): row for row in rows}
    _check(len(result) == len(rows), "Duplicate caller row.")
    return result


def _compare(reference, products, expected, aliases=None):
    def pair(row):
        values = row["first"], row["second"]
        return values if aliases is None else tuple(aliases.get(x) for x in values)

    columns = "caller row first second support"
    obs = _index(_table(reference / "observations.tsv", columns))
    ranks = _index(_table(reference / "reference-ranks.tsv", "caller row rank total retained"))
    actual = _index(_table(products / "ranks.tsv", columns + " rank total retained"))
    _check(expected.keys() == obs.keys() == ranks.keys() == actual.keys(), "Report row IDs differ.")
    for key, (a, b, support) in expected.items():
        row = actual[key]
        reference_row = obs[key]
        _check((reference_row["first"], reference_row["second"]) == (a, b)
               and int(reference_row["support"]) == support, f"Reference fields differ at {key}.")
        _check(pair(row) == (a, b) and int(row["support"]) == support,
               f"Java report fields differ at {key}.")
        _check(all(row[field] == ranks[key][field] for field in ("rank", "total", "retained")),
               f"Ranks or retention differ at {key}.")

    columns = "first second callers mean_rank overlap at_least_three"
    control = _table(reference / "reference-consensus.tsv", columns)
    result = _table(products / "consensus.tsv", columns)
    _check(len(control) == len(result), "Consensus lengths differ.")
    for i, (ref, row) in enumerate(zip(control, result, strict=True), 1):
        _check(pair(row) == (ref["first"], ref["second"]), f"Consensus order differs at row {i}.")
        _check(all(row[field] == ref[field] for field in ("callers", "overlap", "at_least_three")),
               f"Concordance differs at row {i}.")
        _check(math.isclose(float(row["mean_rank"]), float(ref["mean_rank"]),
                            rel_tol=0, abs_tol=2e-11), f"Mean rank differs at row {i}.")
    return {
        "observations": len(actual),
        "rows_per_caller": dict(sorted(Counter(k[0] for k in actual).items())),
        "retained": sum(r["retained"] == "true" for r in actual.values()),
        "pairs": len(result),
        "pairs_by_caller_count": dict(sorted(Counter(r["callers"] for r in result).items())),
        "overlap": sum(r["overlap"] == "true" for r in result),
        "at_least_three": sum(r["at_least_three"] == "true" for r in result),
    }


def controls(source, root, rscript, run):
    """Check public reports, their sanitized projections and seven-caller controls."""
    source, root = source.resolve(), root.resolve()
    for name, (_, digest) in PINS.items():
        _check(hashlib.sha256((source / name).read_bytes()).hexdigest() == digest,
               f"Digest mismatch for {name}.")
    files = {key: source / Path(name).name for key, (name, _) in _FIXTURES.items()}
    checks = {}
    for group, reports in (("projected", _public(files)), ("synthetic", _synthetic())):
        folder = root / group
        folder.mkdir()
        aliases, expected, path = _reference(source, folder, rscript, reports)
        checks[group] = _compare(folder, run("combine", path), expected)
        if group == "projected":
            direct = _manifest(root / "original.tsv", {k: v.as_posix() for k, v in files.items()})
            checks["published"] = _compare(folder, run("combine", direct), expected, aliases)
            _check(checks[group] == checks["published"], "Direct and anonymized results diverge.")
    return checks
