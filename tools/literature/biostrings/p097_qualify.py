"""Replay the P097 Supplementary Table 11 human peptide location check against the pinned R package."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

WORKBOOK_SHA = "7214c9fb3b735de3962b65cafa27668ada0461ed1475c2856f3b58ab939775c8"
LOCATIONS = ["input_row", "query_id", "protein_id", "peptide", "start", "end", "status"]


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
        return digest.hexdigest()


def save(path, value):
    with path.open("x", encoding="utf-8") as out:
        json.dump(value, out, indent=2)
        out.write("\n")


def prepare(book, out):
    import openpyxl
    if sha(book) != WORKBOOK_SHA:
        raise ValueError("Unexpected publisher workbook SHA-256")
    out.mkdir(exist_ok=False)
    w = openpyxl.load_workbook(book, read_only=True, data_only=True)
    raw = list(w["ST11"].values)
    if list(raw[3][0:5]) != ["sort", "pos", "pep", "len", "sequence"]:
        raise ValueError("Unexpected ST11 header")
    length = 1094
    # Seven position labels also identify the alternative amino acid (e.g. Q267R).
    assert len(raw[3][5:]) == length
    for position, label in enumerate(raw[3][5:], 1):
        if label != position and not re.fullmatch(rf"[A-Z]{position}[A-Z]", str(label)):
            raise ValueError(f"Unexpected ST11 reference coordinate label at {position}")
    proteins = {}
    for row in raw[4:8]:
        grid = "".join(row[5:])
        ungapped = grid.replace("-", "")
        assert ungapped == row[4].replace("-", "") and len(ungapped) == row[3]
        proteins[row[2]] = grid
    assert list(proteins) == ["Q9NQ38-3", "Q9NQ38", "Q9NQ38-2", "E5RFU9"]
    with (out / "proteins.fa").open("x", encoding="utf-8") as f:
        for pid, grid in proteins.items():
            f.write(f">{pid}\n{grid.replace('-', '')}\n")
    truth = []
    with (out / "queries.tsv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["query_id", "protein_id", "peptide"])
        for row in raw[8:]:
            _, published_pos, name, width, peptide = row[:5]
            query_grid = "".join(row[5:])
            positions = [k for k, c in enumerate(query_grid) if c != "-"]
            left, right = positions[0], positions[-1] + 1
            assert query_grid[left:right] == peptide and len(positions) == len(peptide)
            named = isinstance(published_pos, int)
            if named:
                assert published_pos == left + 1 and width == len(peptide)
            else:
                assert published_pos in ("REF", "ALT") and width is None
            for pid, grid in proteins.items():
                writer.writerow([name, pid, peptide])
                expected = []
                if grid[left:right] == peptide:
                    start = len(grid[:left].replace("-", "")) + 1
                    expected = [[start, start + len(peptide) - 1]]
                truth.append(dict(named=named, reference=pid, printed_position=(left + 1),
                                  matches_displayed_interval=expected))
    metrics = Counter()
    protein_panels = set()
    unique_peptide_strings = set()
    charge_by_target = set()
    table = iter(w["ST14"].values)
    next(table)
    next(table)
    header = next(table)
    assert header[0].strip() == "SORT Mapping" and header[14] == "Tarkin.N.peptide" and header[18] == "QMDiab.N.peptide"
    for row in table:
        if row[0] is None:
            continue
        key, target, _, _, precursor = row[:5]
        if not isinstance(key, int):
            raise ValueError("Unexpected ST14 mapping order")
        m = re.fullmatch(r"([A-Z]+)pc(\d+)_NP(\d+)", str(precursor))
        metrics["rows"] += 1
        protein_panels.add((key, target))
        if m:
            metrics["standard_precursor_identifiers"] += 1
            unique_peptide_strings.add(m[1])
            charge_by_target.add((target, m[1], m[2]))
        else:
            metrics["other_precursor_identifiers"] += 1
        if row[14] == 0:
            metrics["tarkin_zero_detections"] += 1
        if row[18] == 0:
            metrics["qmdiab_zero_detections"] += 1
    w.close()
    save(out / "expected.json", truth)
    save(out / "table14.json", dict(**metrics, distinct_plot_targets=len(protein_panels),
         distinct_standard_peptide_strings=len(unique_peptide_strings), distinct_standard_target_charge_peptides=len(charge_by_target)))


def compare(a):
    truth = json.loads((a.inputs / "expected.json").read_text())
    q = a.inputs / "queries.tsv"
    proteins = a.inputs / "proteins.fa"
    for path in [a.original, a.packaged]:
        if path.exists():
            raise ValueError(f"Output exists: {path}")
    subprocess.run([str(a.rscript), "--vanilla", str(Path(__file__).with_name("p097_original.R")),
                    str(proteins), str(q), str(a.original)], check=True)
    subprocess.run(["java", "-jar", str(a.jar), "biostrings", "peptide-exact", "--proteins", str(proteins),
                    "--queries", str(q), "--out", str(a.packaged)], check=True)
    if a.original.read_bytes() != a.packaged.read_bytes():
        raise ValueError("Ordered R and packaged TSV bytes differ")
    all_hits = {}
    with a.original.open(encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        assert reader.fieldnames == LOCATIONS
        for row in reader:
            hits = all_hits.setdefault(int(row["input_row"]), [])
            if row["status"] != "unmatched":
                hits.append([int(row["start"]), int(row["end"])])
    assert list(all_hits) == list(range(1, len(truth) + 1))
    metrics = {name: Counter() for name in ("named_peptides", "ref_alt_comparison_rows")}
    starts = Counter()
    for number, item in enumerate(truth, 1):
        hits = all_hits[number]
        expected = item["matches_displayed_interval"]
        m = metrics["named_peptides" if item["named"] else "ref_alt_comparison_rows"]
        m["query_target_pairs"] += 1
        m["matched_pairs"] += bool(hits)
        m["unmatched_pairs"] += not hits
        m["multiple_placements"] += len(hits) > 1
        m["matches_displayed_reference_at_peptide_columns"] += bool(expected)
        m["exact_set_agreement"] += expected == hits
        m["expected_but_missing"] += len([v for v in expected if v not in hits])
        m["observed_elsewhere"] += len([v for v in hits if v not in expected])
        if item["named"] and item["reference"] == "Q9NQ38-3":
            starts["named_rows"] += 1
            starts["published_start_recovered"] += any(pair[0] == item["printed_position"] for pair in hits)
    runt = subprocess.check_output([str(a.rscript), "--vanilla", "-e",
        'cat(R.version.string, as.character(packageVersion("Biostrings")), sep="|")'], text=True)
    save(a.receipt, dict(paper="P097", doi="10.1038/s41588-025-02413-w", runtime=runt,
        reported_biostrings_version="2.60.2", jar_sha256=sha(a.jar), publisher_workbook_sha256=WORKBOOK_SHA,
        original_call="matchPattern(AAString(peptide), target, max.mismatch=0L, with.indels=FALSE, fixed=TRUE)",
        historical_function_or_scores_documented=False,
        comparison=dict(identical_ordered_tsv_bytes=True, query_target_pairs=len(truth),
                        tsv_data_rows=sum(max(1,len(v)) for v in all_hits.values())),
        st11=dict(metrics, named_long_reference_positions=starts, ungapped_reference_rows=4),
        st14=json.loads((a.inputs / "table14.json").read_text())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("workbook", type=Path)
    prep.add_argument("inputs", type=Path)
    c = sub.add_parser("compare")
    for name in ("inputs", "rscript", "jar", "original", "packaged", "receipt"):
        c.add_argument(name, type=Path)
    opts = parser.parse_args()
    if opts.mode == "prepare":
        prepare(opts.workbook, opts.inputs)
    else:
        compare(opts)
