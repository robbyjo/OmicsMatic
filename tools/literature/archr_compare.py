"""Check aggregate ArchR results using the public deposited metadata and independent R exports."""
import argparse
import csv
import json
from pathlib import Path


def rows(file):
    with file.open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def deposited(directory):
    counts = {}
    for stage in ("early", "females_late", "males_late"):
        with (directory / (stage + ".csv")).open(newline="") as stream:
            scores = [float(row["TSSEnrichment"]) for row in csv.DictReader(stream)]
        counts[stage] = dict(cells=len(scores), tss_below_8=sum(s < 8 for s in scores),
                             tss_below_10=sum(s < 10 for s in scores))
    with (directory / "intestinal-metadata.csv").open(newline="") as stream:
        reader = csv.DictReader(stream)
        cells = [(int(row["nFrags"]), float(row["TSSEnrichment"])) for row in reader]
    counts["intestinal"] = dict(cells=len(cells), fragments_below_5000=sum(n < 5000 for n, _ in cells),
                                tss_below_6=sum(t < 6 for _, t in cells),
                                passing_both=sum(n >= 5000 and t >= 6 for n, t in cells))
    return counts


def released_cell_metrics(directory, output):
    path = directory / output / "results" / "cells.tsv"
    latest = {r["cell"]:r for r in rows(path)}
    intestinal = output == "intestinal"
    sources = ["intestinal-metadata.csv"] if intestinal else ["early.csv","females_late.csv","males_late.csv"]
    tss, fragments = [], []
    matched = set()
    for name in sources:
        with (directory / name).open(newline="") as stream:
            for published in csv.DictReader(stream):
                cell = published["" if intestinal else "cell"]
                if cell not in latest:
                    continue
                assert cell not in matched, "Repeated deposited cell identifier"
                matched.add(cell)
                observed = latest[cell]
                tss.append(abs(float(observed["TSSEnrichment"]) - float(published["TSSEnrichment"])))
                if intestinal:
                    fragments.append(abs(int(observed["nFrags"]) - int(published["nFrags"])))
    return dict(scored_cells=len(latest), present_in_released_metadata=len(matched),
                tss_exact=sum(d == 0 for d in tss), max_absolute_tss_difference=max(tss,default=None),
                tss_within_0_005=sum(d <= 0.00500000001 for d in tss),
                fragments_compared=len(fragments), fragments_exact=sum(d == 0 for d in fragments))


def compare(directory, output, reference):
    current = directory / output / "results"
    native = (current / "retained.txt").read_text().splitlines()
    direct = (directory / reference).read_text().splitlines()
    assert native == direct, "Retained cell identifiers or order differ"
    decisions = list(rows(current / "decisions.tsv"))
    assert len({r["cell"] for r in decisions}) == len(decisions)
    assert native == [r["cell"] for r in decisions if r["decision"] == "retained"]
    return dict(input_cells=len(decisions), failed_qc=sum(r["decision"] == "failed-qc" for r in decisions),
                removed_doublets=sum(r["decision"] == "removed-doublet" for r in decisions), retained=len(native),
                order_and_membership_equal=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--run", nargs=2, action="append", metavar=("OUTPUT", "DIRECT_IDS"), default=[])
    args = parser.parse_args()
    result = dict(deposited=deposited(args.directory),
                  comparisons={output:compare(args.directory, output, direct) for output, direct in args.run})
    result["released_cell_metrics"] = {
        output:released_cell_metrics(args.directory, output) for output, _ in args.run
        if output in ("intestinal","reproductive-notebook")
    }
    print(json.dumps(result, indent=2))
