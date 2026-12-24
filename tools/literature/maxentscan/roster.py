"""Compare P193 event counts with and without repeated strand annotations, keeping both rosters."""
import argparse
import csv
import json
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from verify import digest, table


def tissues(path):
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        strings = ["".join(x.text or "" for x in s.iter(ns+"t"))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in z.namelist() else []
        for _, row in ET.iterparse(z.open("xl/worksheets/sheet1.xml")):
            if row.tag != ns+"row":
                continue
            number = int(row.get("r"))
            if number >= 6:
                cell = row.find(ns+"c")
                assert cell.get("r") == f"A{number}"
                name = cell.findtext(ns+"v")
                if cell.get("t") == "s":
                    name = strings[int(name)]
                if cell.get("t") == "inlineStr":
                    name = "".join(s.text or "" for s in cell.iter(ns+"t"))
                assert name
                if number == 6:
                    assert name == "Tissue"
                else:
                    yield name
            row.clear()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("scores", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    assert digest(args.table) == "b5cd213eaadb4f77926c13e54ca0ead0967082eb238ea1dd529fdc7f354d330c"
    roster = [(t, i) for t, (i, _) in zip(tissues(args.table), table(args.table), strict=True)]
    assert len(roster) == len(set(roster)) == 31035
    with args.scores.open(encoding="utf8", newline="") as handle:
        scores = list(csv.DictReader(handle, delimiter="\t"))
    assert len(scores) == len({int(s["record"]) for s in scores}) == 846
    for row in scores:
        key = int(row["record"])
        assert 1 <= key <= len(roster)
        assert "_".join(row[f] for f in ("chrom", "intron_start", "intron_end", "strand")) == roster[key-1][1]
    result = {}
    for label in ("all_rows", "single_strand_token_only"):
        keep = {key for key, (_, i) in enumerate(roster, 1) if label == "all_rows" or "," not in i}
        counts = Counter(roster[k-1][0] for k in keep)
        sites = Counter(r["site"] for r in scores if int(r["record"]) in keep)
        result[label] = dict(rows=len(keep), unique_intron_ids=len({roster[k-1][1] for k in keep}),
                             tissues=len(counts), minimum=min(counts.values()), maximum=max(counts.values()),
                             thyroid=counts["Thyroid"], scored=dict(sites))
    with args.out.open("x", encoding="utf8") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(result)


if __name__ == "__main__":
    main()
