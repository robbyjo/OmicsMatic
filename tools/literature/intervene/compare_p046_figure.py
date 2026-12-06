"""Check P046 public Table 2 cCREs against the four released WashU tracks and Figure 1e."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

GROUPS = ("vRG", "oRG", "OPC", "MG")
REPORTED_TOTALS = (69141, 72450, 65295, 60958)
FIG1_SINGLETONS = {"1000": 4515, "0100": 7443, "0010": 10159, "0001": 30900}
FIG1_COLUMN_ORDER = ["0001", "1110", "1111", "1100", "0010", "0100", "1000", "0110",
                     "1010", "1101", "0011", "0101", "1011", "0111", "1001"]


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
        return h.hexdigest()


def table_peaks(workbook):
    with ZipFile(workbook) as archive:
        strings = ["".join(s.itertext()) for s in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        wb = ET.fromstring(archive.read("xl/workbook.xml"))
        rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
        sheets = {s.get("name"): rels[s.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
                  for s in wb.findall(".//{*}sheet")}
        for i, group in enumerate(GROUPS):
            sheet = "Tab2_" + str(2*i+1)
            target = sheets[sheet]
            rows = Counter()
            categories = Counter()
            with archive.open(target.lstrip("/") if target.startswith("/") else "xl/" + target) as stream:
                for _, element in ET.iterparse(stream, events=("end",)):
                    if not element.tag.endswith("}row"):
                        continue
                    line = int(element.get("r"))
                    cells = [strings[int(v)] if c.get("t") == "s" and v is not None else v
                             for c in element for v in [c.findtext("{*}v")]]
                    if line == 2 and (not cells or group + " cCREs" not in cells[0]):
                        raise ValueError(f"Unexpected cell type on {sheet}")
                    if line == 3 and cells[:4] != ["chr", "start", "end", "Type"]:
                        raise ValueError(f"Unexpected columns on {sheet}")
                    if line > 3 and any(cells):
                        chrom, start, end, kind = cells[:4]
                        categories[kind] += 1
                        if kind == "cCRE":
                            rows[(chrom, int(start), int(end))] += 1
                    element.clear()
            yield group, sheet, categories, rows


def compare(inputs, native, lock):
    locked = json.loads(lock.read_bytes())["files"]
    for name in ["Table2.xlsx", *(g + ".cCRE.browser.sort.bed.gz" for g in GROUPS)]:
        path = inputs / name
        if path.stat().st_size != locked[name]["bytes"] or digest(path) != locked[name]["sha256"]:
            raise ValueError(f"{name} differs from the locked public release")
    releases = []
    for index, (group, sheet, categories, table) in enumerate(table_peaks(inputs/"Table2.xlsx")):
        raw = inputs/(group+".cCRE.browser.sort.bed.gz")
        bed3 = Counter()
        with gzip.open(raw, "rt", encoding="ascii") as stream:
            for row in csv.reader(stream, delimiter="\t"):
                chrom, start, end, _color = row
                bed3[(chrom, int(start), int(end))] += 1
        released_count = sum(bed3.values())
        releases.append(dict(group=group, sheet=sheet, table_categories=categories, table_ccre=sum(table.values()),
            public_browser_ccre=released_count, paper_total=REPORTED_TOTALS[index], raw_sha256=digest(raw),
            same_coordinate_multiset=(table==bed3), sheet_only_rows=sum((table-bed3).values()),
            browser_only_rows=sum((bed3-table).values()), same_reported_size=released_count==REPORTED_TOTALS[index]))
    with native.open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        counts = {}
        for r in reader:
            mask, count = r["mask"], int(r["count"])
            if mask in counts or count < 0:
                raise ValueError(f"Repeated mask or negative count: {mask}")
            counts[mask] = count
    if set(counts) != {format(i,"04b") for i in range(1,16)}:
        raise ValueError("Expected all fifteen membership masks for vRG, oRG, OPC and MG")
    numerical = {m: {"published": c, "computed": counts[m], "equal": c==counts[m]} for m,c in FIG1_SINGLETONS.items()}
    observed = [counts[m] for m in FIG1_COLUMN_ORDER]
    ordered = all(a>=b for a,b in zip(observed,observed[1:]))
    passed = all(r["same_coordinate_multiset"] and r["same_reported_size"] for r in releases)
    passed = passed and all(n["equal"] for n in numerical.values()) and ordered
    return dict(passed=passed, input_order=GROUPS, intersection_table_sha256=digest(native),
                table2_sha256=digest(inputs/"Table2.xlsx"), release_comparisons=releases,
                published_panel="Figure 1e, printed page 796, PDF page 2", published_singletons=numerical,
                published_mask_order=FIG1_COLUMN_ORDER, computed_counts_in_published_order=observed,
                published_memberships_in_descending_computed_order=ordered,
                all_intersection_counts_printed_in_paper=False,
                scope="All four single-set bars carry numeric labels. The other eleven bars supply ranked membership evidence.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--lock", type=Path, default=Path(__file__).resolve().parent
                        / "../../../docs/literature/intervene/P046-REFERENCE-LOCK.json")
    parser.add_argument("--intersections", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        report = compare(args.inputs, args.intersections, args.lock)
        with args.out.open("x", encoding="utf8") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    except (FileNotFoundError,PermissionError) as error:
        parser.exit(3, f"SKIP3. Restore the public inputs and supply a writable output directory. {error}\n")
    except (ValueError,KeyError,OSError) as error:
        parser.exit(2, f"FAIL2. Check the input schema and select a new output path. {error}\n")
    if not report["passed"]:
        parser.exit(2, "FAIL2. Inspect the retained table and figure differences.\n")


if __name__ == "__main__":
    main()
