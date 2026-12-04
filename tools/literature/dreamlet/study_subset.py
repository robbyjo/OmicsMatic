"""Recover complete cells from predetermined windows of the deposited P092 count matrix.

Run beside scATAC_cell_metadata.csv and both scATAC_peak_matrix identifier files.
The downloaded ranges are mutually disjoint. Edge cells are always discarded.
"""
import csv
import hashlib
import itertools
import json
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

ROOT = "https://zenodo.org/api/records/21508422/files/scATAC_peak_matrix.mtx/content"
TOTAL = 25_601_059_021
WIDTH = 8 * 1024**2
WINDOWS = 40


def get_window(start):
    end = start + WIDTH - 1
    for attempt in range(6):
        try:
            request = Request(ROOT, headers={"Range": f"bytes={start}-{end}"})
            with urlopen(request, timeout=120) as response:
                if response.status != 206 or response.headers["Content-Range"] != f"bytes {start}-{end}/{TOTAL}":
                    raise ValueError("Unexpected archive generation or byte range")
                data = response.read(WIDTH + 1)
            if len(data) != WIDTH:
                raise ValueError("Incomplete range")
            return data
        except (HTTPError, URLError, TimeoutError) as error:
            if isinstance(error, HTTPError) and error.code not in (429, 500, 502, 503, 504):
                raise
            if attempt == 5:
                raise
            wait = int(getattr(error, "headers", {}).get("Retry-After", 10) or 10)
            time.sleep(max(wait, 2**attempt))


def main():
    peaks = Path("scATAC_peak_matrix_row_peaks.txt").read_text().splitlines()
    ids = Path("scATAC_peak_matrix_col_cellIDs.txt").read_text().splitlines()
    assert (len(peaks), len(ids)) == (557310, 178030)
    with open("scATAC_cell_metadata.csv", newline="") as stream:
        metadata = {r[""]: r for r in csv.DictReader(stream)}
    selected_peaks = {i: name for i, name in enumerate(peaks, 1) if name.startswith("chr22:")}
    row_index = {i: j for j, i in enumerate(selected_peaks, 1)}
    output = Path("crohn-subset")
    output.mkdir()
    (output / "features.tsv").write_text("\n".join(selected_peaks.values()) + "\n")
    received = []
    cells = []
    entries = 0
    previous = 0
    body = output / "body.part"
    with body.open("w") as out:
        for window in range(WINDOWS):
            start = TOTAL * (2 * window + 1) // (2 * WINDOWS)
            data = get_window(start)
            lines = data[data.index(b"\n") + 1:data.rindex(b"\n")].splitlines()
            groups = itertools.groupby((tuple(map(int, x.split())) for x in lines), key=lambda r: r[1])
            first = int(lines[0].split()[1])
            last = int(lines[-1].split()[1])
            if not previous < first < last:
                raise ValueError("Unexpected input column order")
            for col, rows in groups:
                if col in (first, last):
                    continue
                if col <= previous:
                    raise ValueError("Matrix is not sorted by cell")
                previous = col
                cells.append(ids[col - 1])
                for feature, _, value in rows:
                    if feature in row_index:
                        out.write(f"{row_index[feature]} {len(cells)} {value}\n")
                        entries += 1
            received.append(dict(start=start, bytes=len(data), first_column=first, last_column=last,
                                 sha256=hashlib.sha256(data).hexdigest()))
    with (output / "matrix.mtx").open("wb") as dest, body.open("rb") as counts:
        import shutil
        dest.write(f"%%MatrixMarket matrix coordinate integer general\n{len(row_index)} {len(cells)} {entries}\n".encode())
        shutil.copyfileobj(counts, dest)
    body.unlink()
    with (output / "cells.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell", "sample", "cluster", "patient", "inflammation_status"])
        for cell in cells:
            r = metadata[cell]
            writer.writerow([cell, r["Sample_ID"], r["cluster_label1"], r["Patient_ID"], r["inflammation_status"]])
    (output / "ranges.json").write_text(json.dumps(dict(url=ROOT, source_size=TOTAL,
        archive_md5="0a6d4f8f403eca0d02fac16371eb835e", ranges=received), indent=2) + "\n")
    print(len(row_index), len(cells), entries)


if __name__ == "__main__":
    main()
