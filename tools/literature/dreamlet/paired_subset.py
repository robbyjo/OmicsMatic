"""Select an independent patient/condition-stratified slice for the P092 mixed model.

Interpolate biopsy midpoints from the verified coordinate windows produced by
study_subset.py. Keep complete cells only from each requested terminal ileum biopsy.
"""
import bisect
import csv
import itertools
import json
from pathlib import Path
import hashlib
import study_subset as source


def main():
    ids = Path("scATAC_peak_matrix_col_cellIDs.txt").read_text().splitlines()
    peaks = Path("scATAC_peak_matrix_row_peaks.txt").read_text().splitlines()
    with open("scATAC_cell_metadata.csv", newline="") as infile:
        meta = {r[""]: r for r in csv.DictReader(infile)}
    rows = {r: i for i, r in enumerate((r for r, p in enumerate(peaks, 1) if p.startswith("chr22:")), 1)}
    anchors = [(1, 0)]
    for receipt in json.loads(Path("crohn-subset/ranges.json").read_text())["ranges"]:
        anchors.append(((receipt["first_column"] + receipt["last_column"]) // 2, receipt["start"] + receipt["bytes"] // 2))
    anchors.append((len(ids), source.TOTAL - 1))
    columns = [x[0] for x in anchors]
    samples = {}
    for i, name in enumerate(ids, 1):
        r = meta[name]
        if r["biopsy_location"] == "TI" and r["inflammation_status"] in ("nonInf", "adjInf"):
            samples.setdefault(r["Sample_ID"], []).append(i)
    output = Path("crohn-paired")
    output.mkdir(exist_ok=True)
    if any(output.iterdir()):
        raise FileExistsError("Use a new or empty crohn-paired output directory")
    source.WIDTH = 24 * 1024**2
    selected = []
    entries = []
    receipts = []
    for sample, ix in samples.items():
        pos = ix[len(ix) // 2]
        j = bisect.bisect_right(columns, pos)
        (a, u), (b, v) = anchors[j-1:j+1]
        # Index probes correct for large differences in fragments per cell across biopsies.
        for _ in range(16):
            center = max(u+1, min(v-1, u + (v-u)*(pos-a)//(b-a)))
            source.WIDTH = 4096
            probe = source.get_window(center)
            col = int(probe.splitlines()[1].split()[1])
            if abs(col-pos) <= 12:
                break
            if col < pos:
                a,u = col,center
            else:
                b,v = col,center
        else:
            raise ValueError(f"Could not locate target column for {sample}")
        source.WIDTH = 24 * 1024**2
        start = max(0,min(source.TOTAL-source.WIDTH, center-source.WIDTH//2))
        data = source.get_window(start)
        lines = data[data.index(b"\n")+1:data.rindex(b"\n")].splitlines()
        first, last = (int(line.split()[1]) for line in (lines[0], lines[-1]))
        before = len(selected)
        for col, records in itertools.groupby((tuple(map(int, x.split())) for x in lines),key=lambda r:r[1]):
            if col in (first, last) or meta[ids[col-1]]["Sample_ID"] != sample:
                continue
            selected.append(ids[col-1])
            for gene, _, val in records:
                if gene in rows:
                    entries.append((rows[gene], len(selected), val))
        if len(selected) == before:
            raise ValueError(f"No complete cells from requested biopsy {sample}")
        receipts.append(dict(sample=sample, cells=len(selected)-before, start=start, bytes=len(data),
                             sha256=hashlib.sha256(data).hexdigest()))
    assert len(set(selected)) == len(selected)
    (output/"ranges.json").write_text(json.dumps(receipts,indent=2)+"\n")
    (output/"features.tsv").write_text("\n".join(peaks[i-1] for i in rows)+"\n")
    with (output/"matrix.mtx").open("w") as out:
        out.write(f"%%MatrixMarket matrix coordinate integer general\n{len(rows)} {len(selected)} {len(entries)}\n")
        out.writelines(f"{i} {j} {v}\n" for i,j,v in entries)
    with (output/"cells.tsv").open("w",newline="") as out:
        w=csv.writer(out,delimiter="\t",lineterminator="\n")
        w.writerow(["cell","sample","cluster","patient","inflammation_status"])
        for name in selected:
            r=meta[name]
            w.writerow([name,r["Sample_ID"],r["cluster_label1"],r["Patient_ID"],r["inflammation_status"]])
    print(len(samples), len(rows), len(selected), len(entries))


if __name__ == "__main__":
    main()
