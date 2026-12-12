"""Small numeric score tables to distinguish the two published DEM adjustment conventions."""
import csv
from pathlib import Path
import sys


def create(out):
    out.mkdir(parents=True, exist_ok=False)
    motifs = ["up", "boundary", "ties", "down", "equal", "zeros", "zero_background", "zero_foreground",
              "equal_threshold", "low_effect", "split", "no_ties"]
    with (out / "scores.tsv").open("w", newline="") as sf, (out / "regions.tsv").open("w", newline="") as rf:
        sw = csv.writer(sf, delimiter="\t", lineterminator="\n")
        rw = csv.writer(rf, delimiter="\t", lineterminator="\n")
        sw.writerow(["region_id", *motifs]); rw.writerow(["contrast","group","region_id"])
        for j in range(64):
            fg = j < 32
            i = j % 32
            label = "foreground" if fg else "background"
            name = "chr1:{}-{}".format(j*100+1, j*100+81)
            values = [5 + i % 3 if fg else i % 2, 3 if fg else 1,
                      [0,3,4,5][i%4] if fg else [0,0,1,2][i%4],
                      1 if fg else 7, 3, 0, (i%3)+1 if fg else 0, 0 if fg else (i%3)+1,
                      4 if fg else 2, 2 + (i % 3 == 0) if fg else 2 + (i % 4 == 0),
                      (5 if i%2 else 1) if fg else (4 if i%2 else 2), i + 0.25 if fg else i + 0.75]
            sw.writerow([name,*values]); rw.writerow(["control",label,name])


if __name__ == "__main__":
    create(Path(sys.argv[1]))
