# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the pinned external SVRare interval routine on synthetic fixture rows."""
import csv
import hashlib
import json
from pathlib import Path
import runpy
import sys

import numpy
import scipy
import sklearn


def main():
    source = Path(sys.argv[1])
    if hashlib.sha256(source.read_bytes()).hexdigest() != "86d47d6d831ed6cc8fb8d3ccbaed16a5eae0fabd587c6a0cac9737a428c92290":
        raise ValueError("Provide the original lib/interval.py from Oxford-Eye/SVRare-GEL c77d9e5")
    upstream = runpy.run_path(str(source))
    by_chrom = {}
    with Path("calls.tsv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["sv_id"].split(":")[0] != "MantaINV":
                continue
            chrom = row["chrom"].removeprefix("chr")
            event = upstream["Interval_base"](chrom, int(row["start"]), int(row["end"]))
            event.call = row["sv_id"]
            by_chrom.setdefault(chrom, []).append(event)
    clusters = []
    for chrom, calls in by_chrom.items():
        # query/report_gene.py supplies each event class to Group.cluster.
        # R029 uses 80% overlap, i.e. distance 0.2.
        group = upstream["Group"](calls)
        for cluster in group.cluster(eps=0.2).values():
            clusters.append([i.call for i in cluster.intervals])
    result = dict(clusters=clusters, runtime=dict(python=sys.version.split()[0],
                  numpy=numpy.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__))
    Path("reference.json").write_text(json.dumps(result), encoding="utf-8")


if __name__ == "__main__":
    main()
