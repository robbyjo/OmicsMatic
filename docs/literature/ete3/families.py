# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit family identifiers and retrieve eight predetermined ocean-only size strata."""
import csv
import hashlib
import json
from pathlib import Path
import re
import tarfile

SIZES = (5, 6, 7, 8, 10, 12, 15, 20)


def select(folder, out):
    out.mkdir()
    with (folder / "FESNov_fams_stats.tab").open() as f:
        stats = {r["code"]: (int(r["n_members"]), int(r["max_prot_seq_len"]))
                 for r in csv.DictReader(f, delimiter="\t")}
    if len(stats) != 404085:
        raise ValueError("Expected the published P017 family table")
    chosen = {}
    inventory = {}
    for source, prefix, ext in (("fasta", "fasta/", ".faa"), ("trees", "trees/", ".nw")):
        seen = set()
        ignored = []
        with tarfile.open(folder / ("FESNov_families." + source + ".tar.gz"), "r|gz") as tar:
            for item in tar:
                if not item.isfile():
                    continue
                name = item.name
                code = name[len(prefix):-len(ext)]
                if not (name == prefix + code + ext and re.fullmatch(r"NOV[A-Za-z0-9]+", code)):
                    ignored.append(name)
                    continue
                if code not in stats or code in seen:
                    raise ValueError(f"Unexpected or repeated family {code}")
                seen.add(code)
                n, size = stats[code]
                if n not in SIZES:
                    continue
                if source == "fasta":
                    if n in chosen or size > 450:
                        continue
                    data = tar.extractfile(item).read()
                    if data.count(b">Ocean@") != n:
                        continue
                    chosen[n] = code
                elif chosen.get(n) == code:
                    data = tar.extractfile(item).read()
                else:
                    continue
                (out / (code + ext)).write_bytes(data)
        inventory[source] = {"families": len(seen), "other_files_ignored": ignored}
        if seen != stats.keys():
            raise ValueError(f"Incomplete {source} archive")
    if set(chosen) != set(SIZES):
        raise ValueError(f"Incomplete sample {chosen}")
    families = {}
    for n in SIZES:
        code = chosen[n]
        families[code] = dict(members=n, max_length=stats[code][1],
                              sha256={ext: hashlib.sha256((out / (code + ext)).read_bytes()).hexdigest()
                                      for ext in (".faa", ".nw")})
    return {"inventory": inventory, "families": families}


if __name__ == "__main__":
    import sys
    print(json.dumps(select(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
