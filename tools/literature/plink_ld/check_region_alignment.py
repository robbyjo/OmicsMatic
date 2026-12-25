#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Test allele anchoring across three synthetic founder panels with missing calls."""
import argparse
import json
import math
from pathlib import Path
import random
import struct
from check_bridge import require, sha
from check_decay import HEADER, PLINK, rows, run


def write_panel(folder, key, n, ordinal):
    rand = random.Random(62005 + ordinal)
    (folder/f"{key}.fam").write_bytes("".join(f"{key} s{i} 0 0 1 -9\n" for i in range(n)).encode())
    bim, selected, alleles = [], [], {}
    with (folder/f"{key}.bed").open("wb") as bed:
        bed.write(bytes((108, 27, 1)))
        for j in range(36):
            snp = f"v{j}"
            a, b = ("C", "T") if (j+ordinal) % 3 else ("T", "C")
            bim.append(f"1 {snp} 0 {j+1} {a} {b}\n")
            calls = [rand.randrange(3) if rand.random() > 0.16 else None for _ in range(n)]
            if (j+ordinal) % 7 == 0:
                calls = [0]*n
            packed = sum({2:0, 1:2, 0:3, None:1}[v] << (2*i) for i, v in enumerate(calls))
            bed.write(packed.to_bytes((n+3)//4, "little"))
            observed = [x for x in calls if x is not None]
            total = sum(observed)
            if min(total, 2*len(observed)-total)*10 > len(observed):
                selected.append(snp)
                alleles[snp] = a, b, total, len(observed), calls
    (folder/f"{key}.bim").write_bytes("".join(bim).encode())
    (folder/f"{key}.ids").write_bytes("".join(s+"\n" for s in selected).encode())
    return selected, alleles


def verify(folder, java, jar, plink):
    require(sha(plink) == PLINK, "Use the pinned PLINK 1.9 executable")
    panels = {}
    for ordinal, n in enumerate((41, 59, 73)):
        name = "frame"+str(ordinal+1)
        panels[name] = write_panel(folder, name, n, ordinal)
        run(folder, [plink, "--bfile", name, "--extract", name+".ids", "--keep-allele-order",
                     "--r", "square", "bin", "--threads", 1, "--memory", 256, "--out", name+"-ref"])
    (folder/"manifest.tsv").write_bytes((HEADER+"".join(f"{p}\t{p}\tNA\tNA\n" for p in panels)).encode())
    (folder/"loci.tsv").write_bytes(b"region\tchr\tstart\tend\nall\t1\t1\t36\n")
    run(folder, [java, "-jar", jar, "plink-tools", "--task", "ld", "--format", "regions",
                 "--regions", "loci.tsv", "--ld-panels", "manifest.tsv", "--maf-gt", "0.05",
                 "--allele-order", "first", "--out", "aligned", "--no-log", "--no-config"])
    results = folder/"aligned"
    anchors = {}
    cells = flips = 0
    max_error = 0.
    for row, panel in zip(rows(results/"regions.tsv"), panels, strict=True):
        require(row["PANEL"] == panel, "Panel order")
        selected, alleles = panels[panel]
        n = len(selected)
        dest = results/row["MATRIX_DIR"]
        ref = struct.unpack(f"<{n*n}d", (folder/(panel+"-ref.ld.bin")).read_bytes())
        oriented = []
        for info, snp in zip(rows(dest/"markers.tsv"), selected, strict=True):
            a, b, total, called, _ = alleles[snp]
            counted = anchors.setdefault(snp, a)
            require(info["SNP"] == snp and info["COUNTED_ALLELE"] == counted, "Counted allele")
            freq = (total if a == counted else 2*called-total)/(2*called)
            require(float(info["COUNTED_FREQ"]) == freq, "Effect frequency")
            oriented.append(1 if a == counted else -1)
        got = (dest/"plink.ld").read_text().split()
        ns = (dest/"paired-n.tsv").read_text().split()
        for k, (r, count, baseline) in enumerate(zip(got, ns, ref, strict=True)):
            i, j = divmod(k, n)
            expected_n = sum(a is not None and b is not None for a, b in
                             zip(alleles[selected[i]][4], alleles[selected[j]][4], strict=True))
            require(int(count) == expected_n, "Pairwise denominator")
            product = oriented[i]*oriented[j]
            error = abs(float(r)-baseline*product)
            require(math.isfinite(error) and error < 5e-14, "Signed alignment mismatch")
            max_error = max(max_error, error)
            flips += product == -1
            cells += 1
    require(flips and len(anchors) == 36 and anchors["v0"] == "C", "First passing panel must anchor v0")
    return dict(status="PASS", cells=cells, sign_inversions=flips, max_abs_error=max_error,
                founder_counts=[41, 59, 73], unique_ids=len(anchors), plink_sha256=sha(plink))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink", "work", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Use a new output")
    folder = args.work.resolve()
    folder.mkdir()
    result = verify(folder, *[p.resolve(strict=True) for p in (args.java, args.jar, args.plink)])
    with args.out.open("x", encoding="utf8", newline="\n") as fp:
        json.dump(result, fp, sort_keys=True, indent=2, allow_nan=False)
        fp.write("\n")
