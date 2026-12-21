# SPDX-License-Identifier: GPL-3.0-or-later
"""Check all pair counts, threshold decisions and selected IDs on the public GEUVADIS chr18 panel."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

from verify import COUNTS, HEADER, IDS, UPSTREAM, check_run, ratio, require, run, sha


def check_pairs(folder):
    pair_count = flagged = 0
    max_error = 0.0
    edges = []
    fam = [tuple(line.split()[:2]) for line in (folder/"panel.fam").read_text().splitlines()]
    require(len(fam) == len(set(fam)) == 445, "Unexpected FAM population")
    expected = [(*fam[i], *fam[j]) for i in range(len(fam)) for j in range(i)]
    with (folder/"source.kin0").open() as src, (folder/"native/pairs.tsv").open() as native:
        require(next(src).split() == UPSTREAM, "Unexpected reference header")
        table = csv.DictReader(native, delimiter="\t")
        require(table.fieldnames == HEADER, "Unexpected Java header")
        for fields, row, ids in zip(src, table, expected, strict=True):
            p = fields.split()
            require(tuple(p[:4]) == tuple(row[k] for k in IDS) == ids, "Pair misalignment")
            counts = tuple(map(int, p[4:9]))
            require(counts == tuple(int(row[k]) for k in COUNTS), "Genotype counts disagree")
            num, den = ratio(counts, False)
            require(den > 0 and (num, den) == (int(row["NUMERATOR"]), int(row["DENOMINATOR"])),
                    "Unexpected kinship ratio")
            estimate = num / den
            err = abs(float(p[9]) - estimate)
            tolerance = 0 if num == 0 else 0.5001 * 10 ** (math.floor(math.log10(abs(estimate))) - 5)
            require(err <= tolerance + 2e-15 and float(row["KINSHIP"]) == estimate, "Kinship differs")
            max_error = max(max_error, err)
            delta = 10000 * num - 884 * den
            require(row["COMPARISON"] == ("ABOVE" if delta > 0 else "BELOW" if delta < 0 else "EQUAL")
                    and row["DECISION"] == ("FLAG" if delta > 0 else "PASS"), "Threshold disagreement")
            pair_count += 1
            if delta > 0:
                flagged += 1
                edges.append((ids[:2], ids[2:]))

    def id_list(path):
        with path.open() as stream:
            require(next(stream).lstrip("#").split() == ["FID", "IID"], "Unexpected ID table header")
            return [tuple(line.split()) for line in stream]

    retained = id_list(folder/"native/keep.tsv")
    dropped = id_list(folder/"native/remove.tsv")
    require(retained == id_list(folder/"selection.king.cutoff.in.id")
            and dropped == id_list(folder/"selection.king.cutoff.out.id"), "Pruning results disagree")
    require(len(retained) + len(dropped) == len(fam) and set(retained + dropped) == set(fam),
            "Selection incomplete")
    require(all(a in dropped or b in dropped for a, b in edges), "Conflict in retained panel")
    require(len(edges) > 0 and len(dropped) > 0, "Expected to exercise pruning")
    return dict(samples=len(fam), pairs=pair_count, flagged=flagged, kept=len(retained),
                removed=len(dropped), max_absolute_difference_from_printed_kinship=max_error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["java", "jar", "plink2", "refs", "work"]:
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    folder, jar, java, exe, refs = (p.resolve() for p in (args.work, args.jar, args.java, args.plink2, args.refs))
    tools = Path(__file__).resolve().parents[1]
    lock = json.loads((tools/"plink-runtime-lock.json").read_text(encoding="utf-8"))
    require(sha(exe) == lock["archives"]["plink2"]["members"]["plink2.exe"], "Check PLINK 2 build")
    pins = json.loads((tools/"plink_het/references.json").read_text(encoding="utf-8"))["sources"]
    sources = {k: sha(refs/k) for k in pins if k.startswith("GEUVADIS.")}
    require(len(sources) == 3 and all(pins[k]["sha256"] == v for k, v in sources.items()),
            "Restore all three pinned GEUVADIS files")
    prefix, = [(refs/k).with_suffix("") for k in sources if k.endswith(".pgen")]
    folder.mkdir(parents=True)
    plink = [exe, "--threads", "1", "--memory", "800"]
    run(folder, [*plink, "--pfile", prefix, "--make-bed", "--out", "panel"])
    run(folder, [*plink, "--bfile", "panel", "--make-king-table", "counts",
                 "cols=fid,id,nsnp,hethet,ibs0,ibs1,kinship", "--out", "source"])
    run(folder, [*plink, "--bfile", "panel", "--king-cutoff", "0.0884", "--out", "selection"])
    run(folder, [java, "-jar", jar, "plink-tools", "--task", "king", "--bfile", "panel",
                 "--cutoff", "0.0884", "--boundary", "gt", "--selection", "prune", "--out", "native"])
    inputs = [folder/("panel." + k) for k in ("bed", "bim", "fam")]
    check_run(folder/"native", 0, inputs)
    with inputs[1].open() as bim:
        markers = sum(1 for line in bim if line.strip())
    require(markers == 367759, "Unexpected marker population")
    report = check_pairs(folder)
    report.update(jar_sha256=sha(jar), plink2_sha256=sha(exe), sources=sources,
                  verifier_sha256=sha(Path(__file__)), shared_sha256=sha(tools/"king_native/verify.py"),
                  markers=markers, cutoff="0.0884", boundary="gt",
                  study_scope="Public single-chromosome software comparison only",
                  outputs={k: sha(folder/"native"/k) for k in
                           ("pairs.tsv", "pruning.tsv", "keep.tsv", "remove.tsv")})
    (folder/"panel.json").write_bytes((json.dumps(report, sort_keys=True, indent=2) + "\n").encode())
    print(report["pairs"], "pairs,", report["kept"], "retained,", report["removed"], "removed")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} and retry in a new directory.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check inputs and builds. Use a fresh work directory.", file=sys.stderr)
        sys.exit(2)
