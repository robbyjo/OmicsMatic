#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify regional founder LD with the pinned public BridgePRS example and PLINK 1.9."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import struct
import zipfile

from check_bridge import ARCHIVE, ROOT, prepare, require, sha
from check_decay import HEADER, PLINK, POP, decode, rows, run


def inputs(folder, archive):
    with zipfile.ZipFile(archive) as z:
        markers = prepare(z, folder)
        # The EAS list in kg_data belongs to a different data set.
        eas = z.read(ROOT.removesuffix("data/1000G_sample/")+"kg_data/eas_ids.txt")
        other = {tuple(line.split()[:2]) for line in eas.splitlines()}
        fam = {tuple(line.split()[:2]) for line in (folder/"all.fam").read_bytes().splitlines()}
        require(len(other) == 504 and other.isdisjoint(fam), "Recheck EAS sample identity")
    body = "".join(f"{pop.upper()}\tall\t{pop}.keep\tNA\n" for pop in POP)
    (folder/"panels.tsv").write_bytes((HEADER+body).encode())

    # Both ends fall on BIM coordinates. Overlapping intervals must share
    # their markers but only contribute once to the panel's filter table.
    regions = {}
    body = "region\tchr\tstart\tend\n"
    for name, chrom, offset in [("chr1a", "1", 0), ("chr1b", "1", 60), ("chr2a", "2", 30)]:
        pos = [int(m[1]) for m in markers if m[0] == chrom]
        start, end = pos[offset], pos[offset+119]
        require(0 < start < end, "Interval boundaries")
        regions[name] = [i for i, m in enumerate(markers) if m[0] == chrom and start <= int(m[1]) <= end]
        body += f"{name}\t{chrom}\t{start}\t{end}\n"
    (folder/"intervals.tsv").write_bytes(body.encode())
    return markers, regions


def classify(marker, calls, positions):
    _, _, _, a1, a2 = marker
    called, het, hom2 = (x.bit_count() for x in calls)
    count2 = het + 2*hom2
    mac = min(count2, 2*called-count2)
    if positions[marker[:2]] > 1:
        status = "SHARED_POSITION"
    elif not {a1.upper(), a2.upper()} <= set("ACGT") or a1.upper() == a2.upper():
        status = "NOT_SNP"
    elif not called:
        status = "NO_CALLS"
    elif mac*10 <= called:  # MAC / (2N) <= 0.05 including exact equality.
        status = "MAF"
    else:
        status = "PASS"
    return status, called, mac, 2*called-count2


def signed(a, b):
    # Flip both variants to A2 counts, preserving the sign of A1 correlation.
    mask = a[0] & b[0]
    n = mask.bit_count()

    def moments(c):
        het, hom = (mask & c[1]).bit_count(), (mask & c[2]).bit_count()
        total = het + 2*hom
        return total, n*(het+4*hom)-total**2

    sx, xx = moments(a)
    sy, yy = moments(b)
    if n < 2 or not xx or not yy:
        return n, math.nan
    xy = sum(i*j*(a[i] & b[j]).bit_count() for i in (1, 2) for j in (1, 2))
    return n, (n*xy-sx*sy)/math.sqrt(xx*yy)


def audit(folder, pop, markers, union, stats):
    actual = [r for r in rows(folder/"filters.tsv") if r["PANEL"] == pop.upper()]
    require(len(actual) == len(union), "Expected one filter record per distinct candidate")
    for i, row in zip(union, actual):
        status, called, mac, _ = stats[i]
        require((row["CHR"], row["BP"], row["SNP"]) == markers[i][:3], "Filter order or identity")
        require((row["STATUS"], int(row["CALLED"]), int(row["MAC"])) == (status, called, mac),
                f"Filter mismatch at {pop} {markers[i][2]}")
        if called:
            require(float(row["MAF"]) == mac/(2*called), "Incorrect MAF")
        else:
            require(row["MAF"] in {"NA", "NaN"}, "No-call site has a frequency")


def grid(path, n, convert):
    values = [[convert(field) for field in line.split("\t")] for line in path.read_text().splitlines()]
    require(len(values) == n and all(len(row) == n for row in values), "Wrong matrix shape")
    return [v for row in values for v in row]


def matrix(folder, pop, name, candidates, markers, calls, stats, plink, summaries, outputs):
    selected = [i for i in candidates if stats[i][0] == "PASS"]
    n = len(selected)
    require(n >= 2, "No polymorphic marker pairs")
    chrom, start = markers[candidates[0]][:2]
    end = markers[candidates[-1]][1]
    key = f"{pop}-{name}"
    # PLINK receives a Python-selected list. No Java output enters its selection.
    extract = key+".ids"
    (folder/extract).write_bytes("".join(markers[i][2]+"\n" for i in reversed(selected)).encode())
    run(folder, [plink, "--bfile", "all", "--keep", pop+".keep", "--extract", extract,
                 "--keep-allele-order", "--r", "square", "bin", "--memory", 256, "--threads", 1,
                 "--out", key])
    reference = folder/(key+".ld.bin")
    fmt = struct.Struct(f"<{n*n}d")
    upstream = fmt.unpack(reference.read_bytes())
    row = summaries[pop.upper(), name]
    expected = dict(CHR=chrom, START=start, END=end, FOUNDERS=1000, CANDIDATES=len(candidates), RETAINED=n)
    require(all(row[k] == str(v) for k, v in expected.items()), f"Region summary {key}")
    rel = Path(row["MATRIX_DIR"])
    require(not rel.anchor and ".." not in rel.parts and rel.parts and str(rel) != "NA", "Matrix directory")
    text, binary = folder/"text"/rel, folder/"bin"/rel
    for path in [text, binary]:
        payload = "plink.ld" if path == text else "plink.ld.bin"
        for file in ("markers.tsv", "paired-n.tsv", payload):
            source = path/file
            outputs[source.relative_to(folder).as_posix()] = sha(source)
    for file in ("markers.tsv", "paired-n.tsv"):
        require(sha(text/file) == sha(binary/file), "Matrix metadata or counts differ by encoding")
    labels = rows(text/"markers.tsv")
    require(len(labels) == n, "Unexpected marker count")
    for k, (i, label) in enumerate(zip(selected, labels), 1):
        _, called, _, count1 = stats[i]
        require(tuple(label[f] for f in ("CHR", "BP", "SNP", "A1", "A2")) == markers[i]
                and label["COUNTED_ALLELE"] == markers[i][3] and int(label["INDEX"]) == k
                and int(label["CALLED"]) == called and float(label["COUNTED_FREQ"]) == count1/(2*called),
                f"Marker metadata at {key} row {k}")
    counts = grid(text/"paired-n.tsv", n, int)
    printed = grid(text/"plink.ld", n, float)
    packed = fmt.unpack((binary/"plink.ld.bin").read_bytes())
    undefined = negative = 0
    largest = 0.
    for k, (a, b, c) in enumerate(zip(upstream, printed, packed)):
        i, j = divmod(k, n)
        paired, exact = signed(calls[selected[i]], calls[selected[j]])
        require(counts[k] == paired, f"Paired calls at {key} {i},{j}")
        if math.isnan(exact):
            require(all(math.isnan(x) for x in (a, b, c)), "Undefined cell became an estimate")
            undefined += 1
        else:
            require(math.isfinite(a) and math.isfinite(b) and b == c, "Nonfinite cell or encoding mismatch")
            error = max(abs(a-b), abs(exact-b), abs(exact-a))
            require(error <= 5e-14, f"Signed correlation at {key} {i},{j}: {a} {b} {exact}")
            largest = max(largest, error)
            negative += b < 0
    require(undefined == int(row["UNDEFINED"]), f"Undefined count at {key}")
    return dict(chr=int(chrom), start=int(start), end=int(end), founders=1000, candidates=len(candidates),
                retained=n, cells=n*n, negative=negative, undefined=undefined, max_abs_error=largest,
                plink_matrix_sha256=sha(reference))


def verify(folder, java, jar, plink, archive):
    require(sha(archive) == ARCHIVE and sha(plink) == PLINK, "Expected pinned BridgePRS 0.1 and PLINK 1.9")
    digest = sha(jar)
    markers, regions = inputs(folder, archive)
    union = sorted(set().union(*regions.values()))
    positions = Counter(m[:2] for m in markers)
    core = [java, "-jar", jar, "plink-tools", "--task", "ld", "--format", "regions",
            "--regions", "intervals.tsv", "--no-config", "--no-log"]
    outputs = {}
    for mode in ("text", "bin"):
        encoding = ["--encoding", "bin"] if mode == "bin" else []
        run(folder, [*core, "--ld-panels", "panels.tsv", "--maf-gt", "0.05", *encoding, "--out", mode])
        for file in ("regions.tsv", "filters.tsv"):
            outputs[mode+"/"+file] = sha(folder/mode/file)
            require(outputs[mode+"/"+file] == outputs["text/"+file], "Regional selection changed by encoding")
    report = rows(folder/"text"/"regions.tsv")
    summaries = {(r["PANEL"], r["REGION"]): r for r in report}
    require(len(report) == len(summaries) == len(POP)*len(regions), "Missing or duplicate regions")
    require(len({r["MATRIX_DIR"] for r in report}) == len(report), "Reused matrix directory")
    require(len(rows(folder/"text"/"filters.tsv")) == len(union)*len(POP), "Unexpected filters")
    cases, filters = {}, {}
    for pop in POP:
        calls = decode(folder, pop, len(markers))
        stats = {i: classify(markers[i], calls[i], positions) for i in union}
        audit(folder/"text", pop, markers, union, stats)
        filters[pop] = dict(Counter(r[0] for r in stats.values()))
        cases[pop] = {name: matrix(folder, pop, name, indices, markers, calls, stats, plink, summaries, outputs)
                      for name, indices in regions.items()}
    require(any(c["negative"] for rs in cases.values() for c in rs.values()), "No negative controls")
    for label, code, args in [("bad", 2, ["--bfile", "all", "--maf-gt", "1"]),
                              ("absent", 3, ["--bfile", "absent", "--maf-gt", "0.05"])]:
        run(folder, [*core, *args, "--out", label], code)
        path = folder/label
        require(("FAIL2" if code == 2 else "SKIP3") in (path/"WARNINGS.md").read_text(encoding="utf8")
                and not list(path.rglob("*.tsv")) and not list(path.rglob("plink.ld*")),
                "Expected a diagnostic and no partial output")
    require(sha(jar) == digest and sha(plink) == PLINK and sha(archive) == ARCHIVE, "Changed validation inputs")
    return dict(status="PASS", population_source="BridgePRS 0.1 public example only",
                plink_sha256=PLINK, archive_sha256=ARCHIVE, outputs=outputs, cases=cases, filters=filters,
                matrix_cells=sum(c["cells"] for rs in cases.values() for c in rs.values()),
                max_abs_error=max(c["max_abs_error"] for rs in cases.values() for c in rs.values()),
                invalid_cutoff_exit=2, missing_input_exit=3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink", "archive", "work", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report path")
    work = args.work.resolve()
    work.mkdir()
    report = verify(work, *(p.resolve(strict=True) for p in (args.java, args.jar, args.plink, args.archive)))
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
