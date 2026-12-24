#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged native coordinate merging and selection with SAMtools 1.24."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from compare_release import COMMIT, FILES


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(cwd, command, expected=0):
    proc = subprocess.run(list(map(str, command)), cwd=cwd, capture_output=True, timeout=180)
    require(proc.returncode == expected,
            f"Expected exit {expected}, got {proc.returncode}: {proc.stderr[-1500:].decode(errors='replace')}")
    return proc.stdout.decode("utf-8").splitlines()


def header_fields(line):
    attributes = [tag.split(":", 1) for tag in line.split("\t")[1:]]
    require(all(len(pair) == 2 for pair in attributes), f"Malformed SAM header {line}")
    require(len(dict(attributes)) == len(attributes), f"Duplicate SAM header field {line}")
    return dict(attributes)


def parse(lines):
    # Compare all tag names, types and values. Preserve record, reference and comment order.
    header, sequences, groups, programs, comments, reads = None, [], {}, {}, [], []
    for line in lines:
        if line.startswith("@HD\t"):
            require(header is None, "Multiple @HD lines")
            header = header_fields(line)
        elif line.startswith("@SQ\t"):
            sequences.append(header_fields(line))
        elif line.startswith(("@RG\t", "@PG\t")):
            records = groups if line.startswith("@RG\t") else programs
            fields = header_fields(line)
            require(fields["ID"] not in records, f"Duplicate identifier in {line}")
            records[fields["ID"]] = fields
        elif line == "@CO" or line.startswith("@CO\t"):
            comments.append(line[4:])
        else:
            row = line.split("\t")
            require(not line.startswith("@") and len(row) >= 11, f"Malformed SAM row {line}")
            require(len({tag[:2] for tag in row[11:]}) == len(row[11:]), "Duplicate optional tag")
            reads.append(row[:11] + sorted(row[11:]))
    require(header is not None, "Missing @HD line")
    return header, sequences, groups, programs, comments, reads


def compare(actual, expected, release=False):
    hd, sq, rg, pg, comments, reads = parse(actual)
    old, old_sq, old_rg, old_pg, old_comments, old_reads = parse(expected)
    # HTSJDK can update VN and make coordinate order explicit on the original fixture.
    require(old.get("SO") == hd.get("SO") or ("SO" not in old and hd.get("SO") == "coordinate"),
            f"Header sort order mismatch: {old} vs {hd}")
    require("VN" in hd and ("VN" not in old or hd["VN"] in (old["VN"], "1.6")), "Unexpected SAM version")
    require({k: v for k, v in hd.items() if k not in ("SO", "VN")} ==
            {k: v for k, v in old.items() if k not in ("SO", "VN")}, "Header metadata mismatch")
    require(sq == old_sq, "Reference metadata or order mismatch")
    require(rg == old_rg, f"Read group metadata mismatch: {rg} vs {old_rg}")
    # The published expected SAM omits @PG only. The direct --no-PG merge retains all input chains.
    if not release:
        require(pg == old_pg, f"Program metadata or parent mismatch: {pg} vs {old_pg}")
    require(comments == old_comments, f"Comments differ: {comments} vs {old_comments}")
    require(len(reads) == len(old_reads), f"Read counts differ: {len(reads)} vs {len(old_reads)}")
    for number, (left, right) in enumerate(zip(reads, old_reads), 1):
        require(left == right, f"Alignment {number} differs: {left} vs {right}")
    lhs = [line for line in actual if not (release and line.startswith("@PG\t"))]
    tag_order = sum(a.split("\t")[11:] != b.split("\t")[11:]
                    for a, b in zip((r for r in lhs if not r.startswith("@")),
                                    (r for r in expected if not r.startswith("@"))))
    return dict(records=len(reads), matched_lines=len(lhs), read_groups=len(rg), programs=len(pg),
                comments=len(comments), actual_hd=hd, expected_hd=old,
                optional_tag_order_differences=tag_order, exact_sam_lines=lhs == expected)


def native(a, root, method, source, dest, flags=(), expected=0):
    run(root, [a.java, "-jar", a.jar, "hts-tools", "--engine", "native", "--method", method,
               "--input", source, "--out", dest, "--no-config", *flags], expected)
    if expected:
        marker = "FAIL2" if expected == 2 else "SKIP3"
        require(marker in (dest / "WARNINGS.md").read_text(encoding="utf-8"), f"Missing {marker} guidance")
        require(not any((dest / n).exists() for n in ("results.tsv", "alignment.bam", "alignment.bai")),
                "Unsuccessful command released a public result")
        return None
    with (dest / "results.tsv").open(encoding="utf-8", newline="") as stream:
        return {r["metric"]: int(r["value"]) for r in csv.DictReader(stream, delimiter="\t")
                if r["metric"] in {"input_files", "input_records", "output_records", "unresolved_input_rg_pg_tags"}}


def lane(path, label, offset):
    # The ten-base hard-clipped query has eight stored bases. The deletion only
    # consumes reference bases. Keep two ties on each strand across the lanes.
    rows = [("first", 99, 10, 60, "2H1S2M1I1M1D3M", 8),
            ("reverse", 83, 10, 60, "10M", 10),
            ("short", 99, 20, 60, "9M", 9),
            ("high", 99, 30, 255, "10M", 10),
            ("ordinary", 0, 40, 60, "10M", 10),
            ("low", 99, 50, 59, "10M", 10),
            ("duplicate", 1123, 60, 60, "10M", 10),
            ("bothReverse", 115, 70, 60, "10M", 10),
            ("second", 129, 80, 60, "10M", 10),
            ("secondary", 256, 86, 60, "10M", 10),
            ("supplementary", 2048, 92, 60, "10M", 10)]
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000",
             f"@RG\tID:lane\tSM:{label}\tPG:align",
             f"@PG\tID:prep\tPN:prep-{label}", f"@PG\tID:align\tPN:align-{label}\tPP:prep"]
    for name, flag, pos, mapq, cigar, n in rows:
        mate = ["=", 200, 0] if flag & 1 else ["*", 0, 0]
        row = [label + name, flag, "chr1", pos + (offset if pos > 10 else 0), mapq, cigar, *mate,
               "A" * n, "I" * n, "RG:Z:lane", "PG:Z:align", "NM:i:1"]
        lines.append("\t".join(map(str, row)))
    path.write_text("\n".join(lines)+"\n", encoding="utf-8", newline="\n")
    return len(rows)


def check(a, root):
    def sam(*argv):
        return run(root, [a.samtools, *argv])

    def read_bam(dest):
        bam = dest / "alignment.bam"
        sam("quickcheck", "-v", bam)
        return sam("view", "-h", "--no-PG", bam)

    def merge(name, lanes, expected, flags=(), unresolved=0, index=False):
        listing = root / (name + ".txt")
        listing.write_text("".join(p.name + "\n" for p in lanes), encoding="utf-8", newline="\n")
        dest = root / name
        opts = ["--seed", "1", *flags]
        if index:
            opts.extend(["--create-index", "true"])
        metrics = native(a, root, "sam-merge", listing, dest, opts)
        output = read_bam(dest)
        result = compare(output, expected)
        require(metrics == dict(input_files=len(lanes), input_records=sum(int(sam("view", "-c", p)[0]) for p in lanes),
                                output_records=result["records"], unresolved_input_rg_pg_tags=unresolved),
                f"Merge metrics differ for {name}: {metrics}")
        if unresolved:
            require((dest / "WARNINGS.md").stat().st_size > 0, "Missing orphan tag warning")
        if index:
            first = next(line.split("\t")[3] for line in expected if not line.startswith("@"))
            indexed = sam("view", "--no-PG", "-X", dest / "alignment.bam", dest / "alignment.bai",
                          f"chr1:{first}-{first}")
            region = [line for line in expected if not line.startswith("@") and line.split("\t")[3] == first]
            require(region and parse([expected[0], *indexed])[-1] == parse([expected[0], *region])[-1],
                    "BAI lookup returned incorrect tied alignments")
        result.update(metrics=metrics, quickcheck=True, indexed_region_checked=index)
        return result, output

    version = sam("--version")[:2]
    require(version == ["samtools 1.24", "Using htslib 1.24"], f"Wrong SAMtools version {version}")
    cases = {}
    release = (a.reference / "merge/2.merge.expected.sam").read_text(encoding="utf-8").splitlines()
    for ext in ("sam", "bam"):
        inputs = []
        for key in "abc":
            path = root / f"test_input_1_{key}.{ext}"
            shutil.copyfile(a.reference / "dat" / path.name, path)
            inputs.append(path)
        baseline = root / f"baseline-{ext}.bam"
        sam("merge", "--no-PG", "-s", "1", "-o", baseline, *inputs)
        oracle = sam("view", "-h", "--no-PG", baseline)
        result, output = merge("official_" + ext, inputs, oracle, unresolved=5)
        result["published"] = compare(output, release, release=True)
        require(result["records"] == 40 and result["read_groups"] == 9, "Release fixture changed")
        cases["official_" + ext] = result

    lanes = [root / "lane A.sam", root / "lane B.sam"]
    size = lane(lanes[0], "A", 0)
    lane(lanes[1], "B", 1)
    baseline = root / "pooled.bam"
    sam("merge", "--no-PG", "-s", "1", "-o", baseline, *lanes)
    cases["ties"], _ = merge("ties", lanes, sam("view", "--no-PG", "-h", baseline), index=True)
    filters = [
        ("exact", ["--exact-mapq", "60"], ["-e", "mapq == 60"]),
        ("length", ["--min-query-length", "10"], ["-m", "10"]),
        ("p068", ["--exact-mapq", "60", "--exclude-flags", "2304"], ["-F", "2304", "-e", "mapq == 60"]),
        ("p187_star", ["--exact-mapq", "255"], ["-e", "mapq == 255"]),
        ("p187_pairs", ["--min-mapq", "30", "--require-flags", "3", "--exclude-flags", "3340"],
         ["-q", "30", "-f", "3", "-F", "3340"]),
        ("combined", ["--min-mapq", "60", "--min-query-length", "10", "--require-flags", "1",
                      "--exclude-flags", "3844", "--require-any-flags", "66", "--exclude-all-flags", "48"],
         ["-q", "60", "-m", "10", "-f", "1", "-F", "3844", "--rf", "66", "-G", "48"]),
    ]
    for name, flags, upstream in filters:
        expected = sam("view", "--no-PG", "-h", *upstream, baseline)
        cases["merge_" + name], _ = merge("merge_" + name, lanes, expected, flags, index=True)
        dest = root / ("view_" + name)
        metrics = native(a, root, "sam-view", lanes[0], dest, flags)
        match = compare(read_bam(dest), sam("view", "--no-PG", "-h", *upstream, lanes[0]))
        require(metrics["input_records"] == size and 0 < match["records"] == metrics["output_records"] < size,
                f"Unexpected selection counts for {name}")
        # The upstream adapter adds its own @PG execution record. Verify all original
        # headers, including the lane's existing PG chain, by removing only the new ID.
        via_adapter = root / ("external_" + name)
        run(root, [a.java, "-jar", a.jar, "hts-tools", "--engine", "upstream", "--method", "sam-view",
                   "--samtools", a.samtools, "--input", lanes[0], "--out", via_adapter, "--no-config", *flags])
        original = [s for s in read_bam(via_adapter)
                    if not (s.startswith("@PG\t") and header_fields(s).get("ID") == "samtools")]
        compare(original, sam("view", "--no-PG", "-h", *upstream, lanes[0]))
        match["upstream_adapter_matched"] = True
        cases["view_" + name] = match
    unsorted = root / "unsorted.sam"
    lines = lanes[1].read_text(encoding="utf-8").splitlines()
    unsorted.write_text("\n".join([*lines, lines[5]]) + "\n", encoding="utf-8", newline="\n")
    for case, path, expected in [("unsorted", unsorted, 2), ("absent", root / "absent.sam", 3)]:
        listing = root / f"{case}.txt"
        listing.write_text(f"{lanes[0].name}\n{path.name}\n", encoding="utf-8", newline="\n")
        native(a, root, "sam-merge", listing, root / ("reject_" + case), ["--seed", "1"], expected)
    return version, cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "samtools", "reference", "report"):
        parser.add_argument("--"+key, required=True, type=Path)
    a = parser.parse_args()
    require(not a.report.exists(), "Choose a new report file")
    a.jar, a.reference = a.jar.resolve(), a.reference.resolve()
    for key in ("java", "samtools"):
        value = shutil.which(str(getattr(a, key)))
        require(value, f"Missing {key} executable")
        setattr(a, key, Path(value).resolve())

    def inputs():
        return dict(jar_sha256=sha(a.jar), samtools_sha256=sha(a.samtools), verifier_sha256=sha(Path(__file__)),
                    reference_sha256={k: sha(a.reference / k) for k in FILES})

    hashes = inputs()
    require(hashes["reference_sha256"] == FILES, "Use the pinned SAMtools regression inputs")
    with tempfile.TemporaryDirectory(prefix="native-sam-merge-") as folder:
        version, cases = check(a, Path(folder).resolve())
    require(hashes == inputs(), "Validation inputs changed during checks")
    report = dict(**hashes, source_commit=COMMIT, runtime=version, cases=cases, failure_exit_checks=[2, 3])
    with a.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print({name: case["records"] for name, case in cases.items()})


if __name__ == "__main__":
    main()
