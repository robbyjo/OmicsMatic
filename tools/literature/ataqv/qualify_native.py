"""Compare native BAM/peak metrics with four unchanged ataqv 1.0.0 human controls."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def numeric(actual, expected):
    if expected is None:
        assert actual == "NA", (actual, expected)
        return 0
    observed = float(actual)
    assert math.isclose(observed, expected, rel_tol=3e-13, abs_tol=1e-14), (actual, expected)
    return abs(observed - expected)


def compare(table_dir, reference_file, peaks_requested, tss=False):
    original = {s["metrics"]["name"]: s["metrics"] for s in json.loads(reference_file.read_text())}
    summary = list(rows(table_dir / "metrics.tsv"))
    assert {s["group"] for s in summary} == original.keys()
    scalars = 0
    raw_errors = {}
    for row in summary:
        m = original[row["group"]]
        for key, actual in row.items():
            if key in ("group", "paired_and_mapped_reads"):
                continue
            if key == "frip":
                expected = m["hqaa_in_peaks"] / m["hqaa"] if peaks_requested and m["hqaa"] else None
            else:
                assert key in m, key
                expected = m[key]
            error = numeric(actual, expected)
            raw_errors[key] = max(raw_errors.get(key, 0), error)
            scalars += 1
        assert ("tss_enrichment" in row) == tss
    schemas = {
        "fragment-lengths.tsv": ("fragment_length_counts", ("fragment_length", "read_count", "fraction_of_all_reads")),
        "mapq.tsv": ("mapq_counts", ("mapq", "read_count")),
        "peaks.tsv": ("peaks", ("name", "overlapping_hqaa", "territory")),
    }
    topology = {}
    for file, (array, fields) in schemas.items():
        positions = {group: 0 for group in original}
        number_values = 0
        max_error = 0
        for row in rows(table_dir / file):
            group = row["group"]
            upstream = original[group][array][positions[group]]
            assert len(upstream) == len(fields)
            positions[group] += 1
            for field, value in zip(fields, upstream, strict=True):
                if field == "name":
                    assert row[field] == value, (row, upstream)
                else:
                    max_error = max(max_error, numeric(row[field], value))
                number_values += 1
        for group, pos in positions.items():
            assert pos == len(original[group][array] or []), (group, file, pos)
        topology[array] = {"ordered_rows": sum(positions.values()), "checked_values": number_values,
                           "max_absolute_numeric_error": max_error}
    return {"groups": len(summary), "scalar_comparisons": scalars,
            "largest_scalar_absolute_error": max(raw_errors.values()),
            "scalar_columns": sorted(raw_errors),
            "distributions": topology,
            "source_json_sha256": digest(reference_file),
            "table_sha256": {p.name: digest(p) for p in sorted(table_dir.glob("*.tsv"))},
            "per_group": {group: {key: m[key] for key in ("total_reads", "hqaa", "hqaa_in_peaks",
                "hqaa_overlapping_peaks_percent", "total_peaks", "median_mapq")} for group, m in original.items()}}


def run(argv, log):
    with log.open("w") as stream:
        subprocess.run([str(x) for x in argv], stdout=stream, stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "testdata", "direct", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--exe", type=Path, required=True)
    args = parser.parse_args()
    td = args.testdata.resolve()
    output = args.out.resolve()
    output.mkdir(parents=False, exist_ok=False)
    results = {}
    for name in ("pooled", "groups", "single", "plain"):
        single = name == "single"
        bam = td / ("SRR891275.bam" if single else "test.bam")
        flags = ["--bam", bam, "--organism", "human"]
        if name in ("pooled", "plain"):
            flags += ["--ignore-read-groups", "--name", "primary" if name == "pooled" else "controls"]
        if name != "plain":
            flags += ["--peaks", td / ("SRR891275.peaks.gz" if single else "test.peaks.gz")]
            if not single:
                for fn in ("exclude.dac.bed.gz", "exclude.duke.bed.gz"):
                    flags += ["--exclude", td / fn]
        dest = output / name
        run(["java", "-Xmx2g", "-jar", args.jar, "ataqv", "metrics", *flags, "--out", dest], output / (name + ".log"))
        results[name] = compare(dest, args.direct / (name + ".json"), name != "plain")
    results["discriminating"] = synthetic(args, output)
    all_inputs = ["test.bam", "test.peaks.gz", "SRR891275.bam", "SRR891275.peaks.gz", "exclude.dac.bed.gz", "exclude.duke.bed.gz"]
    result = {"status": "PASS", "jar_sha256": digest(args.jar), "driver_sha256": digest(Path(__file__)),
              "upstream_tag": "1.0.0", "upstream_commit": "0c9571f6fd50cb31482c90e407e6f0b95843b028",
              "reference_bam_and_bed_sha256": {n: digest(td / n) for n in all_inputs}, "results": results,
              "scope": "Native read/fragment/MAPQ/peak counts and ratios. TSS is independently qualified. Native paired_and_mapped_reads is a source text-report diagnostic outside original JSON."}
    (output / "NATIVE-COMPARISON.json").write_text(json.dumps(result, indent=2) + "\n")
    print({name: result["groups"] for name, result in results.items()})

def synthetic(args, output):
    support = output / "discriminating-inputs"
    support.mkdir()
    sam = support / "flags.sam"
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:10000", "@SQ\tSN:chrM\tLN:10000", "@SQ\tSN:chrX\tLN:10000"]
    records = """abuts 99 chr1 21 60 10M = 150 140
two-hits 99 chr1 23 60 10M = 150 140
dup 1123 chr1 23 60 10M = 150 140
short 99 chr1 71 30 10M = 105 50
reverse 147 chr1 105 30 10M = 71 -50
long 99 chr1 131 60 10M = 271 150
splice 99 chr1 200 60 5M10N5M = 270 90
soft 99 chr1 190 60 2S8M = 250 80
very-long 99 chr1 71 60 10M = 1300 1300
under-mapq 99 chr1 71 29 10M = 140 90
zero-mapq 99 chr1 71 0 10M = 140 90
secondary 355 chr1 71 60 10M = 140 90
supplementary 2147 chr1 71 60 10M = 140 90
qc-first 611 chr1 71 60 10M = 140 90
unpaired 0 chr1 80 60 10M * 0 0
mate-unmapped 73 chr1 83 60 10M = 83 0
unmapped 77 * 0 0 * * 0 0
rf 83 chr1 71 60 10M = 140 90
ff 67 chr1 71 60 10M = 140 90
rr 115 chr1 71 60 10M = 140 90
different 97 chr1 71 60 10M chrX 140 0
too-far 97 chr1 71 60 10M = 1670 1600
improper 97 chr1 71 60 10M = 140 90
mito 99 chrM 71 60 10M = 140 90
mito-dup 1123 chrM 71 60 10M = 140 90
allosomic 99 chrX 71 60 10M = 140 90
zero-coordinate 99 chr1 1 60 10M = 140 150""".splitlines()
    lines += ["\t".join(row.split() + ["AAAAAAAAAA", "IIIIIIIIII"]) for row in records]
    sam.write_text("\n".join(lines) + "\n")
    bam = support / "flags.bam"
    run(["samtools", "view", "-b", "-o", bam, sam], support / "samtools.log")
    peaks = support / "peaks.bed"
    peaks.write_text("chr1\t10\t20\tpre\nchr1\t20\t30\tpost\nchr1\t21\t35\tmultiple\n"
                     "chr1\t75\t77\tcentral\nchr1\t132\t134\tmasked\nchr1\t207\t209\tintron\nchrX\t10\t20\tx\n")
    exclude = support / "exclude.bed"
    exclude.write_text("chr1\t130\t134\tdeny\n")
    reference = support / "original.json"
    run([args.exe, "--peak-file", peaks, "--excluded-region-file", exclude, "--ignore-read-groups",
         "--name", "flags", "--metrics-file", reference, "human", bam], support / "original.log")
    target = output / "discriminating"
    run(["java", "-jar", args.jar, "ataqv", "metrics", "--bam", bam, "--organism", "human", "--peaks",
         peaks, "--exclude", exclude, "--ignore-read-groups", "--name", "flags", "--out", target], support / "native.log")
    result = compare(target, reference, True)
    m = json.loads(reference.read_text())[0]["metrics"]
    assert m["qcfailed_reads"] == m["reads_with_mate_too_distant"] == m["reads_mapped_and_paired_but_improperly"] == 1
    assert m["ff_reads"] == m["rf_reads"] == m["rr_reads"] == 1
    assert m["total_mitochondrial_reads"] == 2 and m["duplicate_mitochondrial_reads"] == 1
    assert m["maximum_proper_pair_fragment_size"] == 1300 and m["total_reads"] == len(records)
    result["sam_sha256"] = digest(sam)
    return result


if __name__ == "__main__":
    main()
