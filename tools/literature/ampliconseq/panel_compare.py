"""Compare every emitted panel group and both BED coordinate sets to tagged CRUK ampliconseq 1.0."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked(command, log):
    with log.open("wb") as out:
        subprocess.run([str(x) for x in command], stdout=out, stderr=subprocess.STDOUT, check=True)


def run(jar, source, rscript, panel, index, dest, java):
    dest.mkdir(parents=True, exist_ok=False)
    rfile = source / "bin/create_non_overlapping_amplicon_groups.R"
    if sha(rfile) != "c5c1cbad5dd5b8563d571608afd78d898935903cbea54ff72e609a6371057aa1":
        raise ValueError("Expected the unmodified upstream grouping script from release 1.0")
    original = dest / "original"
    original.mkdir()
    native = dest / "native"
    checked([rscript, rfile, "--amplicons", panel, "--reference-sequence-index", index,
             "--output", original / "amplicon_groups.tsv", "--amplicon-bed-prefix",
             original / "amplicons", "--target-bed-prefix", original / "targets"], dest / "original.log")
    checked([java, "-jar", jar, "ampliconseq", "group-targets", "--amplicons", panel,
             "--reference-index", index, "--out", native], dest / "native.log")
    original_files = {p.name for p in original.iterdir()}
    native_files = {p.name for p in native.iterdir() if p.suffix in (".bed", ".tsv")}
    if not original_files or native_files != original_files:
        raise ValueError("Expected the same complete sets of tables and BED files")
    mismatches = []
    byte_matches = 0
    for name in sorted(original_files):
        a, b = original / name, native / name
        if sha(a) == sha(b):
            byte_matches += 1
            continue
        with a.open(encoding="utf8", newline="") as fa, b.open(encoding="utf8", newline="") as fb:
            if list(csv.reader(fa, delimiter="\t")) != list(csv.reader(fb, delimiter="\t")):
                mismatches.append(name)
    if mismatches:
        raise ValueError("Different table fields or order: " + ", ".join(mismatches))
    with (native / "amplicon_groups.tsv").open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    groups = {int(row["Group"]) for row in rows}
    assert groups == set(range(1, max(groups) + 1)) and len(native_files) == 1 + 2 * len(groups)
    result = {"status": "PASS", "upstream_release": "1.0", "script_sha256": sha(rfile),
              "jar_sha256": sha(jar), "amplicons_sha256": sha(panel), "reference_index_sha256": sha(index),
              "panel_amplicons": len(rows), "chromosomes": len({r["Chromosome"] for r in rows}),
              "groups": len(groups), "fully_matched_tables": len(native_files), "byte_identical_tables": byte_matches}
    (dest / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "source", "amplicons", "reference-index", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    print(json.dumps(run(args.jar.resolve(), args.source.resolve(), args.rscript, args.amplicons.resolve(),
                         args.reference_index.resolve(), args.out.resolve(), args.java)))
