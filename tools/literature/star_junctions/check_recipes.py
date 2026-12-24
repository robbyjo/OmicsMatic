#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native STAR junction selection against the INTERVAL and MHC Hammer filters.

Use Python 3.11+, a local JAR and the three unmodified Nextflow files listed in
SOURCES. Bash needs awk, cat, cut, sort and uniq. The files are hashed only.
The fixed reference commands run on synthetic tables inside a temporary folder.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


# wtsi-hgi/nextflow-pipelines at 04760d1318da98db22bd5c0717ed61da56d08d1c
# McGranahanLab/mhc-hammer at 16966708c46e87fd643a137bdb04125f64bf36be
SOURCES = {
    "interval_source": ("modules/rna_seq/star_2pass_merge_junctions.nf",
                        "f179a724c944d50df2f2d580be3b5112080ea546a089afcd72541a5793def04b"),
    "hammer_source": ("modules/local/alignment_modules.nf",
                      "b048eb79bc39a43fcd0c6d88c9e10c7ad300c22b16f33041bde160c58837f3ff"),
    "hammer_config": ("nextflow.config",
                      "6eebeb1fe0680f0e6b92e283b591240fd6f08d03bcf7bf955b7a06f21b3b14c1"),
}
# Preserve the per-row predicate before union. The pinned Hammer configuration
# sets uniq_num_across_junc to 2. Compare bytewise sort order explicitly.
COMMANDS = r"""
set -euo pipefail
export LC_ALL=C PATH="/usr/bin:$PATH"
cat *.tab | awk '($5 > 0 && $7 > 2 && $6==0)' | cut -f1-6 | sort | uniq > interval.ref
cat *.tab | awk '($5 > 0 && $7 >= 2 && $6==0)' | cut -f1-6 | sort | uniq > hammer.ref
awk 'NR==FNR{a[$0]; next} $1 in a' chrName.txt hammer.ref > target.ref
"""
CONTIGS = ("chr2", "chr10", "chr1")
LIMIT = 17


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def hashes(args):
    inputs = {}
    for key, (name, expected) in SOURCES.items():
        inputs[name] = sha(getattr(args, key))
        require(inputs[name] == expected, f"Source mismatch for {name}. Restore the pinned version.")
    return dict(sources_sha256=inputs, jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)))


def write(path, lines):
    with path.open("x", encoding="ascii", newline="\n") as stream:
        for line in lines:
            stream.write(line + "\n")


def read(path):
    return path.read_text(encoding="ascii").splitlines()


def run(root, command):
    env = os.environ.copy()
    env.pop("BASH_ENV", None)
    proc = subprocess.run(list(map(str, command)), cwd=root, capture_output=True, timeout=180,
                          text=True, errors="replace", env=env)
    require(proc.returncode == 0, f"{command[0]} exited {proc.returncode}. "
            f"{proc.stdout[-600:]} {proc.stderr[-1200:]}")


def fixture(root):
    write(root / "chrNameLength.txt", [f"{chrom}\t1000000" for chrom in CONTIGS])
    write(root / "chrName.txt", ["chr1", "chr2"])
    samples = ["sample_id\tpath"]
    rng = random.Random(227143)
    inputs = {}
    for i, name in enumerate("ABCD"):
        # Hand-checked boundaries include 1+1, 2+2, annotated, noncanonical,
        # multimapper-only, and a junction on a chromosome absent in the target.
        rows = [
            f"chr2\t101\t200\t1\t1\t0\t{int(i < 2)}\t18\t42",
            f"chr2\t301\t400\t2\t2\t0\t{2 if i < 2 else 0}\t9\t36",
            f"chr2\t501\t600\t1\t1\t0\t{3 if i == 2 else 1}\t0\t8",
            "chr2\t701\t800\t1\t1\t1\t20\t0\t50",
            "chr2\t901\t1000\t0\t0\t0\t20\t0\t50",
            "chr2\t1101\t1200\t1\t1\t0\t0\t40\t50",
            "chr10\t101\t200\t1\t1\t0\t3\t0\t25",
        ]
        for j in range(500):
            chrom = CONTIGS[j % len(CONTIGS)]
            start = 2001 + 130 * j
            motif = j % 7
            strand = 0 if not motif else 2 - motif % 2
            unique = rng.randrange(6)
            multi = rng.randrange(int(unique == 0), 8)
            fields = [chrom, start, start + 99, strand, motif, int(j % 5 == 0),
                      unique, multi, rng.randrange(8, 51)]
            rows.append("\t".join(map(str, fields)))
        rng.shuffle(rows)
        path = root / f"{name}.SJ.out.tab"
        write(path, rows)
        inputs[name] = dict(rows=len(rows), sha256=sha(path))
        samples.append(f"{name}\t{path.name}")
    write(root / "samples.tsv", samples)
    return inputs


def compare(path, expected):
    actual = read(path)
    require(len(actual) == len(expected), f"{path.name} has {len(actual)} rows, expected {len(expected)}")
    for n, (a, b) in enumerate(zip(actual, expected), 1):
        require(a == b, f"{path.name} row {n} differs. Observed {a!r}, expected {b!r}")
    return dict(rows=len(actual), sha256=sha(path))


def four_columns(rows):
    def key(fields):
        return CONTIGS.index(fields[0]), *map(int, fields[1:])
    fields = [row.split("\t")[:4] for row in rows]
    return ["\t".join(row) for row in sorted(fields, key=key)]


def check(args, root):
    inputs = fixture(root)
    run(root, [args.bash, "--noprofile", "--norc", "-c", COMMANDS])
    interval, hammer, target = [read(root / name) for name in ("interval.ref", "hammer.ref", "target.ref")]
    for rows, positions in [(interval, {501}), (hammer, {301, 501}), (target, {301, 501})]:
        controls = {int(s[1]) for s in (line.split("\t") for line in rows)
                    if s[0] == "chr2" and int(s[1]) < 2000}
        require(controls == positions, "Unexpected reference support, annotation or motif behavior")
        require(rows == sorted(set(rows)), "Reference order or uniqueness changed")
    require(0 < len(target) < len(hammer) and len(interval) < len(hammer), "Ineffective test filters")
    require(target == [line for line in hammer if not line.startswith("chr10\t")],
            "Reference chromosome membership changed")

    cases = {}
    for profile, reference, filename in [
            ("interval", interval, "SJ.filtered.tab"),
            ("mhc-hammer", hammer, "all_splice_sites.tab")]:
        dest = root / profile
        command = [args.java, "-jar", args.jar, "star-tools", "--method", "junctions",
                   "--profile", profile, "--dictionary", "chrNameLength.txt", "--samples", "samples.tsv",
                   "--max-records-in-ram", LIMIT, "--out", dest, "--no-config"]
        if profile == "mhc-hammer":
            command.extend(["--target-contigs", "chrName.txt"])
        run(root, command)
        case = {filename: compare(dest / filename, reference)}
        if profile == "mhc-hammer":
            case["target.splice.tab"] = compare(dest / "target.splice.tab", target)
            reference = target
        case["junctions.tab"] = compare(dest / "junctions.tab", four_columns(reference))
        cases[profile] = case
    return dict(synthetic=True, samples=inputs, input_rows=sum(v["rows"] for v in inputs.values()),
                max_records_in_ram=LIMIT, locale="C", cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "bash", "jar", "report", *SOURCES):
        parser.add_argument("--" + key.replace("_", "-"), required=True, type=Path)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report path")
    for key in ("java", "bash"):
        executable = shutil.which(str(getattr(args, key)))
        require(executable, f"Missing {key} executable")
        setattr(args, key, Path(executable).absolute())
    args.jar = args.jar.resolve()
    initial = hashes(args)
    with tempfile.TemporaryDirectory(prefix="star-recipes-") as temp:
        result = check(args, Path(temp).resolve())
    require(initial == hashes(args), "A verification input changed during the run")
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(dict(**initial, **result), stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print({key: value["junctions.tab"]["rows"] for key, value in result["cases"].items()})


if __name__ == "__main__":
    main()
