#!/usr/bin/env python3
"""Compare packaged native Bowtie reference inspection with actual bowtie-inspect 1.3.1."""
import argparse
import hashlib
import json
import random
import resource
import shutil
import subprocess
from pathlib import Path

SOURCE = "73821b466021616d0773539ec06867c968b677e9"
FORMATS = {"names": "names.txt", "summary": "summary.tsv", "fasta": "reference.fa"}


def sha(path):
    with path.open("rb") as handle:
        digest = hashlib.sha256()
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
        return digest.hexdigest()


def run(cmd, output=None, expected=0):
    if output is None:
        result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    else:
        with output.open("wb") as stream:
            result = subprocess.run(cmd, stdout=stream, stderr=subprocess.PIPE)
    if expected is not None and result.returncode != expected:
        raise RuntimeError(f"{cmd} returned {result.returncode}: {(result.stderr or result.stdout or b'')[-900:]!r}")
    return result


def metrics(path):
    lengths = []
    with path.open("rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                lengths.append(0)
            else:
                lengths[-1] += len(line.rstrip(b"\r\n"))
    return {"references": len(lengths), "bases": sum(lengths), "longest_reference": max(lengths)}


def canonical(path):
    """Digest ordered (name, uppercase sequence), independent of input case and wrapping."""
    result = hashlib.sha256()
    name = None
    sequence = bytearray()
    with path.open("rb") as handle:
        for line in handle:
            line = line.rstrip(b"\r\n")
            if line.startswith(b">"):
                if name is not None:
                    result.update(name + b"\0" + sequence.upper() + b"\0")
                name = line[1:]
                sequence = bytearray()
            else:
                sequence.extend(line)
    if name is not None:
        result.update(name + b"\0" + sequence.upper() + b"\0")
    return result.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "transcript-index", "rrna-index", "transcript-fasta", "rrna-fasta", "fixture", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--large-index", type=Path, help="Optional existing --large-index --ftabchars 6 build of transcript-fasta")
    parser.add_argument("--build", default="bowtie-build")
    parser.add_argument("--inspect", default="bowtie-inspect")
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    args.out.mkdir()
    jar = args.jar.resolve(strict=True)
    java = [args.java, "-jar", str(jar), "bowtie1", "inspect"]
    version = run([args.inspect, "--version"]).stdout.decode().splitlines()[0]
    if "version 1.3.1" not in version:
        raise ValueError(version)
    report = {"status": "PASS", "upstream_version": version, "upstream_revision": SOURCE,
              "jar_sha256": sha(jar), "driver_sha256": sha(Path(__file__)),
              "inputs": {}, "comparisons": [], "edge_cases": {}}

    def build(label, source, flags=()):
        prefix = args.out / ("index-" + label)
        run([args.build, "--quiet", *flags, str(source), str(prefix)])
        return prefix

    def check(label, prefix, mode, *, width=None, large=False):
        name = f"{label}-{mode}" if width is None else f"{label}-{mode}-width{width}"
        expected = args.out / (name + ".expected")
        native = args.out / name
        flags = ["--large-index"] if large else []
        original = [args.inspect, *flags]
        if mode in ("names", "summary"):
            original.append("--" + mode)
        if width is not None:
            original.extend(["--across", str(width)])
        run([*original, str(prefix)], expected)
        native_args = [*java, "--index", str(prefix), "--format", mode, *flags]
        if width is not None:
            native_args.extend(["--across", str(width)])
        run([*native_args, "--out", str(native)])
        result = native / FORMATS[mode]
        actual_hash, expected_hash = sha(result), sha(expected)
        if actual_hash != expected_hash:
            raise ValueError(f"Different original and Java bytes: {name} ({expected_hash}, {actual_hash})")
        row = {"case": label, "format": mode, "width": width, "force_large": large,
               "bytes": expected.stat().st_size, "common_sha256": expected_hash}
        if mode == "fasta":
            row.update(metrics(result))
        report["comparisons"].append(row)
        return result

    large = args.large_index or build("p001-large", args.transcript_fasta, ("--large-index", "--ftabchars", "6"))
    for label, prefix, fasta, force in (
        ("p001-transcripts-small", args.transcript_index, args.transcript_fasta, False),
        ("p001-transcripts-large", large, args.transcript_fasta, True),
        ("p001-rrna-small", args.rrna_index, args.rrna_fasta, False),
    ):
        suffix = "ebwtl" if force else "ebwt"
        files = {str(i): sha(Path(f"{prefix}.{i}.{suffix}")) for i in (1, 3, 4)}
        report["inputs"][label] = {"index_members_sha256": files, "input_fasta_sha256": sha(fasta),
                                  **metrics(fasta)}
        for mode in FORMATS:
            actual = check(label, prefix, mode, large=force)
            if mode == "fasta":
                report["inputs"][label]["canonical_sequence_and_name_sha256"] = canonical(actual)
                report["inputs"][label]["original_fasta_same_names_and_bases"] = canonical(fasta) == canonical(actual)

    for label, flags in (("synthetic-small", ()), ("synthetic-large", ("--large-index",)),
                         ("synthetic-big", ("--big",))):
        prefix = build(label, args.fixture, (*flags, "--ftabchars", "3"))
        for mode in FORMATS:
            check(label, prefix, mode)
        check(label, prefix, "fasta", width=3)

    rng = random.Random(713)
    sequence = "".join(rng.choices("ACGT", k=120009))
    long_fasta = args.out / "long.fa"
    long_fasta.write_text(">long control\n" + sequence + "\n", encoding="ascii")
    long_prefix = build("long", long_fasta, ("--ftabchars", "3"))
    for width in (0, -1, 60001, 37):
        result = check("long-reference", long_prefix, "fasta", width=width)
        lines = result.read_bytes().splitlines()[1:]
        report["edge_cases"][f"width_{width}"] = {
            "line_count": len(lines), "first_line_bases": len(lines[0]), "last_line_bases": len(lines[-1])}

    singleton = args.out / "singleton.fa"
    singleton.write_text(">singleton\nA\n", encoding="ascii")
    single = build("singleton", singleton, ("--ftabchars", "3"))
    check("singleton", single, "names")
    oracle = run([args.inspect, str(single)], expected=None)
    folder = args.out / "singleton-fasta"
    run([*java, "--index", str(single), "--out", str(folder)])
    observed = (folder / "reference.fa").read_bytes()
    if observed != singleton.read_bytes() or "single-base" not in (folder / "WARNINGS.md").read_text():
        raise ValueError("Single-base reference recovery or warning differs")
    if oracle.returncode == 0 and oracle.stdout != observed:
        raise ValueError("Unexpected singleton reference from upstream")
    if oracle.returncode != 0 and b"reference.h" not in oracle.stdout:
        raise ValueError("Unexpected original singleton error")
    report["edge_cases"]["singleton_only_runs"] = {"original_status": oracle.returncode,
        "native_status": 0, "native_warning": True, "fasta_sha256": sha(folder / "reference.fa"),
        "original_behavior": "independently verified reference" if oracle.returncode == 0
                             else "reference.h assertion during original packed reference construction"}

    partial = args.out / "partial"
    prefix = args.out / "index-synthetic-small"
    for member in (1, 3):
        shutil.copyfile(Path(f"{prefix}.{member}.ebwt"), Path(f"{partial}.{member}.ebwt"))
    run([*java, "--index", str(partial), "--out", str(args.out / "absent")], expected=3)
    file = Path(f"{partial}.3.ebwt")
    file.write_bytes(file.read_bytes()[:-1])
    shutil.copyfile(Path(f"{prefix}.4.ebwt"), Path(f"{partial}.4.ebwt"))
    run([*java, "--index", str(partial), "--out", str(args.out / "damaged")], expected=2)
    for folder, term in (("absent", ".4"), ("damaged", ".3")):
        path = args.out / folder
        if (path / "reference.fa").exists() or term not in (path / "WARNINGS.md").read_text():
            raise ValueError(f"Missing actionable {folder} diagnostic")
    report["edge_cases"]["missing_member"] = {"status": 3, "warning_identifies_missing_file": True}
    report["edge_cases"]["truncated_records"] = {"status": 2, "no_partial_fasta": True}
    report["exact_output_comparisons"] = len(report["comparisons"])
    destination = args.out / "NATIVE-COMPARISON.json"
    destination.write_text(json.dumps(report, indent=2) + "\n")
    print(f"{report['exact_output_comparisons']} exact files; {sha(destination)} {destination}")


if __name__ == "__main__":
    main()
