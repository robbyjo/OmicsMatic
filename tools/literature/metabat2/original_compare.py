"""Run or verify original MetaBAT2 2.12.1 on the versioned freshwater controls."""

import argparse
import csv
import hashlib
import json
import math
import os
from collections import Counter, defaultdict
from pathlib import Path
import re
import subprocess


CASES = {"observed": ("two.fa", "observed"), "four_tnf": ("four.fa", None),
         "controlled_depth": ("four.fa", "controlled-depth.tsv")}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_tsv(path):
    with path.open(newline="") as s:
        return list(csv.reader(s, delimiter="\t"))


def records(path):
    entries = {}
    name, parts = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                entries[name] = "".join(parts)
            name, parts = line[1:].split()[0], []
            assert name not in entries
        else:
            parts.append(line)
    if name is not None:
        entries[name] = "".join(parts)
    return entries


def memberships(folder, reference):
    result, used = {}, set()
    for p in sorted((folder / "bins").glob("bin.*.fa")):
        members = records(p)
        assert not (members.keys() & used)
        used.update(members)
        assert all(reference[name] == seq for name, seq in members.items()), p
        result[p.name] = tuple(sorted(members))
    return result


def run(argv, log, stdout=None):
    env = {**os.environ, "OMP_NUM_THREADS": "2", "LC_ALL": "C"}
    with log.open("x") as messages:
        if stdout is None:
            subprocess.run(argv, env=env, check=True, stdout=messages, stderr=subprocess.STDOUT)
        else:
            with stdout.open("x") as result:
                subprocess.run(argv, env=env, check=True, stdout=result, stderr=messages)


def execute(a, direct):
    work = a.direct if direct else a.packaged
    work.mkdir(mode=0o700)
    cli = ["java", "-XX:ActiveProcessorCount=2", "-jar", a.jar, "metabat2"] if not direct else []
    bams = (a.data / "bams.list").read_text().splitlines()
    variants = {"default": ([], []), "edge": (["--includeEdgeBases"], ["--include-edge-bases", "true"]),
                "identity": (["--percentIdentity", "99", "--minMapQual", "20"],
                             ["--percent-identity", "99", "--min-mapq", "20"])}
    # Only the two normal binning and depth commands require the original runtime.
    for case, (source_args, package_args) in variants.items():
        out = work / ("depth-" + case)
        if direct:
            out.mkdir()
            argv = [a.runtime / "bin/jgi_summarize_bam_contig_depths", "--outputDepth", out / "depth.tsv", *source_args, *bams]
        else:
            argv = [*cli, "depth-original", "--bams", a.data / "bams.list", "--runtime-dir", a.runtime, *package_args, "--out", out]
        run(argv, work / ("depth-" + case + ".log"))
    for case, (fa, coverage) in CASES.items():
        out = work / case
        cov = work / "depth-default/depth.tsv" if coverage == "observed" else (a.data / coverage if coverage else None)
        if direct:
            (out / "bins").mkdir(parents=True)
            argv = [a.runtime / "bin/metabat2", "-i", a.data / fa, "-o", out / "bins/bin", "-m", "1500",
                    "-s", "100000", "-t", "1", "--seed", "31", "--saveCls", "--unbinned"]
            if cov:
                argv += ["-a", cov]
        else:
            argv = [*cli, "bin-original", "--assembly", a.data / fa, "--runtime-dir", a.runtime, "--min-contig", "1500",
                    "--min-bin-size", "100000", "--threads", "1", "--seed", "31", "--unbinned", "true", "--out", out]
            if cov:
                argv += ["--depth", cov]
        run(argv, work / (case + ".log"))


def measure(reference, bins):
    groups = defaultdict(Counter)
    counts = defaultdict(Counter)
    assigned = set()
    for bin_name, members in bins.items():
        if bin_name == "bin.unbinned.fa":
            continue
        assert re.fullmatch(r"bin\.\d+\.fa", bin_name)
        for name in members:
            src = name.split(".")[0]
            groups[bin_name][src] += len(reference[name])
            counts[bin_name][src] += 1
            assigned.add(name)
    return dict(input_contigs=len(reference), input_bases=sum(map(len, reference.values())),
                bins=len(groups), assigned_contigs=len(assigned), assigned_bases=sum(len(reference[n]) for n in assigned),
                unassigned_contigs=len(reference)-len(assigned),
                binned_bases_by_source=groups, binned_contigs_by_source=counts)


def comparison(a):
    result = dict(status="PASS", release="2.12.1", jar_sha256=sha(a.jar), inputs=json.loads((a.data / "inputs.json").read_text()))
    cli = ["java", "-XX:ActiveProcessorCount=2", "-jar", a.jar, "metabat2"]
    depth_checks = {}
    for c in ("default", "edge", "identity"):
        source = a.direct / ("depth-" + c) / "depth.tsv"
        packaged = a.packaged / ("depth-" + c) / "depth.tsv"
        assert source.read_bytes() == packaged.read_bytes(), c
        table = read_tsv(source)
        depth_checks[c] = dict(rows=len(table)-1, columns=table[0], sha256=sha(source), all_bytes_exact=True)
    result["direct_versus_packaged_depth"] = depth_checks
    result["direct_versus_packaged_binning"] = {}
    for case, (fa, _) in CASES.items():
        left = a.direct / case
        right = a.packaged / case
        reference = records(a.data / fa)
        bins = memberships(left, reference)
        assert memberships(right, reference) == bins
        assert all(sha(left / "bins" / name) == sha(right / "bins" / name) for name in bins)
        assert (left / "bins/bin").read_bytes() == (right / "bins/bin").read_bytes()
        result["direct_versus_packaged_binning"][case] = dict(all_FASTA_bytes_equal=True, all_saved_classes_equal=True,
                                                             **measure(reference, bins))
    oracle = a.direct / "depth-default/depth.tsv"
    native = a.packaged / "native-depth"
    run([*cli, "depth", "--bams", a.data / "bams.list", "--out", native], a.packaged / "native-depth.log")
    x, y = read_tsv(oracle), read_tsv(native / "depth.tsv")
    assert x[0] == y[0] and len(x) == len(y)
    deviations = []
    for p, q in zip(x[1:], y[1:]):
        assert len(p) == len(q) and p[:2] == q[:2]
        for first, second in zip(p[2:], q[2:]):
            v, w = float(first), float(second)
            deviations.append(abs(v-w))
    largest = max(deviations)
    # Original emits six significant digits. Check half of its last printed unit, including zero.
    for p, q in zip(x[1:], y[1:]):
        for first, second in zip(p[2:], q[2:]):
            v, w = float(first), float(second)
            lim = 0 if v == 0 else 0.500001*10**(math.floor(math.log10(abs(v)))-5)
            assert abs(v-w) <= lim, (p[0], first, second, lim)
    result["native_depth"] = dict(contigs=len(x)-1, column_names=x[0], numeric_depth_fields=len(deviations),
                                  exact_numeric_fields=sum(d==0 for d in deviations), maximum_absolute_error=largest,
                                  equals_original_at_printed_precision=True, all_lengths_equal=True)
    files = sorted((a.direct / "observed/bins").glob("bin.*.fa"))
    run(["perl", a.runtime / "bin/aggregateBinDepths.pl", oracle, *files], a.packaged / "reference-bin-depths.log",
        stdout=a.packaged / "perl-bin-depths.tsv")
    paths = a.packaged / "bins.list"
    paths.write_text("".join(str(f) + "\n" for f in files))
    out = a.packaged / "native-bin-depths"
    run([*cli, "bin-depths", "--depth", oracle, "--bins", paths, "--out", out], a.packaged / "native-bin-depths.log")
    observed = (out / "bin-depths.tsv").read_bytes()
    assert observed == (a.packaged / "perl-bin-depths.tsv").read_bytes()
    result["native_bin_depths"] = dict(original="aggregateBinDepths.pl", bins_and_unassigned_files=len(files),
                                       all_bytes_equal=True, reported_decimal_places=2)
    (a.packaged / "comparison.json").write_text(json.dumps(result, indent=2)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", required=True, type=Path)
    parser.add_argument("--runtime", required=True, type=Path)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--packaged", type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--run-direct", action="store_true")
    a = parser.parse_args()
    for key in ("direct","runtime","data","packaged","jar"):
        if getattr(a,key) is not None:
            setattr(a,key,getattr(a,key).resolve())
    if a.run_direct:
        execute(a,True)
    if a.jar and a.packaged:
        execute(a,False)
        comparison(a)
    elif not a.run_direct:
        parser.error("Supply --run-direct or supply both --jar and --packaged")


if __name__ == "__main__":
    main()
