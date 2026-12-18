# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the Java neighbor selection with both original Bin Chicken v0.9.6 table stages."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import warnings

os.environ["POLARS_MAX_THREADS"] = "1"
import polars as pl

PINS = Path(__file__).with_name("sources.json")
HEADER = ["samples", "length", "total_targets", "total_size", "recover_samples", "coassembly"]
INPUT = ["gene", "sample", "sequence", "num_hits", "coverage", "taxonomy", "found_in"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def tables(folder):
    require(sys.version_info[:2] == (3, 10) and pl.__version__ == "0.19.7", "Use Python 3.10 and Polars 0.19.7")
    for name, digest in json.loads(PINS.read_bytes())["sources"].items():
        path = folder / Path(name).name
        require(sha(path) == digest, f"Unexpected upstream file {name}")
    return module(folder / "target_elusive.py"), module(folder / "cluster_graph.py")


def load(path, expected=None):
    with path.open(encoding="utf8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        require(expected is None or r.fieldnames == expected, path)
        return list(r)


def original(modules, profile, sizes, threshold, cap, focus):
    target, cluster = modules
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        samples = pl.DataFrame({"sample": list(sizes), "read_size": list(sizes.values())})
        data = pl.read_csv(profile, separator="\t")
        _, edges = target.pipeline(data, set(sizes), MIN_COASSEMBLY_COVERAGE=threshold, MAX_COASSEMBLY_SAMPLES=1)
        result = cluster.pipeline(edges, samples, MAX_COASSEMBLY_SAMPLES=1, MAX_RECOVERY_SAMPLES=cap,
                                  COASSEMBLY_SAMPLES=focus)
    require(result.columns == HEADER, result.columns)
    membership = defaultdict(set)
    for edge in edges.to_dicts():
        for name in edge["samples"].split(","):
            membership[name].update(edge["target_ids"].split(","))
    return result.to_dicts(), membership


def check_selection(row, name, membership, cap, index):
    scores = Counter(other for t in membership[name] for other in index[t] if other != name)
    eligible = sorted((other for other, n in scores.items() if n), key=lambda k: (-scores[k], k))
    expected = eligible[:cap - 1]
    selected = row["recover_samples"].split(",")
    require(selected == sorted(set(selected)) and name in selected and len(selected) == 1 + len(expected), row)
    require(sorted(scores[x] for x in selected if x != name) == sorted(scores[x] for x in expected), row)
    cutoff = scores[expected[-1]] if expected and len(expected) < len(eligible) else None
    tied = {k for k in eligible if scores[k] == cutoff} if cutoff and scores[eligible[len(expected)]] == cutoff else set()
    return [(k, scores[k]) for k in expected], {k: (scores[k], k in expected) for k in tied}


def compare(rows, reference, members, sizes, cap, dest):
    index = defaultdict(list)
    for sample, keys in members.items():
        for target in keys:
            index[target].append(sample)
    by_name = {r["samples"]: r for r in reference}
    require(len(rows) == len(reference) == len(by_name), "Unexpected row count")
    require([r["samples"] for r in rows] == sorted(by_name, key=lambda k: (-len(members[k]), sizes[k], k)),
            "Unstable or incorrect focal ordering")
    require([(-r["total_targets"], r["total_size"]) for r in reference] ==
            [(-int(r["total_targets"]), int(r["total_size"])) for r in rows], "Different row scores")
    matches = defaultdict(list)
    tied = defaultdict(dict)
    for r in load(dest / "matches.tsv"):
        matches[r["sample"]].append((r["neighbor"], int(r["shared_targets"])))
    for r in load(dest / "ties.tsv"):
        require(r["selected"] in ("true", "false") and r["candidate"] not in tied[r["sample"]], r)
        tied[r["sample"]][r["candidate"]] = int(r["shared_targets"]), r["selected"] == "true"
    differences, boundaries, links, order = [], [], 0, 0
    for i, row in enumerate(rows):
        key = row["samples"]
        source = by_name[key]
        require(int(row["length"]) == source["length"] == 1, row)
        require(int(row["total_size"]) == source["total_size"] == sizes[key], row)
        require(int(row["total_targets"]) == source["total_targets"] == len(members[key]), row)
        require(row["coassembly"] == f"coassembly_{i}", row)
        if row["coassembly"] != source["coassembly"]:
            order += 1
        expected, choices = check_selection(source, key, members, cap, index)
        require(row["recover_samples"] == ",".join(sorted([key] + [k for k, _ in expected])), row)
        require(matches.pop(key, []) == expected and tied.pop(key, {}) == choices, row)
        links += len(expected)
        if choices:
            boundaries.append(key)
        if source["recover_samples"] != row["recover_samples"]:
            require(choices, ("Untied difference", row, source))
            differences.append(dict(sample=key, original=source["recover_samples"], java=row["recover_samples"]))
    require(not matches and not tied, "Unexpected neighbors or cutoff choices")
    if boundaries:
        require("tie" in (dest / "WARNINGS.md").read_text(encoding="utf8").lower(), "Missing tie warning")
    return dict(rows=len(rows), nonself_neighbors=links, cutoff_ties=boundaries,
                differing_tied_choices=differences, differing_tied_row_numbers=order,
                java_table_sha256=sha(dest / "elusive_clusters.tsv"))


def synthetic(work, name, hits):
    dest = work / f"{name}.tsv"
    with dest.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(INPUT)
        for gene, sample, key, value in hits:
            writer.writerow([gene, sample, key, 1, float(value), "Root", ""])
    return dest


def validate(args, work):
    source = args.source
    modules = tables(source)
    report = dict(jar_sha256=sha(args.jar), sources_sha256=sha(PINS), verifier_sha256=sha(Path(__file__)),
                  python=sys.version.split()[0], polars=pl.__version__, comparisons={}, rejected={})

    def run(label, profile, sizes, minimum=10, cap=10, focus=None):
        folder = work / label
        table = work / (label + ".csv")
        table.write_text("".join(f"{name},{size}\n" for name, size in sizes.items()), encoding="utf8")
        reference, members = original(modules, profile, sizes, minimum, cap, focus or [])
        cmd = [args.java, "-Xmx768m", "-jar", args.jar, "binchicken", "neighbors", "--input", profile,
               "--samples", table, "--out", folder, "--no-config", "--no-log"]
        if minimum != 10:
            cmd += ["--min-sequence-coverage", str(minimum)]
        if cap != 10:
            cmd += ["--max-recovery-samples", str(cap)]
        if focus:
            names = work / (label + ".txt")
            names.write_text("\n".join(focus) + "\n", encoding="utf8")
            cmd += ["--coassembly-samples-list", names]
        proc = subprocess.run(cmd, capture_output=True, timeout=180)
        require(proc.returncode == 0, (label, proc.stderr[-500:]))
        require(json.loads((folder / "analysis-status.json").read_bytes())["status"] == "completed", label)
        rows = load(folder / "elusive_clusters.tsv", HEADER)
        result = compare(rows, reference, members, sizes, cap, folder)
        result.update(input_sha256=sha(profile), sizes_sha256=sha(table), minimum=minimum, cap=cap,
                      focus=focus, samples=len(sizes), upstream_rows=len(reference))
        report["comparisons"][label] = result
        print(label, result["rows"], result["nonself_neighbors"], len(result["cutoff_ties"]), flush=True)

    def read_sizes(name):
        with (source / name).open(encoding="utf8", newline="") as stream:
            return {k: int(v) for k, v in csv.reader(stream)}

    first = source / "unbinned.otu_table.tsv"
    run("tagged", first, read_sizes("read_size.csv"))
    run("biased", source / "unbinned_biased.otu_table.tsv", read_sizes("read_size2.csv"))
    run("sra_synthetic_sizes", source / "unbinned_sra.otu_table.tsv", {"SRR8334323": 23, "SRR8334324": 24})
    run("focus", first, read_sizes("read_size.csv"), cap=2, focus=["sample_1"])
    run("no_pairs", first, read_sizes("read_size.csv"), minimum=10000)

    sizes = {"P": 400, "P.1": 100, "Q": 50, "R": 150, "S": 75}
    edge = synthetic(work, "edge", [
        ("g1", "P_1", "f1", 2), ("g1", "Q", "f1", 2), ("g1", "R", "f1", 9),
        ("g1", "S.R1", "f1", 9), ("g2", "S", "f1", 6), ("g2", "P.1", "f1", 5),
        ("g1", "Q", "f2", 5), ("g1", "R", "f2", 5), ("g1", "Q", "f2", 5),
        ("g1", "P", "f3", 7), ("g1", "P", "f3", 9), ("g1", "Q", "f3", 5),
        ("g1", "Q", "f3", 9), ("g1", "unknown", "f4", 12)])
    for cap in (1, 2, 3, 10):
        run(f"boundaries_{cap}", edge, sizes, cap=cap)
    run("lower_threshold", edge, sizes, minimum=9)
    rng = random.Random(709)
    for n in range(6):
        sizes = {f"S{i:02d}": rng.randrange(101, 10000) for i in range(21)}
        hits = [(f"g{j % 3}", name, f"t{j // 3}", rng.choice([0, 2.5, 4, 5, 6.25, 8, 13]))
                for j in range(180) for name in rng.sample(list(sizes), rng.randrange(2, 14))]
        hits.extend(rng.choices(hits, k=35))
        rng.shuffle(hits)
        run(f"random_{n}", synthetic(work, f"random_{n}", hits), sizes, minimum=8 + n, cap=10)

    # Same sample count as reported in P054. Synthetic groups of ten, no biological data.
    count = 10042
    sizes = {f"sample{i:05d}": 100000 + i for i in range(count)}
    panel = synthetic(work, "panel", (("g", name, f"t{i // 10}", 6) for i, name in enumerate(sizes)))
    run("synthetic_scale", panel, sizes)
    require(report["comparisons"]["synthetic_scale"]["rows"] == count, "Scale count")

    bad = work / "invalid.tsv"
    bad.write_text("gene\tsample\n", encoding="utf8")
    for label, code, profile, opts in [
            ("missing", 3, work / "missing.tsv", []),
            ("malformed", 2, bad, []),
            ("limit", 2, first, ["--max-recovery-samples", "0"])]:
        folder = work / label
        proc = subprocess.run([args.java, "-jar", args.jar, "binchicken", "neighbors", "--input", profile,
                               "--samples", source / "read_size.csv", "--out", folder, "--no-log", "--no-config",
                               *opts], capture_output=True, timeout=30)
        signal = b"SKIP3" if code == 3 else b"FAIL2"
        require(proc.returncode == code and signal in proc.stderr and not folder.exists(), label)
        report["rejected"][label] = code
    report["status"] = "verified"
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--source", required=True, type=Path, help="Pinned files, each named by basename")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="neighbors-") as name:
        result = validate(args, Path(name))
    with args.out.open("x", encoding="utf8") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
