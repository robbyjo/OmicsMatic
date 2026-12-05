"""Check packaged scE2G normalization on interleaved constructed groups and a singleton."""
import argparse
import csv
from contextlib import ExitStack
import gzip
import hashlib
from itertools import zip_longest
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


FEATURES = ["numTSSEnhGene", "normalizedATAC_prom", "numNearbyEnhancers",
            "ubiqExpressed", "numCandidateEnhGene", "ARC.E2G.Score", "ABC.Score"]
ROWS = 270_011
GROUPS = ("A", "B", "singleton")


def make_inputs(work):
    with ExitStack() as stack:
        writers = {}
        for group in ("all", *GROUPS):
            path = work / (group + ".tsv.gz")
            stream = stack.enter_context(gzip.open(path, "xt", encoding="utf-8", newline=""))
            writers[group] = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writers[group].writerow(["key", "CellType", *FEATURES, "RNA_pseudobulkTPM"])
        for index in range(ROWS):
            group = GROUPS[index % 2] if index < ROWS - 1 else "singleton"
            # Both large groups repeat feature profiles, with different distributions.
            k = (index // 2) % (67 if group == "A" else 31)
            offset = 0 if group == "A" else 11
            row = [str(10_000_000 + index), group, k % 9, (k + 1 + offset) / 8,
                   k % 13, k % 2, k % 27, ((k + 1) * (offset + 1)) / 1024,
                   (k + offset) / 512, 0 if index % 7 == 0 and group != "singleton" else 1]
            writers["all"].writerow(row)
            writers[group].writerow(row)


def score(java, jar, work, model, label, source, grouped, memory):
    out = work / (model + "-" + label)
    command = [java, "-Xmx384m", "-jar", str(jar), "sce2g", "score",
               "--features", str(work / (source + ".tsv.gz")), "--model", model,
               "--out", str(out), "--id-columns", "key", "--rank-memory-mib", str(memory)]
    if grouped:
        command.extend(["--cell-type-column", "CellType"])
    result = subprocess.run(command, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(f"{label} failed with exit {result.returncode}\n{result.stdout}\n{result.stderr}")
    return out / "results" / "scores.tsv.gz"


def open_rows(stack, path):
    stream = stack.enter_context(gzip.open(path, "rt", newline="", encoding="utf-8"))
    return csv.DictReader(stream, delimiter="\t")


def missing(value):
    return value in {"", "NA", "NaN", "nan"}


def compare_model(java, jar, work, model):
    spill = score(java, jar, work, model, "spill", "all", True, 1)
    memory = score(java, jar, work, model, "memory", "all", True, 128)
    pooled = score(java, jar, work, model, "pooled", "all", False, 1)
    separate = {g: score(java, jar, work, model, "only-" + g, g, False, 1) for g in GROUPS}
    metadata = {}
    for tag, output in [("grouped_disk", spill), ("grouped_ram", memory), ("pooled_disk", pooled)]:
        metadata[tag] = json.loads(output.with_name("run.json").read_text(encoding="utf-8"))
    if [metadata[k]["externally_sorted_groups"] for k in metadata] != [2, 0, 1]:
        raise ValueError("Scoring did not exercise the expected external and in-memory execution paths")
    if [metadata[k]["normalization_groups"] for k in metadata] != [3, 3, 1]:
        raise ValueError("Unexpected normalization populations")
    warnings = pooled.parents[1] / "WARNINGS.md"
    if "--cell-type-column" not in warnings.read_text(encoding="utf-8"):
        raise ValueError("Pooled input with mixed labels did not explain how to normalize separately")
    fields = ["E2G.Score", "E2G.Score.qnorm"]
    if model == "multiome":
        fields.append("E2G.Score.qnorm.ignoreTPM")
    seen = {g: 0 for g in GROUPS}
    pooled_differences = 0
    digest = hashlib.sha256()
    with ExitStack() as stack:
        readers = [open_rows(stack, path) for path in (spill, memory, pooled)]
        solo = {g: open_rows(stack, path) for g, path in separate.items()}
        for reader in [*readers, *solo.values()]:
            if {f for f in reader.fieldnames if f.startswith("E2G.Score")} != set(fields):
                raise ValueError(f"{model} emitted unexpected score columns: {reader.fieldnames}")
        for i, (a, b, c) in enumerate(zip_longest(*readers), start=1):
            if a is None or b is None or c is None or a != b:
                raise ValueError(f"{model} memory and spill scores or row counts differ at row {i}")
            group = GROUPS[(i - 1) % 2] if i < ROWS else "singleton"
            original = next(solo[group], None)
            seen[group] += 1
            if (not original or a["CellType"] != group or a["key"] != str(10_000_000 + i - 1)
                    or int(a["input_row"]) != i or int(c["input_row"]) != i
                    or original["key"] != a["key"] or c["key"] != a["key"]
                    or int(original["input_row"]) != seen[group]):
                raise ValueError(f"{model} changed row identity or order at row {i}")
            if any(original[f] != a[f] for f in fields) or a[fields[0]] != c[fields[0]]:
                raise ValueError(f"{model} changed raw or partitioned score at row {i}")
            if group == "singleton":
                if not math.isfinite(float(a[fields[0]])) or not all(missing(a[f]) for f in fields[1:]):
                    raise ValueError("Nonzero singleton must retain a raw score and have undefined quantile")
            elif a[fields[1]] != c[fields[1]]:
                pooled_differences += 1
            digest.update(("\t".join([a["key"], group, *[a[f] for f in fields]]) + "\n").encode())
        if any(next(reader, None) is not None for reader in solo.values()):
            raise ValueError("Independent table contained extra rows")
    if sum(seen.values()) != ROWS or pooled_differences == 0:
        raise ValueError("Constructed check did not exercise complete groups with distinct ranks")
    return dict(group_rows=seen, score_fields=fields, output_score_sha256=digest.hexdigest(),
                externally_sorted_groups={k: row["externally_sorted_groups"] for k, row in metadata.items()},
                spill_and_memory_identical=True, separate_tables_identical=True,
                raw_probabilities_invariant_to_pooling=True, singleton_positive_score_quantile_missing=True,
                nonsingleton_normalized_scores_changed_by_pooling=pooled_differences)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--tmp-parent", type=Path)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    with jar.open("rb") as source:
        sha = hashlib.file_digest(source, "sha256").hexdigest()
    with TemporaryDirectory(prefix="sce2g-constructed-", dir=args.tmp_parent) as directory:
        work = Path(directory)
        make_inputs(work)
        models = {model: compare_model(args.java, jar, work, model) for model in ("multiome", "atac")}
    print(json.dumps(dict(data="Deterministic constructed profiles", rows=ROWS, jar_sha256=sha,
                          rank_memory_mib=[1, 128], max_java_heap_mib=384, models=models), indent=2))


if __name__ == "__main__":
    main()
