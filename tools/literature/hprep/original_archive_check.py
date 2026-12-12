"""Read back the P046 result archives and compare original and native chromosome scores."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import statistics
import tarfile
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_archive(path, record, want=()):
    if path.stat().st_size != record["bytes"] or digest(path) != record["sha256"]:
        raise ValueError(f"Archive size or hash changed: {path.name}")
    retrieved = {}
    with tarfile.open(path, "r|gz") as archive:
        seen = set()
        for member in archive:
            name = member.name
            if name in seen or name not in record["members"] or not member.isfile():
                raise ValueError(f"Unexpected archive member: {name}")
            seen.add(name)
            expected = record["members"][name]
            if member.size != expected["bytes"]:
                raise ValueError(f"Unexpected size of {name}")
            stream = archive.extractfile(member)
            if name in want:
                data = stream.read()
                checksum = hashlib.sha256(data).hexdigest()
                retrieved[name] = data
            else:
                checksum = hashlib.file_digest(stream, "sha256").hexdigest()
            if checksum != expected["sha256"]:
                raise ValueError(f"Member hash differs for {name}")
        if seen != set(record["members"]):
            raise ValueError(f"Archive is missing a member: {path.name}")
    return retrieved


def read_table(data):
    return list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))


def keyed(rows, first, second, value):
    scores = {}
    for row in rows:
        pair = tuple(sorted((row[first], row[second])))
        key = (*pair, row["chromosome"])
        if key in scores or pair[0] == pair[1]:
            raise ValueError(f"Invalid or duplicate sample pair: {key}")
        scores[key] = float(row[value])
        if not math.isfinite(scores[key]):
            raise ValueError(f"Nonfinite score: {key}")
    return scores


def summary(values):
    return {"count":len(values), "mean":statistics.mean(values), "median":statistics.median(values),
            "min":min(values), "max":max(values), "greater_than_0_9":sum(v > 0.9 for v in values)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-archives", type=Path, required=True, help="Directory with .tar.gz and .restore.json pairs")
    parser.add_argument("--native-archive", type=Path, required=True)
    parser.add_argument("--native-receipt", type=Path, required=True)
    parser.add_argument("--original-report", type=Path, required=True)
    parser.add_argument("--libraries", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    libs = read_table(args.libraries.read_bytes())
    groups = {r["published_library"]:r["figure_label"].rsplit("_R", 1)[0] for r in libs}
    if len(groups) != 12 or len(set(groups.values())) != 4:
        raise ValueError("Expected four P046 groups with three libraries each.")
    names = {"observed-normalized","observed-scores","matched-scores"} | {"matched-"+i for i in groups}
    records = {}
    for path in sorted(args.original_archives.glob("*.restore.json")):
        rec = json.loads(path.read_bytes())
        name = path.name.removesuffix(".restore.json")
        if name not in names or rec["archive"] != name + ".tar.gz":
            raise ValueError(f"Unexpected archive record: {path.name}")
        retained = verify_archive(args.original_archives/rec["archive"], rec,
                                  ("scores.tsv","tuning.tsv") if name == "matched-scores" else ())
        if name == "matched-scores":
            original_bytes = retained["scores.tsv"]
            tuning = read_table(retained["tuning.tsv"])
        records[name] = {k:rec[k] for k in ("archive","bytes","sha256","members")}
    if set(records) != names:
        raise ValueError("Some original scientific archives are missing.")
    report = json.loads(args.original_report.read_bytes())
    depth = report["depth_matched_autosomes"]
    matched = records["matched-scores"]["members"]
    if matched["scores.tsv"]["sha256"] != depth["score_table_sha256"] or matched["anchors.tsv"]["sha256"] != depth["anchor_table_sha256"]:
        raise ValueError("Study score or anchor hashes differ from the original qualification.")
    for sample in groups:
        members = records["matched-"+sample]["members"]
        if (members["normalized.txt"]["sha256"] != depth["normalized_contact_table_sha256"][sample] or
                members["information-criteria.tsv"]["sha256"] != depth["criteria_table_sha256"][sample]):
            raise ValueError(f"Original normalized contact or fit-criteria hashes differ for {sample}.")
    native_receipt = json.loads(args.native_receipt.read_bytes())
    native_bytes = verify_archive(args.native_archive, native_receipt, ("depth-matched/scores.tsv",))["depth-matched/scores.tsv"]
    original = keyed(read_table(original_bytes),"sample_a","sample_b","score")
    native = keyed(read_table(native_bytes),"sample1","sample2","scc")
    chromosomes = [f"chr{i}" for i in range(1,23)]
    pairs = list(itertools.combinations(sorted(groups), 2))
    expected = {(a,b,c) for a,b in pairs for c in chromosomes}
    if native.keys() != expected or original.keys() != expected:
        raise ValueError("Both score tables must cover all 66 distinct library pairs on all 22 autosomes.")
    delta = max(abs(native[k]-original[k]) for k in expected)
    if delta > 1e-10:
        raise ValueError(f"Chromosome score difference {delta:g} exceeds tolerance.")
    source_means = {(a,b):statistics.mean(original[a,b,c] for c in chromosomes) for a,b in pairs}
    native_means = {(a,b):statistics.mean(native[a,b,c] for c in chromosomes) for a,b in pairs}
    per_library = {}
    for library in sorted(groups):
        per_library[library] = {}
        for label in ["within","between"]:
            chosen = [pair for pair in pairs if library in pair and (groups[pair[0]] == groups[pair[1]]) == (label=="within")]
            vals = [original[a,b,c] for a,b in chosen for c in chromosomes]
            native_vals = [native[a,b,c] for a,b in chosen for c in chromosomes]
            src = summary(vals)
            compare = summary(native_vals)
            if src["greater_than_0_9"] != compare["greater_than_0_9"]:
                raise ValueError(f"Threshold disagreement for {library} {label}")
            per_library[library][label] = {"partners":len(chosen), "original_chromosome_scores":src,
                "maximum_summary_difference":max(abs(src[k]-compare[k]) for k in ["mean","median","min","max"]),
                "original_equal_autosome_pair_means":summary([source_means[p] for p in chosen])}
    group_summary = {}
    for label in ("within","between"):
        chosen = [k for k in expected if (groups[k[0]]==groups[k[1]]) == (label=="within")]
        group_summary[label] = summary([original[k] for k in chosen])
    all_shared = sum(native[k] == original[k] for k in expected)
    result = {"status":"PASS", "original_archives":len(records), "original_archive_bytes":sum(v["bytes"] for v in records.values()),
        "original_archive_members":sum(len(v["members"]) for v in records.values()), "all_original_and_native_members_read_back":True,
        "archives":records, "native_archive_sha256":native_receipt["sha256"], "native_members_read_back":len(native_receipt["members"]),
        "library_roster_sha256":digest(args.libraries), "source_script_sha256":digest(Path(__file__)),
        "original_score_sha256":hashlib.sha256(original_bytes).hexdigest(), "native_score_sha256":hashlib.sha256(native_bytes).hexdigest(),
        "selected_smoothing":tuning, "library_pairs":len(pairs), "chromosomes":len(chromosomes), "scores":len(expected),
        "exact_numeric_matches":all_shared, "maximum_absolute_score_difference":delta,
        "maximum_absolute_autosome_mean_pair_difference":max(abs(source_means[p]-native_means[p]) for p in pairs),
        "threshold_disagreements":sum((original[k]>0.9)!=(native[k]>0.9) for k in expected),
        "groups":group_summary, "per_library":per_library}
    with args.out.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
