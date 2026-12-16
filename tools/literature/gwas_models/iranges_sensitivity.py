"""Test the effect of explicit chromosome and coordinate changes on P094 adjusted CAGE overlaps."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def require(value, reason):
    if not value:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, records):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["id", "seqnames", "start", "end", "strand"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def sweep(query, subject):
    """Independent endpoint sweep. Process starts before ends to retain exact endpoint contacts."""
    events = defaultdict(list)
    for side, group in enumerate([query, subject]):
        for index, rec in enumerate(group, 1):
            start, end = int(rec["start"]), int(rec["end"])
            require(start <= end and rec["strand"] == "*", "Expected a nonempty unstranded interval")
            events[rec["seqnames"]].extend([(start, 0, side, index, end), (end, 1, side, index, end)])
    pairs = {}
    for stream in events.values():
        active = [{}, {}]
        for pos, closing, side, index, endpoint in sorted(stream):
            if closing:
                del active[side][index]
            else:
                active[side][index] = endpoint
                for j, j_end in active[1 - side].items():
                    key = (j, index) if side else (index, j)
                    pairs[key] = min(endpoint, j_end) - pos + 1
    return pairs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("peaks", "jar", "out", "rscript", "r-library"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    a = p.parse_args()
    require(sha(a.jar) == a.jar_sha256, "Unexpected JAR")
    prep = json.loads((a.peaks / "PREPARE.json").read_bytes())
    require(prep["workbook_sha256"] == "cc5101918e2377eedac6ad9bc73a0ce7aaccf441ec0ffa6412efb97675e6c689",
            "Recreate P094 inputs with the original workbook")
    source_q = a.peaks / "query.tsv"
    source_s = a.peaks / "cage-adjusted-subject.tsv"
    expected = a.peaks / "cage-adjusted-expected.tsv"
    require(sha(source_q) == prep["query_sha256"] and
            sha(expected) == prep["series"]["cage-adjusted"]["expected_sha256"], "P094 inputs changed")
    q, s = rows(source_q), rows(source_s)
    require(len(q) == 50289 and len(s) == 59172, "Wrong number of intervals")
    reference = {(int(t["query"]), int(t["subject"])): int(t["width"]) for t in rows(expected)}
    require(sweep(q, s) == reference and len(reference) == 12944, "Adjusted CAGE baseline differs")
    mapped = [dict(r, seqnames="chrX") if r["seqnames"] == "chr23" else r for r in s]
    require(sum(x != y for x, y in zip(s, mapped)) == 1873, "Unexpected chromosome labels")
    shifted = [dict(r, start=str(int(r["start"]) + 1)) for r in q]
    a.out.mkdir(parents=True)
    report = {"jar_sha256": a.jar_sha256, "checker": sha(Path(__file__)),
              "adjusted_subject_sha256": sha(source_s), "baseline_pairs": len(reference),
              "relabelled_subjects": 1873, "comparisons": {}}
    for name, query, subject in [("relabel-chr23", q, mapped), ("increment-peak-start", shifted, s)]:
        folder = a.out / name
        folder.mkdir()
        write(folder / "query.tsv", query)
        write(folder / "subject.tsv", subject)
        alternative = sweep(query, subject)
        seen = {}
        for mode in ("native", "original"):
            target = folder / mode
            operation = "overlaps" if mode == "native" else "overlaps-original"
            cmd = ["java", "-jar", a.jar, "iranges", operation, "--query", folder / "query.tsv",
                   "--subject", folder / "subject.tsv", "--out", target, "--no-config", "--no-log"]
            if mode == "original":
                cmd.extend(["--rscript", a.rscript, "--r-library", a.r_library, "--runtime-version", "2.40.0"])
            subprocess.run(cmd, check=True)
            hits = rows(target / "hits.tsv")
            observed = [(int(t["query_index"]), int(t["subject_index"]), int(t["overlap_width"])) for t in hits]
            require(observed == sorted((i, j, n) for (i, j), n in alternative.items()), (name, mode))
            require(all(t["query_id"] == query[i-1]["id"] and t["subject_id"] == subject[j-1]["id"]
                        for (i, j, _), t in zip(observed, hits)), (name, mode, "Row identity"))
            seen[mode] = sha(target / "hits.tsv")
        require(seen["native"] == seen["original"], (name, "Package routes differ"))
        both = reference.keys() & alternative.keys()
        report["comparisons"][name] = {
            "pairs": len(alternative), "new": len(alternative) - len(both),
            "lost": len(reference) - len(both),
            "width_changed_among_shared": sum(reference[k] != alternative[k] for k in both),
            "distinct_queries": len({i for i, _ in alternative}),
            "distinct_subjects": len({j for _, j in alternative}), "hit_sha256": seen["native"],
        }
    require(sha(a.jar) == a.jar_sha256, "JAR changed during replay")
    (a.out / "sensitivity.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
