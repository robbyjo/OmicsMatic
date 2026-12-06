"""Compare complete study-derived Yak databases and applicable trio reports against upstream.

Retain this program's output in a private study directory. Only reviewed aggregates
belong in the public study comparison. Parental FASTA reference chromosomes use
an explicit one-copy threshold, distinct from sequencing-read thresholds.
"""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from original_compare import command, encoded_counts, report, sha


def analyze(name, reads, version, bloom, work, jar, runtime):
    dest = work / name
    dest.mkdir()
    original = runtime / version / "bin/yak"
    direct = dest / "original.yak"
    command([original, "count", "-t", 4, "-k", 31, "-p", 10, "-H", 4,
             "-b", bloom, "-o", direct, reads], dest / "original.log")
    databases = [direct]
    for mode in ("count", "count-original"):
        output = dest / mode
        extra = ["--executable", original, "--threads", 4] if mode.endswith("original") else []
        command(["java", "-Xmx24g", "-jar", jar, "yak", mode, "--reads", reads,
                 "--k", 31, "--prefix-bits", 10, "--bloom-bits", bloom,
                 "--bloom-hashes", 4, "--out", output] + extra, dest / (mode + ".log"))
        databases.append(output / "counts.yak")
    return dict(name=name, release=version, bloom_bits=bloom, **encoded_counts(databases))


def evaluate(name, paternal, maternal, genome, minimum, middle, work, jar, runtime):
    dest = work / name
    dest.mkdir()
    original = runtime / "r66/bin/yak"
    direct = dest / "original.tsv"
    command([original, "trioeval", "-t", 1, "-c", minimum, "-d", middle, "-n", 2,
             work / paternal / "original.yak", work / maternal / "original.yak", genome],
            dest / "direct.log", direct)
    reference, types, totals, _ = report(direct)
    for mode, db in (("trioeval", "count"), ("trioeval-original", "count-original")):
        output = dest / mode
        extra = ["--executable", original, "--threads", 1] if mode.endswith("original") else []
        command(["java", "-Xmx24g", "-jar", jar, "yak", mode,
                 "--paternal", work / paternal / db / "counts.yak",
                 "--maternal", work / maternal / db / "counts.yak", "--assembly", genome,
                 "--min-count", minimum, "--mid-count", middle, "--out", output] + extra,
                dest / (mode + ".log"))
        if (output / "trioeval.tsv").read_bytes() != reference:
            raise ValueError("Trio report differs for " + name)
    return dict(name=name, record_types=dict(types), totals=totals,
                reports_byte_identical=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "runtime", "sources", "study", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--paper", choices=["P164", "P235"], required=True)
    args = parser.parse_args()
    work = args.output.resolve()
    work.mkdir(parents=True, exist_ok=False)
    if args.paper == "P164":
        definitions = [(strain, args.sources / ("P164-anchor-" + strain + ".fa"), "r66", 0)
                       for strain in ("B6", "CAST")]
    else:
        definitions = [(name, args.study / "P235-input" / (name + ".fa.gz"), "r56", 24)
                       for name in ("HG00512", "HG00513", "HG03124", "HG03123", "NA12891", "NA12892")]
    with ThreadPoolExecutor(max_workers=2) as executor:
        futures = [executor.submit(analyze, *item, work, args.jar, args.runtime) for item in definitions]
        counts = [f.result() for f in futures]
    comparisons = []
    if args.paper == "P164":
        for strain in ("B6", "CAST"):
            comparisons.append(evaluate("final-" + strain, "B6", "CAST",
                                        args.sources / ("P164-t2t-" + strain + ".fa"),
                                        1, 1, work, args.jar, args.runtime))
    receipt = dict(paper=args.paper, jar_sha256=sha(args.jar), databases=counts,
                   evaluations=comparisons)
    (work / "comparison.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
