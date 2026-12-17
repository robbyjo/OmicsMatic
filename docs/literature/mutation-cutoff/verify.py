# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R030 with the published definition and synthetic CADD values."""
import argparse
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

SOURCES = {
    "method.pdf": "47d4c7a185866b57fb227ffe43c1086575d869b7ac4ff6ed971c156ee5e19a10",
    "msc-aws.xml": "52039b6c5b15a85f1f5c0a1893bbd44428f79e0fbc6f7bf3009359d447806845",
    "r030.xml": "5bb65b96b338adba92f58c223d73916e63a11e9472e2bb94e20ed126f24913c8",
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def pin_sources(root):
    for name, sha in SOURCES.items():
        check(digest(root / name) == sha, "Restore the pinned method source " + name)
    for file, words in [("msc-aws.xml", ("above or equal", "MSC")),
                        ("r030.xml", ("CADD 1.3", "HGMD", "95% confidence interval"))]:
        text = " ".join("".join(ET.parse(root / file).getroot().itertext()).split())
        for word in words:
            check(word in text, f"Missing source definition in {file} for {word}")


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("java", "jar", "work", "receipt", "source"):
        p.add_argument("--" + opt, required=True, type=Path)
    args = p.parse_args()
    pin_sources(args.source)
    jar_sha = digest(args.jar)
    work = args.work
    check(not args.receipt.exists(), "Choose a new receipt path")
    work.mkdir(parents=True)
    header = ["gene", "chrom", "pos", "ref", "alt", "cadd_phred"]
    cols = ["Gene", "N_mutations", "Mean", "Median", "95CI_lower", "95CI_upper",
            "Min", "Max", "MSC", "Evidence"]
    genes = ["SYN" + str(i) for i in range(1, 51)]
    supplied, original, variants = [["gene", "msc", "evidence"]], [cols], [header]
    rows = [header + ["msc", "evidence", "status"]]
    summaries = [["gene", "total", "assessed", "unassessed", "meets_cutoff", "status"]]
    for i, gene in enumerate(genes, 1):
        threshold = f"{i//2}.{(i*13)%1000:03d}"
        kind = "proxy" if i % 2 else "HGMD"
        missing = i % 10 == 0
        if not missing:
            supplied.append([gene, threshold, kind])
            original.append([gene, 6, 24, 22, "0.001" if kind == "proxy" else threshold,
                             42, 0, 45, threshold, kind])
        scores = [threshold, threshold+"0000000000000001", "0", ".", "NA"][:1+i % 5]
        if i % 3 == 1:
            scores[0] = "0"
        if i % 6 == 1:
            scores = ["0", "0.001"]
        if missing:
            scores.append("NA")
        assessed, passing = 0, 0
        for j, score in enumerate(scores, 1):
            chrom = ["1", "2", "X", "Y"][i % 4]
            alt = "CT" if j == 2 else "A"
            variants.append([gene, "chr"+chrom, j, "C", alt, score])
            if score in ("NA", "."):
                status = "missing_both" if missing else "missing_score"
            elif missing:
                status = "missing_threshold"
            else:
                assessed += 1
                # Itan et al. Fig. 1C and Supplementary Methods pp. 12-13.
                if Fraction(score) < Fraction(threshold):
                    status = "below_cutoff"
                else:
                    passing += 1
                    status = "meets_cutoff"
            values = ["NA", "NA"] if missing else [threshold, kind]
            rows.append([gene, chrom, str(j), "C", alt, score, *values, status])
        n = len(scores)
        outcome = "prioritized" if passing else "below_cutoff" if n == assessed else "unresolved"
        summaries.append([gene, str(n), str(assessed), str(n-assessed), str(passing), outcome])
    scores = save(work / "variants.tsv", variants)
    canonical = save(work / "thresholds.tsv", supplied)
    exported = save(work / "supp2.tsv", original)
    results = {}

    def run(label, thresholds, code):
        out = work / label
        cmd = [args.java, "-jar", args.jar, "mutation-cutoff", "apply", "--variants", scores,
               "--thresholds", thresholds, "--out", out, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        check(proc.returncode == code, f"{label} exited {proc.returncode}\n{proc.stderr}")
        check(json.loads((out / "analysis-status.json").read_text())["exit_code"] == code, label)
        warning = (out / "WARNINGS.md").read_text(encoding="utf-8")
        if code:
            tag = "SKIP3" if code == 3 else "FAIL2"
            check(tag in proc.stderr and tag in warning and not list(out.glob("*.tsv")), tag)
            results[label] = {"exit_code": code}
            return
        check("lack scores" in warning and "lack gene thresholds" in warning, "Missing warnings")
        check(read_rows(out / "variants.tsv") == rows, "Variant outputs differ for " + label)
        check(read_rows(out / "genes.tsv") == summaries, "Gene outputs differ for " + label)
        results[label] = dict(exit_code=0, variant_rows=len(rows)-1, genes=len(genes),
                              variants_sha256=digest(out / "variants.tsv"), genes_sha256=digest(out / "genes.tsv"))

    run("canonical", canonical, 0)
    run("exported", exported, 0)
    run("missing", work / "absent.tsv", 3)
    run("duplicate", save(work / "duplicate.tsv", supplied+[supplied[1]]), 2)
    check(jar_sha == digest(args.jar), "Packaged JAR changed during verification")
    receipt = dict(jar_sha256=jar_sha, verifier_sha256=digest(Path(__file__)), sources=SOURCES,
                   comparison="published definition on synthetic scores", cases=results)
    with args.receipt.open("x", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Verified both threshold layouts on {len(rows)-1} rows, {len(genes)} genes, SKIP3 and FAIL2")


if __name__ == "__main__":
    main()
