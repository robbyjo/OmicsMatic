#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Cross-check native arithmetic-mean OncodriveFML on artificial data. No study data required."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

SOURCE_SHA = "03ab1cb076007f86551cff99ba8a2d236c5deffa5be465ca5caa99ee0afdd44d"
HEADER = "GENE_ID MUTS MUTS_RECURRENCE SAMPLES P_VALUE Q_VALUE P_VALUE_NEG Q_VALUE_NEG SNP MNP INDELS SYMBOL".split()
CASES = [
    ("profile", 17, 100000, 1000000, 10, 100),
    ("partition", 4294967295, 100000, 100000, 10, 1),
    ("adaptive", 70, 19, 1457, 50, 1),
    ("single", 1, 200, 200, 10, 1),
]


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(folder):
    folder.mkdir(parents=True)
    abc = "ACGT"
    seq = ("GTATGACACGTTGACA" * 14) + "A" * 16 + "TCGTAC"
    (folder/"chr1.txt").write_bytes(seq.encode())
    (folder/"ref.fa").write_text(">chr1\n" + seq + "\n", encoding="ascii")
    elements = ["CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\tSTRAND\tSEGMENT"]
    for i, (lo, hi, gene) in enumerate([(5, 19, "A"), (28, 39, "A"), (12, 34, "B"),
              (44, 58, "C"), (70, 95, "D"), (101, 125, "E"), (140, 160, "F"),
              (164, 183, "G"), (200, 237, "H"), (63, 65, "Empty")]):
        elements.append(f"1\t{lo}\t{hi}\tg{gene}\t{gene}\t+\ts{i}")
    variants = ["CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE"]
    scores = []
    for pos in range(4, 238):
        ref = seq[pos-1]
        for j, alt in enumerate(abc):
            if alt == ref:
                continue
            score = (pos*7+j*5) % 31
            if pos == 45 and alt == ("A" if ref != "A" else "C"):
                score = 500
            if 164 <= pos <= 183:
                score = 2
            scores.append(f"1\t{pos}\t{ref}\t{alt}\t{score}")
    for i, pos in enumerate([5, 19, 19, 28, 30, 39, 12, 20, 26, 34, 45, 45, 45, 45,
                             45, 45, 45, 45, 70, 95, 101, 106, 125, 140, 160,
                             164, 183, 200, 215, 225, 241] + list(range(70, 91))):
        ref = seq[pos-1]
        alt = "A" if ref != "A" else "C"
        variants.append(f"1\t{pos}\t{ref}\t{alt}\ts{0 if 140 <= pos <= 160 else i}")
    for pos in (72, 107):
        ref = seq[pos-1:pos+2]
        variants.append(f"1\t{pos}\t{ref}\t{ref.translate(str.maketrans('ACGT','CGTA'))}\tm{pos}")
    variants.extend(["1\t75\t-\tTC\tins", "1\t109\t"+seq[108:110]+"\t-\tdel",
                     "1\t226\t-\tA\trepeat", "1\t64\tC\tG\tbadref"])
    for name, lines in [("elements", elements), ("variants", variants), ("scores", scores),
                        ("single", [variants[0], variants[1], variants[6]])]:
        (folder/(name+".tsv")).write_bytes(("\n".join(lines)+"\n").encode())
    weights = {a+b+c+">"+d: (i+1)*(j+1) for i, a in enumerate(abc) for b in abc
               for c in abc for j, d in enumerate(abc) if b != d}
    (folder/"weights.json").write_bytes(json.dumps(weights).encode())
    (folder/"zero.json").write_bytes(b"{}")


def table(path):
    with gzip.open(path, "rt", encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        check(reader.fieldnames == HEADER, "Unexpected output header")
        rows = sorted(reader, key=lambda row: row["GENE_ID"])
        check(len(set(row["GENE_ID"] for row in rows)) == len(rows), "Repeated element")
        return rows


def reference_run(root):
    import bgreference
    import oncodrivefml
    import tabix
    from oncodrivefml.main import main
    check(oncodrivefml.__version__ == "2.4.0", "Install the original OncodriveFML 2.4.0")
    src = root/"inputs"
    bgreference.REF_PATHS["hg38"] = str(src)
    bgreference.REF_MMAPS["hg38"] = {}
    score = src/"scores.tsv.gz"
    with score.open("xb") as f:
        subprocess.run(["bgzip", "-c", str(src/"scores.tsv")], stdout=f, check=True)
    subprocess.run(["tabix", "-s", "1", "-b", "2", "-e", "2", str(score)], check=True)
    check(len(list(tabix.open(str(score)).query("1", 5, 5))) == 3, "Use pytabix 0.0.2, including START")
    result = {}
    for name, seed, initial, maximum, minimum, chunk in CASES:
        conf = root/(name+".conf")
        conf.write_text(f"""[genome]
build = hg38
[signature]
method = file
path = "{src/'weights.json'}"
[score]
file = "{score}"
format = tabix
chr = 0
chr_prefix = ""
pos = 1
ref = 2
alt = 3
score = 4
[statistic]
method = amean
discard_mnp = False
sampling = {initial}
sampling_max = {maximum}
sampling_min_obs = {minimum}
sampling_chunk = {chunk}
    [[indels]]
        include = True
        max_size = 20
        method = max
        max_consecutive = 7
[settings]
cores = 1
seed = {seed}
""", encoding="utf8")
        variants = src/("single.tsv" if name == "single" else "variants.tsv")
        dest = root/("original-"+name)
        main(str(variants), str(src/"elements.tsv"), str(dest), str(conf), None)
        path, = dest.glob("*-oncodrivefml.tsv.gz")
        result[name] = table(path)
    return result

def compare(expected, actual):
    check(len(expected) == len(actual), "Different retained row count")
    errors = dict.fromkeys(HEADER[4:8], 0.0)
    for left, right in zip(expected, actual):
        for key in HEADER:
            x, y = left[key], right[key]
            if key in errors and x and y:
                delta = abs(float(x)-float(y))
                check(delta <= (0 if key.startswith("P_") else 1e-14),
                      f"{key} differs for {left['GENE_ID']}: {x} vs {y}")
                errors[key] = max(errors[key], delta)
            else:
                check(x == y, f"Different {key} or missing value: {x} vs {y}")
    return dict(rows=len(actual), max_absolute_error=errors,
                unadjusted=sum(not row["Q_VALUE"] for row in actual))


def verify(root, java, jar, original):
    src = root/"inputs"
    data = {}
    exits = {}

    def run(name, case, code, indexed=True, weight="weights.json"):
        profile, seed, initial, maximum, minimum, chunk = case
        dst = root/name
        mutations = "single.tsv" if profile == "single" else "variants.tsv"
        args = [java, "-jar", str(jar), "intogen", "fml", "--mutations", str(src/mutations),
                "--elements", str(src/"elements.tsv"), "--reference", str(src/"ref.fa"),
                "--scores", str(src/("scores.tsv.gz" if indexed else "scores.tsv")),
                "--signature", str(src/weight), "--seed", str(seed), "--out", str(dst)]
        if profile != "profile":
            args.extend(["--sampling", str(initial), "--sampling-max", str(maximum),
                         "--min-hits", str(minimum), "--chunk-millions", str(chunk)])
        p = subprocess.run(args, cwd=root, capture_output=True, timeout=180)
        if p.returncode == 3 and code != 3:
            print("SKIP3. Supply missing inputs. Inspect", dst/"WARNINGS.md", file=sys.stderr)
            sys.exit(3)
        check(p.returncode == code, f"{name} unexpected exit {p.returncode}. Check {dst}")
        exits[name] = code
        check(json.loads((dst/"analysis-status.json").read_text())["exit_code"] == code, name)
        notice = (dst/"WARNINGS.md").read_text(encoding="utf8")
        path = dst/"oncodrivefml.tsv.gz"
        if code:
            check(("SKIP3" if code == 3 else "FAIL2") in notice, name)
            check(not path.exists() and not (dst/"elements.tsv").exists(), "Partial results")
            return
        check("P042" in notice, "Study warning missing")
        data[name] = compare(original[profile], table(path))
        with (dst/"elements.tsv").open(encoding="utf8") as f:
            audit = {row["GENE_ID"]: row for row in csv.DictReader(f, delimiter="\t")}
        if profile == "profile":
            check(audit["gC"]["DRAWS"] == "1000000" and audit["gC"]["GE"] == "0", "Adaptive draw count")
            check(audit["gH"]["REPETITIVE_INDELS"] == "1", "Repeat filter")
            check(audit["gEmpty"]["STATUS"] == "no-scored-mutations", "Unscored element")
            check(audit["gD"]["SCORED"] == "25", "Check interval endpoints")
        if profile == "partition":
            check(int(audit["gD"]["DRAWS"])*int(audit["gD"]["SCORED"]) >= 2000000, "Partition missing")
        check(data[name]["rows"] == (1 if profile == "single" else 8), name)
        check(data[name]["unadjusted"] == 1, "Check BH eligibility")

    for case in CASES:
        run(case[0], case, 0)
    run("plain", CASES[0], 0, indexed=False)
    run("missing", CASES[0], 3, weight="missing.json")
    run("zero", CASES[0], 2, weight="zero.json")
    run("invalid", ("invalid", 1, 100, 99, 1, 1), 2)
    check(sha(root/"plain/oncodrivefml.tsv.gz") == sha(root/"profile/oncodrivefml.tsv.gz"), "Index changed results")
    report = dict(status="PASS", synthetic=True, cases=data, exits=exits, jar=sha(jar),
                  verifier=sha(Path(__file__)), release="2.4.0", source_archive=SOURCE_SHA)
    (root/"comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--source-archive", required=True, type=Path)
    args = parser.parse_args()
    if (not args.jar.is_file() or not args.source_archive.is_file() or sys.platform != "linux"
            or any(not shutil.which(tool) for tool in ("bgzip", "tabix", args.java))):
        print("SKIP3. Supply Linux with bgzip, tabix, Java, built JAR and release archive.", file=sys.stderr)
        return 3
    check(sha(args.source_archive) == SOURCE_SHA, "Wrong source archive. Supply the PyPI 2.4.0 tarball.")
    import tarfile
    os.environ.update(BGCACHE_HOME=str(args.work.resolve()/"cache"),
                      BBGLAB_HOME=str(args.work.resolve()/"bbglab"),
                      OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLCONFIGDIR=str(args.work.resolve()/"mpl"))
    import oncodrivefml
    location = Path(oncodrivefml.__file__).resolve().parent
    with tarfile.open(args.source_archive, mode="r:gz") as tar:
        for f in tar:
            head = "oncodrivefml-2.4.0/oncodrivefml/"
            if not f.isfile() or not f.name.startswith(head):
                continue
            file = location/f.name[len(head):]
            check(sha(file) == hashlib.sha256(tar.extractfile(f).read()).hexdigest(),
                  "Source mismatch in " + f.name)
    root = args.work.resolve()
    root.mkdir(parents=True)
    prepare(root/"inputs")
    reference = reference_run(root)
    report = verify(root, args.java, args.jar.resolve(), reference)
    print("PASS", report["cases"])
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ImportError as e:
        print("SKIP3.", e, "Install required packages where permitted.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        print("FAIL2.", e, "Inspect diagnostics and use a new output directory.", file=sys.stderr)
        sys.exit(2)
