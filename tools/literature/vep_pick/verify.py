#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison of native picks against unmodified, hash-checked VEP methods."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys


RELEASES = [87, 101, 105, 106, 107, 108, 109, 111, 115]
GROUPS = {"variant": "pick", "allele": "pick_allele", "gene": "per_gene", "allele-gene": "pick_allele_gene"}
FIELDS = ("Allele Consequence Gene Feature_type Feature BIOTYPE ALLELE_NUM CANONICAL "
          "APPRIS TSL CCDS MANE_SELECT MANE_PLUS_CLINICAL SOURCE PICK_LENGTH Existing_variation").split()
REFERENCE = Path(__file__).resolve().with_name("reference.pl")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def ranks(source, release):
    text = (source / f"{release}-Constants.pm").read_text(encoding="utf-8")
    terms = {}
    for block in re.findall(r"OverlapConsequence->new_fast\(\{(.*?)\}\s*\)", text, re.S):
        key = re.search(r"'SO_term'\s*=>\s*'([^']+)'", block)[1]
        terms[key] = int(re.search(r"'rank'\s*=>\s*'?(\d+)", block)[1])
    check(len(terms) >= 35, "Incomplete source rank table")
    return terms


def examples(terms):
    def tx(name, effect="intron_variant", **tags):
        row = dict.fromkeys(FIELDS, "")
        row.update(Allele="C", Consequence=effect, Gene="G", Feature_type="Transcript",
                   Feature=name, BIOTYPE="protein_coding", ALLELE_NUM="1", PICK_LENGTH="240",
                   SOURCE="Ensembl", Existing_variation="rs10")
        row.update(tags)
        return row

    # Put the less severe alternative first. Test every pair, including equal ranks.
    rows = [[tx("A", a), tx("B", b)] for a, b in itertools.combinations(
        sorted(terms, key=lambda x: (-terms[x], x)), 2)]
    for field, a, b in [
        ("CANONICAL", "", "YES"), ("MANE_SELECT", "", "NM_10"), ("MANE_PLUS_CLINICAL", "", "NM_11"),
        ("CCDS", "-", "CCDS10"), ("BIOTYPE", "lncRNA", "protein_coding"),
        ("APPRIS", "P2", "P1"), ("APPRIS", "A1", "P5"), ("APPRIS", "", "A2"),
        ("TSL", "4", "2"), ("TSL", "", "5"), ("PICK_LENGTH", "240", "241"),
        ("SOURCE", "RefSeq", "Ensembl"), ("SOURCE", "", "RefSeq"),
    ]:
        rows.append([tx("A", **{field: a}), tx("B", **{field: b})])
    rows.extend([
        [tx("first"), tx("second")],
        [tx("a", CANONICAL="YES"), tx("b", MANE_SELECT="NM_2")],
        [tx("a", "stop_gained"), tx("b", "intron_variant", CANONICAL="YES", BIOTYPE="lncRNA")],
        [tx("a", "splice_donor_variant"), tx("b", "missense_variant&splice_acceptor_variant")],
        [tx("a", "splice_acceptor_variant"), tx("b", "missense_variant&splice_donor_variant")],
    ])
    rng = random.Random(879983)
    vocabulary = sorted(terms)
    for i in range(144):
        row = []
        for j in range(rng.randint(2, 9)):
            alt = rng.choice(["C", "G"])
            a = tx(f"T{i}.{j}", "&".join(rng.sample(vocabulary, rng.randint(1, 3))),
                   Allele=alt, ALLELE_NUM="1" if alt == "C" else "2", Gene=rng.choice(["A", "B", "C"]),
                   BIOTYPE=rng.choice(["protein_coding", "lncRNA"]), PICK_LENGTH=str(rng.randint(101, 401)),
                   SOURCE=rng.choice(["RefSeq", "Ensembl"]), CANONICAL=rng.choice(["", "", "YES"]),
                   MANE_SELECT=rng.choice(["", "", "", "NM_8"]), CCDS=rng.choice(["", "-", "CCDS1"]),
                   MANE_PLUS_CLINICAL=rng.choice(["", "", "NM_9"]), APPRIS=rng.choice(["", "P3", "A1", "P1"]),
                   TSL=rng.choice(["", "5", "3", "1"]))
            if j == 0 and i % 3 == 0:
                a = tx("RF", "regulatory_region_variant", Feature_type="RegulatoryFeature",
                       BIOTYPE="promoter", Gene="", PICK_LENGTH="", SOURCE="")
            row.append(a)
        rows.append(row)
    return rows


def raw(a):
    return "|".join(a[k] for k in FIELDS)


def panel(path, release, rows):
    with path.open("x", encoding="utf-8", newline="\n") as out:
        out.write(f'##fileformat=VCFv4.2\n##VEP="v{release}"\n')
        out.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: ' + "|".join(FIELDS) + '">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i, row in enumerate(rows, 1):
            out.write(f"1\t{i}\t.\tA\tC,G\t.\tPASS\tCSQ=" + ",".join(map(raw, row)) + "\n")


def execute(command, directory, payload=None):
    result = subprocess.run(command, cwd=directory, input=payload, capture_output=True, timeout=120)
    if result.returncode:
        detail = result.stderr.decode("utf-8", errors="replace")[-950:]
        if result.returncode == 3:
            raise FileNotFoundError(detail)
        raise ValueError(f"Comparison failed with exit {result.returncode}. {detail}")
    return result.stdout


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def compare(args, release, rows, terms, group, override):
    label = f"{release}-{group}-" + ("custom" if override else "default")
    folder = args.out / label
    request = dict(release=release, mode=GROUPS[group], rows=rows)
    command = [args.java, "-Xmx192m", "-Dstdout.encoding=UTF-8", "-jar", args.jar, "vep-tools", "--select", "pick",
               "--release", str(release), "--group", group, "--input", f"{release}.vcf", "--out", label]
    if override:
        request["order"] = ["rank", "tsl", "appris", "length", "canonical", "refseq"]
        command += ["--pick-order", ",".join(request["order"])]
    expected = json.loads(execute([args.perl, REFERENCE.as_posix()], args.source, json.dumps(request).encode()))
    check(len(expected) == len(rows), label + " missing original rows")
    execute(command, args.out)
    audit = [r for r in table(folder / "audit.tsv") if r["decision"] != "NO_ANNOTATION"]
    chosen = list(table(folder / "selected.tsv"))
    check(chosen == [r for r in audit if r["decision"] == "SELECTED"], label + " inconsistent output files")
    offset = 0
    for i, (entries, picks) in enumerate(zip(rows, expected, strict=True), 1):
        block = audit[offset:offset+len(entries)]
        offset += len(entries)
        winners = [int(r["annotation_index"]) for r in block if r["decision"] == "SELECTED"]
        check(winners == picks, f"{label} row {i} expected {picks}, received {winners}")
        for j, (a, r) in enumerate(zip(entries, block, strict=True), 1):
            check(int(r["annotation_index"]) == j and int(r["input_row"]) == i and
                  r["raw_CSQ"] == raw(a) and r["ALT"] == a["Allele"], f"{label} row {i} alignment changed")
            check(int(r["minimum_rank"]) == min(terms[k] for k in a["Consequence"].split("&")),
                  f"{label} row {i} rank mismatch")
            check(int(r["winner_index"]) in picks, f"{label} row {i} wrong winner reference")
    check(offset == len(audit), label + " unexpected decisions")
    return dict(case=label, variants=len(rows), candidates=offset, selected=len(chosen),
                ties_resolved_by_input_order=sum(r["criterion"] == "INPUT_ORDER" for r in chosen),
                selected_sha256=digest(folder / "selected.tsv"), audit_sha256=digest(folder / "audit.tsv"))


def run(args):
    for key in ("java", "perl"):
        path = shutil.which(getattr(args, key))
        if not path:
            raise FileNotFoundError("Supply --" + key + " with a working executable")
        setattr(args, key, str(Path(path).resolve()))
    args.jar = args.jar.resolve()
    args.source = args.source.resolve()
    args.out = args.out.resolve()
    required = [args.jar, REFERENCE] + [args.source / f"{v}-{m}.pm" for v in RELEASES
                                       for m in ["OutputFactory", "Config", "Constants"]]
    for p in required:
        if not p.is_file():
            raise FileNotFoundError(f"Restore {p} using the source inventory in RESULTS.json")
    before = [digest(p) for p in required]
    args.out.mkdir(parents=True, exist_ok=False)
    check(b"--select pick" in execute([args.java, "-jar", args.jar, "vep-tools", "--help"], args.out),
          "Rebuild the JAR to refresh the VEP picker help")
    cases = []
    for v in RELEASES:
        terms = ranks(args.source, v)
        rows = examples(terms)
        panel(args.out / f"{v}.vcf", v, rows)
        for group, override in itertools.product(GROUPS, (False, True)):
            cases.append(compare(args, v, rows, terms, group, override))
        print(f"PASS. VEP {v} with {len(terms)} terms and {len(rows)} synthetic variants.", flush=True)
    check(before == [digest(p) for p in required], "A source module, comparator or project JAR changed")
    summary = dict(status="PASS", releases=RELEASES, comparisons=len(cases), synthetic=True,
                   study_reproduced=False, full_annotation_run=False, packaged_help=True,
                   original_methods=["filter_VariationFeatureOverlapAlleles",
                                     "pick_worst_VariationFeatureOverlapAllele",
                                     "pick_VariationFeatureOverlapAllele_per_gene"],
                   **{key: sum(c[key] for c in cases)
                      for key in ["variants", "candidates", "selected", "ties_resolved_by_input_order"]},
                   cases=cases)
    (args.out / "comparison.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "perl", "source", "jar", "out"):
        parser.add_argument("--" + key, type=str if key in ("java", "perl") else Path, required=True)
    try:
        run(parser.parse_args())
    except (FileNotFoundError, PermissionError) as error:
        print(f"SKIP3. {error}. Restore the required files or access and retry in a new directory.", file=sys.stderr)
        return 3
    except (ValueError, KeyError, TypeError, OSError, subprocess.SubprocessError) as error:
        print(f"FAIL2. {error}. Check the original source bytes and inspect the named case. Retry with a new --out.",
              file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
