#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare every reported hit, distance and EFO path on bounded real-reference controls."""
import argparse
from collections import Counter, defaultdict, deque
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile


EFO = "058db9689ef312bf0fef62cdc2533344cf0d4d7186b611af391e7513cea4ed24"
HITS = "55dd356345395cf88cbcdaa0986f6f43505d7c118d18dccef923bf3841a581fd"
GWAS = "e8d2372f64ea08da30129fcb5db5cb74824000a56e9749e5c6a5739e62865bc1"
CAPTURE = "27ab768d3ece6bbe45f7482d3b6ef8cbe613b679c6d0687b7650e9eb8946b44c"
CUTOFF = Decimal("5e-8")
STUDIES = {"GCST002227": 2, "GCST002461": 13, "GCST007269": 274, "GCST90020232": 223,
           "GCST90132671": 55, "GCST90308733": 2}
# Contrasts are deliberately chosen probes. They do not assert new associations.
# The memory probe is also moved to either edge and then one base beyond the search window.
PROBES = {
    "anthropometry": ("16", 53767042, ("EFO:0004302",)),
    "bmi": ("16", 53777876, ("EFO:0004340",)),
    "closest": ("16", 53777876, ("EFO:0004302", "EFO:0004340")),
    "body_fat": ("2", 633053, ("EFO:0004302",)),
    "ldl": ("19", 44908684, ("EFO:0004611",)),
    "lipid_tie": ("19", 44908684, ("EFO:0004732", "EFO:0004529")),
    "pulse": ("19", 664278, ("EFO:0005763",)),
    "memory": ("19", 44908684, ("EFO:0004874",)),
    "left": ("19", 44658684, ("EFO:0004874",)),
    "right": ("19", 45158684, ("EFO:0004874",)),
    "left_out": ("19", 44658683, ("EFO:0004874",)),
    "right_out": ("19", 45158685, ("EFO:0004874",)),
    "not_significant": ("4", 72858143, ("EFO:0004611",)),
    "negative": ("22", 1, ("EFO:0004340",)),
}
KEY = "trait chrom pos id"
MATCH = KEY + " source study hit_id hit_pos p term root depth distance"
SUMMARY = KEY + " gwas_hits ot_hits status"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def save_examples(folder):
    folder.mkdir()
    with (folder / "leads.tsv").open("x", encoding="utf-8", newline="\n") as leads, \
            (folder / "mapping.tsv").open("x", encoding="utf-8", newline="\n") as mapping:
        leads.write("trait\tchrom\tpos\tid\n")
        mapping.write("trait\tterm\n")
        for trait, (chrom, pos, roots) in sorted(PROBES.items()):
            leads.write(f"{trait}\t{chrom}\t{pos}\tprobe_{trait}\n")
            for root in roots:
                mapping.write(f"{trait}\t{root}\n")


def graph(path):
    parents = {}
    term = None
    section = False
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("["):
                term = None
                section = line.strip() == "[Term]"
            elif section and line.startswith("id: "):
                term = line.split()[1]
                parents[term] = set()
            elif term and line.startswith("is_a: "):
                parents[term].add(line.split()[1])
            elif term and line.startswith("is_obsolete: true"):
                del parents[term]
                term = None
    require(all(t in parents for _, _, roots in PROBES.values() for t in roots), "Check EFO release and roots")
    return parents


def lineage(term, parents):
    # Walk upwards from each reference term, independent of expansion from mapped roots.
    seen = {term: 0}
    queue = deque([term])
    while queue:
        node = queue.popleft()
        for parent in parents[node]:
            if parent in parents and parent not in seen:
                seen[parent] = seen[node] + 1
                queue.append(parent)
    return seen


def catalog(path):
    # Parse tab fields literally. A quote in the study title is part of the title.
    fields = ["CHR_ID", "CHR_POS", "SNPS", "STUDY ACCESSION", "P-VALUE", "MAPPED_TRAIT_URI"]
    with path.open(encoding="utf-8", newline="") as stream:
        header = stream.readline().rstrip("\r\n").split("\t")
        columns = [header.index(field) for field in fields]
        for line in stream:
            parts = line.rstrip("\r\n").split("\t")
            require(len(parts) == len(header), "Inconsistent GWAS Catalog row")
            chrom, pos, variant, study, p, raw = (parts[i] for i in columns)
            if not raw or not variant.strip() or not study.strip() or "NA" in (variant, study):
                continue
            if not re.fullmatch(r"[1-9][0-9]{0,8}", pos):
                continue
            labels = {uri.strip().rsplit("/", 1)[-1].replace("_", ":", 1) for uri in raw.split(",")}
            yield chrom, int(pos), variant, study, p, labels


def oracle(refs, hits):
    parents = graph(refs / "efo.obo")
    cache = {}
    groups = defaultdict(list)
    for trait, (chrom, pos, roots) in PROBES.items():
        groups[chrom].append((trait, pos, roots))
    result = Counter()
    ot = ((r["chrom"], int(r["pos"]), r["id"], r["study"], r["p"], {r["term"]}) for r in rows(hits))
    for source, records in (("GWAS", catalog(refs / "gwas.tsv")), ("OT", ot)):
        for chrom, pos, variant, study, value, terms in records:
            for trait, sentinel, roots in groups.get(chrom, ()):
                distance = abs(pos - sentinel)
                if pos <= 0 or distance > 250000:
                    continue
                try:
                    p = Decimal(value)
                except InvalidOperation:
                    continue
                if not p.is_finite() or not 0 <= p <= CUTOFF:
                    continue
                for term in terms & parents.keys():
                    if term not in cache:
                        cache[term] = lineage(term, parents)
                    paths = [(cache[term][r], r) for r in roots if r in cache[term]]
                    if paths:
                        depth, root = min(paths)
                        result[(trait, chrom, sentinel, "probe_" + trait, source, study, variant,
                                pos, p, term, root, depth, distance)] += 1
    return result


def check_results(directory, expected):
    observed = Counter()
    for row in rows(directory / "matches.tsv"):
        require(list(row) == MATCH.split(), "Unexpected matches columns")
        key = tuple(int(row[k]) if k in {"pos", "hit_pos", "depth", "distance"}
                    else Decimal(row[k]) if k == "p" else row[k] for k in MATCH.split())
        observed[key] += 1
    require(observed == expected, f"Missing matches {list((expected-observed).items())[:2]}, "
                                  f"unexpected {list((observed-expected).items())[:2]}")
    totals = Counter((row[0], row[4]) for row in expected.elements())
    detail = {}
    for row in rows(directory / "novelty.tsv"):
        require(list(row) == SUMMARY.split(), "Unexpected novelty columns")
        trait = row["trait"]
        require(trait in PROBES and trait not in detail, "Unexpected or duplicate trait")
        chrom, pos, _ = PROBES[trait]
        gwas, ot = totals[trait, "GWAS"], totals[trait, "OT"]
        status = "REPORTED" if gwas + ot else "NO_MATCH_IN_INPUTS"
        require(tuple(row.values()) == (trait, chrom, str(pos), "probe_" + trait, str(gwas), str(ot), status),
                f"Summary mismatch for {trait}")
        detail[trait] = dict(gwas=gwas, ot=ot, status=status)
    require(set(detail) == set(PROBES), "Missing probes")
    require(detail["negative"]["status"] == "NO_MATCH_IN_INPUTS", "Negative control changed")
    require(detail["bmi"]["gwas"] > 0, "No BMI GWAS Catalog hits")

    def require_hit(trait, study, pos, term, root, depth, p=None):
        require(any(r[0] == trait and r[4] == "OT" and r[5] == study and r[7] == pos
                    and r[9:12] == (term, root, depth) and (p is None or r[8] == Decimal(p)) for r in expected),
                f"Control mismatch for {trait} / {study}")

    for trait in ("bmi", "closest"):
        require_hit(trait, "GCST002227", 53777876, "EFO:0004340", "EFO:0004340", 0, "2e-14")
    require_hit("anthropometry", "GCST002227", 53777876, "EFO:0004340", "EFO:0004302", 2)
    require_hit("body_fat", "GCST90020232", 633053, "EFO:0007800", "EFO:0004302", 3)
    require_hit("ldl", "GCST90132671", 44908684, "EFO:0004611", "EFO:0004611", 0)
    for term in ("EFO:0004611", "EFO:0008589"):
        require_hit("lipid_tie", "GCST90132671", 44908684, term, "EFO:0004529", 1)
    for trait in ("memory", "left", "right"):
        require_hit(trait, "GCST90308733", 44908684, "EFO:0004874", "EFO:0004874", 0, "3e-374")
    require(detail["left_out"]["ot"] == detail["right_out"]["ot"] == 0, "Outside-window control changed")
    require(not any(r[4] == "OT" and r[7] in {44730874, 72858143} for r in expected),
            "Nonsignificant Open Targets leads were included")
    summary = {r["source"]: r for r in rows(directory / "summary.tsv")}
    require(int(summary["OT"]["rows"]) == 624 and int(summary["OT"]["nonsignificant"]) == 8
            and int(summary["OT"]["eligible_rows"]) == 616, "Open Targets eligibility mismatch")
    counts = {s: sum(v[s] for v in detail.values()) for s in ("gwas", "ot")}
    require(len(summary) == 2 and all(int(summary[s.upper()]["matches"]) == n for s, n in counts.items()),
            "Source totals differ")
    counts.update(sentinels=len(PROBES), matches=observed.total(),
                  reported=sum(v["status"] == "REPORTED" for v in detail.values()),
                  exact=sum(n for r, n in expected.items() if r[11] == 0),
                  descendant=sum(n for r, n in expected.items() if r[11] > 0),
                  boundary=sum(n for r, n in expected.items() if r[12] == 250000))
    return counts, detail


def execute(cmd, cwd):
    result = subprocess.run(cmd, cwd=cwd, timeout=480, capture_output=True)
    if result.returncode == 3:
        raise FileNotFoundError("Missing prerequisite for packaged run")
    require(result.returncode == 0, f"Process returned {result.returncode}: {result.stderr[-600:].decode(errors='replace')}")


def replay(refs, work):
    dest = work / "ot"
    adapter = Path(__file__).resolve().with_name("opentargets.py")
    execute([sys.executable, "-B", adapter, "--replay", refs / "capture.zip", "--out", dest], work)
    manifest = json.loads((dest / "manifest.json").read_bytes())
    require(manifest["status"] == "PASS" and manifest["release"] == "26.12"
            and manifest["assembly"] == "GRCh38" and manifest["capture_sha256"] == digest(dest / "capture.zip") == CAPTURE
            and manifest["hits_sha256"] == digest(dest / "hits.tsv") == HITS
            and manifest["audit_sha256"] == digest(dest / "audit.tsv"), "Open Targets capture integrity failure")
    require({k: v["count"] for k, v in manifest["studies"].items()} == STUDIES and len(manifest["pages"]) == 10
            and manifest["counts"] == dict(sets=569, hits=624, audit=624, omitted=0, duplicates=0),
            "Open Targets source counts changed")
    return dest / "hits.tsv"


def run(args):
    require(not args.out.exists() and not args.out.is_symlink(), "Choose a fresh JSON destination")
    if args.examples is not None:
        require(not args.examples.exists() and not args.examples.is_symlink(), "Choose a fresh examples directory")
    refs = args.refs.resolve(strict=True)
    jar = args.jar.resolve(strict=True)
    java = args.java.resolve(strict=True)
    sources = {}
    for name, pin in (("gwas.tsv", GWAS), ("efo.obo", EFO), ("capture.zip", CAPTURE)):
        file = refs / name
        require(digest(file) == pin, f"Verify reference version and checksum of {name}")
        sources[name] = dict(bytes=file.stat().st_size, sha256=pin)
    report = dict(jar_sha256=digest(jar), sources=sources, catalog_release="2025-03-27", efo_release="3.76.0",
                  ot_release="26.12", hits_sha256=HITS, build="GRCh38",
                  scope="Real reference signals at deliberately chosen probes. The restricted comparison "
                        "cannot establish historical novelty or reproduce the complete publication.")
    with TemporaryDirectory(prefix="ukb-novelty-") as temp:
        folder = Path(temp)
        inputs = folder / "inputs"
        save_examples(inputs)
        hits = replay(refs, folder)
        expected = oracle(refs, hits)
        dest = folder / "compare"
        execute([java, "-jar", jar, "ukb-loci", "novelty",
                 "--input", inputs / "leads.tsv", "--mapping", inputs / "mapping.tsv",
                 "--efo", refs / "efo.obo", "--catalog", refs / "gwas.tsv", "--opentargets", hits,
                 "--catalog-release", report["catalog_release"], "--ot-release", report["ot_release"],
                 "--build", report["build"], "--out", dest, "--no-config", "--no-log"], folder)
        report["counts"], report["probes"] = check_results(dest, expected)
        report["tables"] = {p.name: digest(p) for p in (inputs / "leads.tsv", inputs / "mapping.tsv",
                            dest / "matches.tsv", dest / "novelty.tsv", dest / "summary.tsv")}
    require(all(digest(refs / name) == v["sha256"] for name, v in sources.items())
            and digest(jar) == report["jar_sha256"], "Inputs changed during comparison")
    if args.examples is not None:
        save_examples(args.examples)
    report["status"] = "PASS"
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print("PASS.", report["counts"])
    print("WARNING.", report["scope"], file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "refs", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--examples", type=Path, help="New directory for leads.tsv and mapping.tsv")
    try:
        run(parser.parse_args())
    except FileNotFoundError as exc:
        print("SKIP3. Restore Java, JAR, source snapshots and required parent folders.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, TypeError, KeyError, IndexError, InvalidOperation,
            csv.Error, zipfile.BadZipFile, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the source edition, CLI outputs and new destinations.", exc, file=sys.stderr)
        sys.exit(2)
