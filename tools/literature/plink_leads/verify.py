#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check PLINK clumps on simulated data and grouping rules on two public workbooks."""
import argparse
import collections
import hashlib
import io
import json
from pathlib import Path
import random
import re
import runpy
import shutil
import sys
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
HELPER = HERE.parent / "plink_strata" / "verify.py"
ops = runpy.run_path(str(HELPER))
execute, read, table = [ops[k] for k in ("execute", "read", "table")]


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def workbook(location, paper):
    docs = ROOT / "docs/literature"
    if paper == "P035":
        pin = {
            "source": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx",
            "bytes": 3271298,
            "sha256": "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765",
        }
        tabs = {42: "Suppl. Table 41", 43: "Suppl. Table 42"}
    else:
        files = json.loads((docs / "biostrings/P097-REFERENCES.json").read_text(encoding="utf8"))
        pin = files["public_reference_files"]["41588_2025_2413_MOESM10_ESM.xlsx"]
        tabs = {2: "ST1", 3: "ST2", 4: "ST3"}
    if location == "public":
        with urllib.request.urlopen(pin["source"], timeout=90) as response:
            raw = response.read(pin["bytes"] + 1)
    else:
        raw = Path(location).read_bytes()
    assert digest(raw) == pin["sha256"] and len(raw) == pin["bytes"]
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        sheets = [s.attrib["name"] for s in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
        assert all(sheets[i-1] == name for i, name in tabs.items())
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def getrows(i):
            with book.open(f"xl/worksheets/sheet{i}.xml") as sheet:
                for _, row in ET.iterparse(sheet):
                    if row.tag.endswith("}row"):
                        a = {}
                        for col in row.findall("./{*}c"):
                            value = col.findtext("{*}v")
                            if value is not None:
                                a[re.sub("[0-9]", "", col.get("r"))] = strings[int(value)] if col.get("t") == "s" else value
                        if a:
                            yield a
                        row.clear()

        return {k: pin[k] for k in ("source", "sha256", "bytes")}, [list(getrows(i)) for i in tabs]


def ccgwas(work, location, run):
    report, (a, b) = workbook(location, "P035")
    assert a[-1]["A"].startswith("Note.") and b[-1]["A"].startswith("Note.")
    intervals, groups = a[3:-1], b[2:-1]
    assert (len(intervals), len(groups)) == (412, 109)
    table(work / "intervals.tsv", [["trait", "chr", "pos", "id", "p", "start", "end"],
                                    *[[r[k] for k in "ABIHTCD"] for r in intervals]])
    run("intervals.tsv", "merged", "--scope pooled --span input --merge-bp 100000 --gap le")
    assigned = read(work / "merged/membership.tsv")
    loci = read(work / "merged/loci.tsv")
    key = lambda r: "_".join(r[k] for k in ("trait", "chr", "pos"))
    sets = collections.defaultdict(set)
    for r in assigned:
        sets[r["locus"]].add(key(r))
    assert len(loci) == len(sets) == 109 and sum(map(len, sets.values())) == len(assigned) == 412
    assert len({key(r) for r in assigned}) == 412
    assert {key(r) for r in assigned} == {"_".join(r[k] for k in "ABI") for r in intervals}
    matched, differences = set(), []
    for r in groups:
        listed = {s.strip() for s in r["C"].split(",")}
        hits = [i for i, members in sets.items() if listed <= members]
        assert len(hits) == 1 and hits[0] not in matched
        i = hits[0]
        matched.add(i)
        if listed != sets[i]:
            differences.append(sorted(sets[i] - listed))
    missing = sorted(x for group in differences for x in group)
    # Check the unlisted keys independently of the Java locus numbering.
    printed = {s.strip() for r in groups for s in r["C"].split(",")}
    all_keys = {"_".join(r[k] for k in "ABI") for r in intervals}
    assert len(matched) == 109 and len(differences) == 4
    assert len(missing) == 11 and missing == sorted(all_keys - printed)
    report.update(intervals=len(assigned), merged=len(loci), matched=len(matched),
                  exact=len(matched)-len(differences), unlisted_members_by_group=differences)
    return report


def proteins(work, location, run):
    report, sheets = workbook(location, "P097")
    st1, primary, st3 = (s[2:] for s in sheets)
    assert (len(st1), len(primary), len(st3)) == (1980, 364, 438)
    pairs = {(r["P"], r["Z"]) for r in primary}
    assert len(pairs) == len(primary) and pairs == {(r["B"], r["E"]) for r in st3 if r["M"] == "1"}
    assert len({r["P"] for r in primary}) == 343 and len({r["Z"] for r in primary}) == 327
    hits = [r for r in st1 if float(r["K"]) < 5e-8]
    assert len(hits) == 345 and {r["B"] for r in hits if (r["A"], r["E"]) not in pairs} == {"V9GYE7", "B1AKG0"}
    header = ["trait", "chr", "pos", "id", "p"]
    table(work / "proteins.tsv", [header, *[[r[k] for k in ("P", "AB", "AC", "Z", "AJ")] for r in primary]])
    run("proteins.tsv", "regional", "--scope pooled --lead-bp 10000000 --cutoff 5e-8 --boundary strict")
    kept = read(work / "regional/leads.tsv")
    suppressed = read(work / "regional/suppressed.tsv")
    assert len(kept) == 361 and len(suppressed) == 3
    assert {(r["trait"], r["id"]) for r in kept + suppressed} == pairs
    assert {r["trait"] for r in suppressed} == {"PROT002266_NP1", "PROT013234_NP3"}
    partitions = {}
    for locus, role, cutoff, size in (("F", "G", "0.9", 308), ("D", "E", "0.6", 295)):
        # Preserve the authors' group labels and assign a unique key to each association.
        # This checks the sentinel within each supplied locus, without estimating LD.
        prefix = "groups-" + cutoff
        rows = [[r[locus], r["AB"], r["AC"], r["P"] + "_" + r["Z"], r["AJ"]] for r in primary]
        table(work / (prefix + ".tsv"), [header, *rows])
        run(prefix + ".tsv", prefix, "--scope trait --merge-bp 1000000 --gap le")
        selected = read(work / prefix / "loci.tsv")
        members = read(work / prefix / "membership.tsv")
        assert len(members) == 364 and len(selected) == size == len({r[locus] for r in primary})
        assert {(r["trait"], r["id"]) for r in members} == {(r[0], r[3]) for r in rows}
        assert len({r["scope"] for r in selected}) == size
        unlabeled = {}
        for r in selected:
            subset = [x for x in primary if x[locus] == r["scope"]]
            labels = [x for x in subset if x[role] == "SENTINEL"]
            assert int(r["pairs"]) == len(subset)
            if labels:
                x, = labels
                assert x["P"] + "_" + x["Z"] == r["lead_id"]
            else:
                x, = subset
                unlabeled[r["scope"]] = x["Z"]
        assert len(unlabeled) == 2 and set(unlabeled.values()) == {"9:136132754:C:A", "13:24943133:C:T"}
        partitions[cutoff] = dict(supplied_loci=size, labeled_sentinels_matched=size-len(unlabeled),
                                  singletons_without_sentinel=unlabeled)
    report.update(primary_pairs=len(pairs), proteins=343, markers=327, literal_10Mb_retained=len(kept),
                  literal_10Mb_suppressed=suppressed, supplied_partitions=partitions)
    return report


def compare(work, plink, run):
    # Exact matches, intermediate LD, low LD and the 250 kb boundary.
    rng = random.Random(9723)
    n, blocks = 128, 32
    ids, pairs = {}, []
    calls = bytearray(b"\x6c\x1b\x01")
    bim = []
    for block in range(blocks):
        chromosome, origin = 1 + block // 8, 1000 + (block % 8) * 900000
        order = list(range(n))
        rng.shuffle(order)
        left, right = order[:n//2], order[n//2:]
        for j, (offset, swaps) in enumerate([(0, 0), (50, 0), (2000, 1), (4000, 4),
                                              (5000, 28), (249999, 0), (250000, 0)]):
            id_ = "v%d_%d" % (block, j)
            first = set(left[swaps:] + right[:swaps])
            for i in range(0, n, 4):
                calls.append(sum(3 << (2*k) for k in range(4) if i+k in first))
            pos = origin + offset
            bim.append([chromosome, id_, 0, pos, "G", "A"])
            p = f"{10000 + block * 10 + j}e-16"
            ids[id_] = p
            pairs.append(["A", chromosome, pos, id_, p])
            if j in (0, 3):
                pairs.append(["B", chromosome, pos, id_, "1e-9"])
    # Put weaker pairs first. Only the best report per ID goes to PLINK.
    pairs.reverse()
    (work / "panel.bed").write_bytes(calls)
    table(work / "panel.bim", bim)
    table(work / "panel.fam", [["F", "i%d" % i, 0, 0, 1+i%2, -9] for i in range(n)])
    table(work / "hits.tsv", [["trait", "chr", "pos", "id", "p"], *pairs])
    table(work / "assoc.tsv", [["SNP", "P"], *ids.items()])
    panel = "--scope pooled --bfile panel --kb 250 --r2-list 0.9,0.6 --span members"
    run("hits.tsv", "ld", panel)
    observed = read(work / "ld/membership.tsv")
    assert len(observed) == 2*len(pairs)
    passed = {}
    for cutoff in ("0.9", "0.6"):
        name = "plink-" + cutoff
        execute([plink, "--bfile", "panel", "--clump", "assoc.tsv", "--clump-p1", "5e-8",
                 "--clump-p2", "0.01", "--clump-kb", "250", "--clump-r2", cutoff,
                 "--threads", "1", "--memory", "128", "--out", name], work)
        lines = [line.split() for line in (work / (name + ".clumped")).read_text().splitlines() if line.strip()]
        expected = {}
        for line in lines[1:]:
            row = dict(zip(lines[0], line, strict=True))
            others = [] if row["SP2"] == "NONE" else [x.removesuffix("(1)") for x in row["SP2"].split(",")]
            for id_ in [row["SNP"], *others]:
                assert id_ not in expected
                expected[id_] = row["SNP"]
        native = [r for r in observed if r["r2_cutoff"] == cutoff]
        assert expected.keys() == ids.keys() and len(native) == len(pairs)
        assert {(r["trait"], r["id"]) for r in native} == {(r[0], r[3]) for r in pairs}
        assert all(expected[r["id"]] == r["index_id"] and r["index_trait"] == "A" for r in native)
        assert sum(r["sentinel"] == "true" for r in native) == len(lines)-1
        passed[cutoff] = dict(marker_assignments=len(expected), pairs=len(native), clumps=len(lines)-1)
    assert passed["0.9"]["clumps"] > passed["0.6"]["clumps"]
    return dict(founders=n, variants=len(ids), pairs=len(pairs), comparisons=passed,
                simulated_panel_sha256=digest(calls))


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--plink1", type=Path, required=True)
    parser.add_argument("--p035", help="Local P035 workbook or public for in-memory retrieval")
    parser.add_argument("--p097", help="Local P097 workbook or public for in-memory retrieval")
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    java = shutil.which(args.java)
    if not java or not args.plink1.is_file() or not args.jar.is_file():
        print("SKIP3. Supply accessible Java, PLINK 1.9 and JAR paths. Only verification requires PLINK.",
              file=sys.stderr)
        return 3
    if args.work is None:
        parser.error("Use --work with a new directory")
    work = args.work.resolve()
    work.mkdir()
    examples, exits = [], []

    def run(source, dest, opts, code=0):
        cmd = ["plink-clump", "leads", "--input", source, "--genome-build", "GRCh37",
               *opts.split(), "--out", dest, "--no-config", "--no-log"]
        call = execute([java, "-jar", args.jar.resolve(), *cmd], work, code)
        if not code:
            examples.append("java -jar omicsmatic.jar " + " ".join(cmd))
        else:
            assert ("SKIP3" if code == 3 else "FAIL2") in call.stderr
            assert (work / dest / "WARNINGS.md").exists() and not (work / dest / "loci.tsv").exists()
            exits.append(code)

    simulated = compare(work, args.plink1.resolve(), run)
    run("absent.tsv", "skipped", "--scope pooled", 3)
    run("hits.tsv", "no-panel", "--scope pooled --r2-list .9 --bfile absent --kb 250", 3)
    run("hits.tsv", "gap", "--scope pooled --merge-bp 100000", 2)
    run("hits.tsv", "boundary", "--scope trait --cutoff 5e-8", 2)
    studies = {}
    for paper, location, method in (("P035", args.p035, ccgwas), ("P097", args.p097, proteins)):
        if location:
            try:
                studies[paper] = method(work, location, run)
            except (FileNotFoundError, urllib.error.URLError, TimeoutError) as exc:
                print(f"SKIP3. Restore {paper} workbook and retry in a new folder. {exc}", file=sys.stderr)
                return 3
    print(json.dumps(dict(studies=studies, simulated=simulated, examples=examples, exit_checks=exits), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
