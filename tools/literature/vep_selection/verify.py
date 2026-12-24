#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck Ensembl consequence ranks, original VEP outputs and transcript-specific mask behavior."""

import argparse
import csv
import hashlib
import itertools
import json
import re
import subprocess
import sys
import tempfile
import zipfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
ARCHIVE = ROOT / "src/test/resources/org/jlinalg/genetics/loftee-original/controls-v1.zip"
FIELDS = "Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM"
HEADER = ('##fileformat=VCFv4.2\n##VEP="v105"\n'
          '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: {}">\n'
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
CONSTANTS = {105: "1243a817526c90c415e9b6237f2023f3ba7ded0870b465b8f011fc57fcd9cd3f",
             106: "1243a817526c90c415e9b6237f2023f3ba7ded0870b465b8f011fc57fcd9cd3f",
             108: "2a674aa3ee0168a3950ed44854296facea9593c45b8039657e3604226f6ad313"}
SIX = {"stop_gained", "stop_lost", "start_lost", "frameshift_variant",
       "splice_acceptor_variant", "splice_donor_variant"}


def digest(p):
    with p.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
        return h.hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def definitions(folder):
    ranks = {}
    for release, expected in CONSTANTS.items():
        path = folder / f"Constants-{release}.pm"
        if digest(path) != expected:
            raise ValueError(f"Wrong Ensembl Variation release {release} Constants.pm")
        groups = path.read_text(encoding="utf8").split("Bio::EnsEMBL::Variation::OverlapConsequence->new_fast({")[1:]
        found = {}
        for group in groups:
            text = group.split("\n}")[0]
            name = re.search(r"'SO_term'\s*=>\s*'([^']+)'", text)[1]
            rank = int(re.search(r"'rank'\s*=>\s*'(\d+)'", text)[1])
            if name in found:
                assert found[name] == rank
            found[name] = rank
        assert len(found) == 40
        if ranks:
            assert ranks == found
        ranks = found
    return ranks


def compare_ranks(work, ranks, run):
    # All ordered pairs. A second allele and another gene detect unintended cross-group selection.
    vcf = work / "all-ranks.vcf"
    expected = {}
    with vcf.open("w", encoding="utf8", newline="\n") as f:
        f.write(HEADER.format(FIELDS))
        for i, (left, right) in enumerate(itertools.product(sorted(ranks), repeat=2), 1):
            blocks = [f"C|{left}|G|Transcript|T1|protein_coding|1",
                      f"C|{right}|H|Transcript|T2|protein_coding|1",
                      f"T|{right}&{left}|G|Transcript|T3|protein_coding|2",
                      "T|transcript_ablation|G|Transcript|T4|lncRNA|2"]
            expected[i] = (left, right, blocks)
            f.write(f"1\t{i}\t.\tA\tC,T\t.\tPASS\tCSQ={','.join(blocks)}\n")
    counts = {}
    for group in ("allele", "allele-gene"):
        result = run(group, "worst", vcf, "--group", group, "--mask", "six-term")
        assert len(rows(result / "audit.tsv")) == 4*len(expected)
        data = rows(result / "selected.tsv")
        selected = {(int(r["input_row"]), int(r["annotation_index"])): r for r in data}
        assert len(selected) == len(data)
        for i, (left, right, blocks) in expected.items():
            lowest = min(ranks[left], ranks[right])
            for j, terms in enumerate(([left], [right], [right, left]), 1):
                best = min(map(ranks.get, terms))
                if group == "allele" and best != lowest:
                    assert (i, j) not in selected
                    continue
                row = selected.pop((i, j))
                assert row["raw_CSQ"] == blocks[j-1] and row["ALT"] == ("T" if j==3 else "C")
                assert int(row["minimum_rank"]) == best
                assert row["minimum_terms"] == "&".join(t for t in dict.fromkeys(terms) if ranks[t] == best)
                assert row["category"] == ("PLOF" if SIX.intersection(terms) else "OUTSIDE")
        assert not selected
        counts[group] = dict(selected=len(data), sha256=digest(result / "selected.tsv"))
    return dict(rows=len(expected), annotations=len(expected)*4, source_sha256=digest(vcf), groups=counts)


def original_controls(work, ranks, run):
    reports = {}
    with zipfile.ZipFile(ARCHIVE) as z:
        for path in z.namelist():
            if not path.endswith("/original/original.vcf"):
                continue
            name = path.split("/")[0]
            vcf = work / f"{name}.vcf"
            original = work / f"{name}-input.vcf"
            vcf.write_bytes(z.read(path))
            original.write_bytes(z.read(name + "/inputs/input.vcf"))
            before = [l for l in original.read_text().splitlines() if not l.startswith("#")]
            source = vcf.read_text().splitlines()
            fields = next(l.split("Format: ")[1].split('"')[0].split("|") for l in source
                          if l.startswith("##INFO=<ID=CSQ,"))
            records = [l for l in source if not l.startswith("#")]
            assert len(records) == len(before) == 15
            expected, total = [], 0
            for idx, line in enumerate(records, 1):
                values = line.split("\t")
                assert values[:7] == before[idx-1].split("\t")[:7]
                alternates = values[4].split(",")
                csq = next(k[4:] for k in values[7].split(";") if k.startswith("CSQ="))
                candidates = []
                for j, raw in enumerate(csq.split(","), 1):
                    total += 1
                    info = dict(zip(fields, raw.split("|"), strict=True))
                    if info["BIOTYPE"] != "protein_coding" or info["Feature_type"] != "Transcript":
                        continue
                    num = int(info["ALLELE_NUM"])
                    rank = min(ranks[t] for t in info["Consequence"].split("&"))
                    candidates.append((idx, j, num, alternates[num-1], raw, rank))
                for row in candidates:
                    if row[-1] == min(x[-1] for x in candidates if x[2] == row[2]):
                        expected.append(row)
            result = run(name, "worst", vcf, "--group", "allele", "--original", original)
            actual = [(int(r["input_row"]), int(r["annotation_index"]), int(r["allele_number"]),
                       r["ALT"], r["raw_CSQ"], int(r["minimum_rank"])) for r in rows(result / "selected.tsv")]
            assert actual == expected and len(rows(result / "audit.tsv")) == total
            reports[name] = dict(variants=len(records), annotations=total, selected=len(actual),
                                 input_sha256=digest(original), annotated_sha256=digest(vcf),
                                 selected_sha256=digest(result / "selected.tsv"))
    assert len(reports) == 4
    return reports


def compare_masks(work, run):
    # The same sequence of selected annotations is classified with two distinct study definitions.
    # Expected categories are explicit, not computed by a second copy of the selection code.
    fixtures = [
        ("stop_gained", "HC|1|40|0|0|1|0", "PLOF", "PLOF"),
        ("splice_donor_variant", "LC|||0|0|0|0", "DAMAGING", "DAMAGING"),
        ("frameshift_variant", "|||0|0|0|0", "UNRESOLVED", "UNRESOLVED"),
        ("missense_variant", "|0.773|2|0|0|0|0", "DAMAGING", "DAMAGING"),
        ("missense_variant", "|0.77299|28.1|0|0|0|0", "DAMAGING", "DAMAGING"),
        ("inframe_deletion", "||7|0|0.2|0|0", "DAMAGING", "OTHER_MISSENSE"),
        ("missense_variant", "|0.5|6|0|0|0|0.5", "DAMAGING", "DAMAGING"),
        ("splice_region_variant&synonymous_variant", "||5|0.1999|0|0|0", "SYNONYMOUS", "SYNONYMOUS"),
        ("synonymous_variant", "||2|0.2|0|0|0", "DAMAGING", "OUTSIDE"),
        ("synonymous_variant", "||2|0||0|0", "UNRESOLVED", "UNRESOLVED"),
        ("protein_altering_variant", "||30|0|0|0|0", "OUTSIDE", "DAMAGING"),
        ("missense_variant", "||4|0|0|0|0", "UNRESOLVED", "UNRESOLVED"),
        ("stop_lost", "||12|0|0|0|0", "OTHER_MISSENSE", "OTHER_MISSENSE"),
        ("intron_variant", "||2|0|0|0|0", "OUTSIDE", "OUTSIDE"),
    ]
    text = HEADER.format(FIELDS + "|CANONICAL|MANE_SELECT|LoF|REVEL|CADD_PHRED|DS_AG|DS_AL|DS_DG|DS_DL")
    for i, (term, scores, _, _) in enumerate(fixtures, 1):
        text += (f"1\t{i}\t.\tA\tC,G\t.\tPASS\tCSQ="
                 "C|stop_gained|A|Transcript|A1|protein_coding|1|YES||HC|||0|0|0|0,"
                 f"C|{term}|A|Transcript|A2|protein_coding|1||NM_01|{scores},"
                 f"C|{term}|B|Transcript|B1|protein_coding|1|YES||{scores},"
                 "G|stop_gained|A|Transcript|A1|protein_coding|2|YES||HC|||0|0|0|0\n")
    vcf = work / "mask.vcf"
    vcf.write_text(text, encoding="utf8", newline="\n")
    mapping = work / "map.tsv"
    mapping.write_text("gene\ttranscript\tpriority\nA\tA1\tGENCODE_CANONICAL\nA\tA2\tMANE_SELECT\n"
                       "B\tB1\tGENCODE_CANONICAL\n", encoding="utf8", newline="\n")
    stats = {}
    for column, mask in enumerate(("p194", "p210"), 2):
        d = run(mask, "mane-canonical", vcf, "--transcripts", mapping, "--mask", mask)
        keep, audit = rows(d / "selected.tsv"), rows(d / "audit.tsv")
        assert len(keep) == 2*len(fixtures) and len(audit) == 4*len(fixtures)
        assert [r["Feature"] for r in keep] == ["A2","B1"]*len(fixtures)
        assert [r["category"] for r in keep] == [x[column] for x in fixtures for _ in range(2)]
        assert all(r["allele_number"] == "1" for r in keep)
        assert "UNRESOLVED" in (d / "WARNINGS.md").read_text()
        stats[mask] = dict(selected=len(keep), categories=dict(Counter(r["category"] for r in keep)),
                           selected_sha256=digest(d / "selected.tsv"))
    for policy, features in [("canonical", ["A1","B1","A1"]), ("mane", ["A2"]), ("brava", ["A2","B1","A1"])]:
        data = rows(run(policy, policy, vcf) / "selected.tsv")
        assert [r["Feature"] for r in data] == features*len(fixtures)
        stats[policy] = dict(selected=len(data))
    bad = work / "invalid.vcf"
    bad.write_text(text + text.splitlines()[-1].replace("|2|YES|","|3|YES|") + "\n", encoding="utf8")
    run("rollback", "canonical", bad, code=2)
    run("missing", "mane-canonical", vcf, "--transcripts", work / "absent.tsv", code=3)
    return stats


def main():
    if not __debug__:
        raise ValueError("Do not disable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "constants", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("Choose a new --out file")
    ranks = definitions(args.constants)
    jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="vep-selection-") as temp:
        folder = Path(temp)

        def run(name, mode, vcf, *options, code=0):
            dest = folder / name
            command = [args.java, "-jar", jar, "vep-tools", "--select", mode, "--input", vcf, "--out", dest, *options]
            result = subprocess.run(command, cwd=folder, timeout=120, capture_output=True, text=True)
            assert result.returncode == code, (name, result.returncode, result.stderr[-360:])
            assert json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == code
            for output in ("selected.tsv", "audit.tsv"):
                assert (dest / output).exists() == (code == 0)
            if code:
                assert ("SKIP3" if code == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text()
            return dest

        report = dict(jar_sha256=digest(jar), verifier_sha256=digest(Path(__file__)), constants=CONSTANTS,
                      distinct_terms=len(ranks), archive_sha256=digest(ARCHIVE),
                      rank_checks=compare_ranks(folder, ranks, run),
                      original_vep=original_controls(folder, ranks, run),
                      synthetic_masks=compare_masks(folder, run), failure_exit_checks=[2,3])
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    print("Verified all ordered rank pairs, four VEP controls, transcript choices, masks and failure handling.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Missing {exc.filename}. Supply Python 3.10+, Java, JAR, controls and Constants files.",
              file=sys.stderr)
        sys.exit(3)
    except (AssertionError, ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc!r}. Verify sources, selection policy and fixtures before retry.", file=sys.stderr)
        sys.exit(2)
