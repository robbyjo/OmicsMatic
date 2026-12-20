# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay two public SEQC2 HCC1395 VCFs and verify every table of the paired caller audit.

Python 3.11+, standard library only. No original P042 subjects or cloud access are used.
Only the unmatched Mutect2 dictionary persists while the larger Strelka2 table streams.
"""
import argparse
from collections import Counter
from contextlib import contextmanager
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


PAIR = "WGS_EA_1"
MUTECT = "Mutect2"
STRELKA = "Strelka2"
SOURCES = {
    MUTECT: ("WGS_EA_1.bwa.muTect2.vcf.gz", "08e21e46da02763afea4852336f32eb8d6379215063f2b41d4adc21048185761"),
    STRELKA: ("WGS_EA_1.bwa.strelka.vcf.gz", "c379a7be4165e6a7a7718a672e2d8a583838c6a5de64322cbfbe3a8c165ba410"),
}
COLUMNS = {
    "decisions.tsv": ("pair chrom pos ref alt caller filter tumor_alt normal_alt mq tumor_vaf panel_af "
                      "tumor_alt_check normal_alt_check mq_check tumor_vaf_check panel_af_check decision"),
    "comparison.tsv": ("pair chrom pos ref alt presence mutect2_filter strelka2_filter "
                       "mutect2_decision strelka2_decision"),
    "summary.tsv": "caller rows filter_pass pass fail unassessable",
    "concordance.tsv": "mutect2_decision strelka2_decision alleles",
}
PASS, FAIL, UNKNOWN = "PASS", "FAIL", "UNASSESSABLE"
VAF_LIMIT = Decimal("0.05")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@contextmanager
def table(folder, name):
    with (folder / name).open(encoding="utf-8", newline=None) as stream:
        require(stream.readline().removesuffix("\n") == COLUMNS[name].replace(" ", "\t"),
                "Wrong header in " + name)
        yield stream
        require(stream.readline() == "", "Unexpected extra rows in " + name)


def item(fields, mapping, name, offset):
    """Read a single FORMAT subvalue. Missing or trailing omitted fields stay missing."""
    col = mapping.get(name)
    if col is None or col >= len(fields) or fields[col] in ("", "."):
        return "-"
    values = fields[col].split(",")
    require(offset < len(values), "Short FORMAT vector for " + name)
    return "-" if values[offset] in ("", ".") else values[offset]


def records(path, caller, headers):
    tumor = normal = None
    previous_format = None
    previous_locus, alleles = None, set()
    mutect = caller == MUTECT
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM":
                headers[caller] += 1
                require(len(fields) == 11 and set(fields[9:]) == {"TUMOR", "NORMAL"},
                        "Unexpected VCF sample columns")
                tumor, normal = fields.index("TUMOR"), fields.index("NORMAL")
                previous_format = None
                continue
            require(tumor is not None and len(fields) == 11 and "," not in fields[4],
                    "Expected a biallelic VCF record and both named samples")
            if fields[8] != previous_format:
                previous_format = fields[8]
                indices = {k: i for i, k in enumerate(previous_format.split(":"))}
            ref, alt = fields[3], fields[4]
            t, n = fields[tumor].split(":"), fields[normal].split(":")
            if mutect:
                key, offset = "AD", 1
                af = item(t, indices, "AF", 0)
            else:
                # This pinned file contains coordinate-sorted SNVs followed by sorted indels.
                # A single locus suffices to detect a repeated key within either block.
                snv = len(ref) == len(alt) == 1
                locus = (fields[0], fields[1], snv)
                if locus != previous_locus:
                    previous_locus = locus
                    alleles.clear()
                require((ref, alt) not in alleles, "Repeated Strelka2 allele key")
                alleles.add((ref, alt))
                key = alt + "U" if snv else "TIR"
                offset, af = 0, "-"
            yield ((fields[0], fields[1], ref, alt), fields[6],
                   item(t, indices, key, offset), item(n, indices, key, offset), af)


def call_decision(stream, number, caller, locus, original_filter, tumor, normal, af):
    # These files do not establish which MQ metric or panel frequency the study required.
    # Do not infer either value or turn a Strelka depth into an allele fraction.
    t = UNKNOWN if tumor == "-" else PASS if int(tumor) >= 2 else FAIL
    n = UNKNOWN if normal == "-" else PASS if int(normal) <= 1 else FAIL
    v = UNKNOWN if af == "-" else PASS if Decimal(af) <= VAF_LIMIT else FAIL
    checks = (t, n, UNKNOWN, v, UNKNOWN)
    decision = FAIL if FAIL in checks else UNKNOWN if UNKNOWN in checks else PASS
    row = stream.readline().removesuffix("\n").split("\t")
    expected = [PAIR, *locus, caller, original_filter, tumor, normal, "-", af, "-", *checks, decision]
    # Permit only formatting differences in the decimal AF, never a binary rounding tolerance.
    if row != expected:
        if len(row) == len(expected) and af != "-" and row[10] != "-" and Decimal(row[10]) == Decimal(af):
            row[10] = af
        require(row == expected, f"decisions.tsv mismatch at data row {number}")
    return decision


def compare(folder, inputs):
    headers = Counter()
    counts = {}
    pending = {}
    matrix = Counter()
    concordance = dict(BOTH=0, MUTECT2_ONLY=0, STRELKA2_ONLY=0, both_filter_pass=0)
    total = 0

    def check_union(locus, source, mf, sf, md, sd):
        concordance[source] += 1
        if mf == sf == PASS:
            concordance["both_filter_pass"] += 1
        matrix[md, sd] += 1
        expected = "\t".join((PAIR, *locus, source, mf, sf, md, sd))
        if union.readline().removesuffix("\n") != expected:
            raise ValueError(f"comparison.tsv mismatch at data row {sum(matrix.values())}")

    with table(folder, "decisions.tsv") as decisions, table(folder, "comparison.tsv") as union:
        for caller in (MUTECT, STRELKA):
            stats = counts[caller] = dict.fromkeys(["rows", "filter_pass", "pass", "fail", "unassessable"], 0)
            for locus, flag, t, n, af in records(inputs[caller], caller, headers):
                total += 1
                outcome = call_decision(decisions, total, caller, locus, flag, t, n, af)
                stats["rows"] += 1
                stats["filter_pass"] += flag == PASS
                stats[outcome.lower()] += 1
                if caller == MUTECT:
                    require(locus not in pending, "Repeated Mutect2 allele key")
                    pending[locus] = (flag, outcome)
                else:
                    found = pending.pop(locus, None)
                    if found is None:
                        check_union(locus, "STRELKA2_ONLY", "-", flag, "-", outcome)
                    else:
                        check_union(locus, "BOTH", found[0], flag, found[1], outcome)
        for locus, (flag, outcome) in pending.items():
            check_union(locus, "MUTECT2_ONLY", flag, "-", outcome, "-")
        pending.clear()

    with table(folder, "summary.tsv") as summary:
        for caller, stats in counts.items():
            require(summary.readline().removesuffix("\n") == "\t".join([caller, *map(str, stats.values())]),
                    "summary.tsv mismatch for " + caller)
    with table(folder, "concordance.tsv") as cells:
        unseen = dict(matrix)
        for line in cells:
            md, sd, amount = line.removesuffix("\n").split("\t")
            expected = unseen.pop((md, sd), None)
            require(expected is not None and str(expected) == amount,
                    "Unexpected, repeated or unequal concordance cell")
        require(not unseen, "Missing concordance cells")
    unique = sum(matrix.values())
    require(unique + concordance["BOTH"] == total, "Inconsistent union size")
    by_decision = {}
    for (md, sd), amount in matrix.items():
        by_decision.setdefault(md, {})[sd] = amount
    return dict(per_caller=counts, concordance=concordance, matrix=by_decision, total_decisions=total,
                unique_allele_keys=unique, vcf_headers=dict(headers),
                output_sha256={name: sha(folder / name) for name in COLUMNS})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for arg in ("jar", "tables", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Choose a new JSON report path.\n")
    java = shutil.which(args.java)
    inputs = {k: (args.tables / name).resolve() for k, (name, _) in SOURCES.items()}
    jar = args.jar.resolve()
    if not java or not jar.is_file() or not all(p.is_file() for p in inputs.values()):
        parser.exit(3, "SKIP3. Supply Java, the packaged JAR and both original compressed VCFs.\n")
    script = Path(__file__).resolve()
    pin = {name: digest for name, digest in SOURCES.values()}

    def fingerprint():
        return {"jar_sha256": sha(jar), "verifier_sha256": sha(script),
                "source_files": {p.name: sha(p) for p in inputs.values()}}

    try:
        hashes = fingerprint()
        require(hashes["source_files"] == pin, "Check both original compressed VCF hashes")
        with TemporaryDirectory(prefix="caller-comparison-") as work:
            folder = Path(work) / "verified"
            result = subprocess.run(
                [Path(java).resolve(), "-Xmx3g", "-jar", jar, "p042-somatic-qc", "compare",
                 "--pair", PAIR, "--assembly", "GRCh38", "--mutect2", inputs[MUTECT],
                 "--strelka", inputs[STRELKA], "--out", folder, "--no-config", "--no-log"],
                cwd=work, capture_output=True, timeout=3600)
            require(result.returncode == 0, f"Packaged command exit {result.returncode}")
            report = compare(folder, inputs)
        require(hashes == fingerprint(), "Inputs changed during verification")
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(dict(status="PASS", **hashes, **report), stream, indent=2, sort_keys=True)
            stream.write("\n")
    except (OSError, subprocess.SubprocessError):
        parser.exit(2, "FAIL2. Check Java, disk space, access to inputs and output permissions.\n")
    except ValueError as exc:
        parser.exit(2, f"FAIL2. {exc}\n")


if __name__ == "__main__":
    main()
