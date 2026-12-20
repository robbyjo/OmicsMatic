# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent arithmetic checks of R047 supplementary paragraph 2244.

Synthetic X SNPs and one sample. The oracle uses rational numbers and known
fixture outcomes, without running GATK or claiming study-code equivalence.
"""
import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


SAMPLE = "QC_SYNTH"
COLUMNS = ("sample panel_sites eligible called heterozygous absent filtered missing haploid "
           "mismatched expected ratio call_rate classification reason").split()
PANEL_HEADER = "CHROM\tPOS\tREF\tALT\tAF_NFE\n"
VCF_HEADER = """##fileformat=VCFv4.2
##contig=<ID=chrX,length=156040895>
##FILTER=<ID=LowQual,Description="Synthetic exclusion">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	""" + SAMPLE + "\n"
# Genotypes, site/sample filters, and known disposition at eligible positions.
# Construct conflicts explicitly to check which exclusion gets counted.
CALLS = {
    "het": ("0/1", "PASS", "PASS", "het"),
    "reverse": ("1/0", ".", ".", "het"),
    "phased": ("1|0", "PASS", ".", "het"),
    "plain": ("0|1", "PASS", None, "het"),
    "reference": ("0/0", "PASS", "PASS", "hom"),
    "invariant": ("0/0", "PASS", "PASS", "hom"),
    "alternate": ("1|1", "PASS", "PASS", "hom"),
    "missing": ("./.", "PASS", "PASS", "missing"),
    "dot": (".", "PASS", ".", "missing"),
    "partial": ("./1", "PASS", "PASS", "missing"),
    "partial_phased": ("0|.", "PASS", "PASS", "missing"),
    "haploid": ("1", "PASS", "PASS", "haploid"),
    "site_fail": ("0/1", "LowQual", "PASS", "filtered"),
    "sample_fail": ("0/1", "PASS", "LowQual", "filtered"),
    "both_fail": ("./.", "LowQual", "LowQual", "filtered"),
    "different_ref": ("0/1", "PASS", "PASS", "mismatched"),
    "different_alt": ("0/1", "LowQual", "PASS", "mismatched"),
    "spanning_del": ("0/1", "PASS", "PASS", "mismatched"),
    "absent": (None, None, None, "absent"),
}
EXCLUSIONS = ["absent", "site_fail", "sample_fail", "both_fail", "missing", "partial",
              "partial_phased", "dot", "haploid", "different_ref", "different_alt", "spanning_del"]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def writer(path):
    if path.suffix == ".gz":
        return io.TextIOWrapper(gzip.GzipFile(filename=path, mode="xb", mtime=0), encoding="ascii", newline="\n")
    return path.open("x", encoding="ascii", newline="\n")


def large():
    freqs = ["0.2", "0.2001", "0.24", "0.301", "0.419", "0.5", "0.51", "0.654", "0.79", "0.7999", "0.8"]
    kinds = ["reference", "invariant", "alternate", "het", "reverse", "plain", "phased"] * 30 + EXCLUSIONS
    state = 2244
    for _ in range(100_000):
        state = (1664525 * state + 1013904223) % (1 << 32)
        yield freqs[state % len(freqs)], kinds[(state >> 8) % len(kinds)]


def cases():
    # Each of 20 sites contributes exactly 1/2, hence ratios of h/10.
    for h in (0, 2, 3, 4, 6, 7, 8, 20):
        yield f"het_{h}", [("0.5", "het")] * h + [("0.5", "reference")] * (20 - h), {}
    cuts = [("0.2", "het"), ("0.8", "het"), ("0.19", "reference"), ("0.81", "alternate")]
    yield "no_eligible", cuts, {}
    yield "empty", [], {}
    yield "absent", [("0.5", "absent")] * 3, {"min-call-rate": "0"}
    yield "just_inside", cuts + [("0.20000000000000001", "phased"), ("0.79999999999999999", "invariant")], {}
    incomplete = [("0.4", kind) for kind in ["reverse", "plain", "alternate", "invariant", "missing"]]
    yield "strict_default", incomplete, {}
    yield "admitted_at_limit", incomplete, {"min-sites": "4", "min-call-rate": "0.8"}
    yield "short_one_site", incomplete, {"min-sites": "5", "min-call-rate": "0"}
    yield "below_call_rate", incomplete, {"min-call-rate": "0.80000000000000001"}
    excluded = [("0.37", kind) for kind in EXCLUSIONS]
    yield "none_usable", excluded, {"min-call-rate": "0"}
    yield "all_categories", excluded + incomplete + cuts + [("0.7", "phased")], {"min-call-rate": "0"}
    yield "large_gzip", large(), {"min-call-rate": "0"}


def create(panel, vcf, sites, opts):
    # Panel and VCF deliberately spell X differently. Aggregate frequency
    # multiplicities, then compute a single exact expectation per distinct AF.
    counts = Counter()
    usable = Counter()
    eligible_af = {}
    with writer(panel) as p, writer(vcf) as v:
        p.write(PANEL_HEADER)
        v.write(VCF_HEADER)
        for i, (af, kind) in enumerate(sites):
            pos = 10_000_001 + i * 7
            ref, alt, other = ("ACG", "CGT", "GTA", "TAC")[i % 4]
            p.write(f"X\t{pos}\t{ref}\t{alt}\t{af}\n")
            gt, filt, ft, category = CALLS[kind]
            if kind != "absent":
                if kind == "different_ref":
                    ref = other
                if kind in ("different_alt", "invariant", "spanning_del"):
                    alt = {"different_alt": other, "invariant": ".", "spanning_del": "*"}[kind]
                fmt, call = ("GT", gt) if ft is None else ("GT:FT", gt + ":" + ft)
                v.write(f"chrX\t{pos}\t.\t{ref}\t{alt}\t60\t{filt}\t.\t{fmt}\t{call}\n")
            counts["panel_sites"] += 1
            if af not in eligible_af:
                eligible_af[af] = Fraction(1, 5) < Fraction(af) < Fraction(4, 5)
            if eligible_af[af]:
                counts["eligible"] += 1
                counts[category] += 1
                if category in {"het", "hom"}:
                    usable[af] += 1
    counts["heterozygous"] = counts["het"]
    counts["called"] = counts["het"] + counts["hom"]
    eligible, called = counts["eligible"], counts["called"]
    assert eligible == called + sum(counts[key] for key in COLUMNS[5:10])
    expected = sum((2 * n * Fraction(af) * (1 - Fraction(af)) for af, n in usable.items()), Fraction(0))
    ratio = counts["het"] / expected if expected else None
    rate = Fraction(called, eligible) if eligible else None
    if not called or called < int(opts.get("min-sites", 1)) or rate < Fraction(opts.get("min-call-rate", 1)):
        label = "NO_RESULT"
    elif ratio < Fraction(3, 10):
        label = "MALE"
    elif ratio > Fraction(7, 10):
        label = "FEMALE"
    else:
        label = "UNDETERMINED"
    return counts, expected, ratio, rate, label


def invalid(panel, vcf, name):
    line = "X\t10000001\tA\tC\t0.5\n"
    alt = {"raw_gvcf": "<NON_REF>", "raw_mixed": "C,<NON_REF>", "raw_star": "<*>"}.get(name, "C")
    record = f"chrX\t10000001\t.\tA\t{alt}\t60\tPASS\t.\tGT\t0/0\n"
    if name != "missing_panel":
        panel.write_text(PANEL_HEADER + line * (2 if name == "duplicate_panel" else 1), encoding="ascii", newline="\n")
    if name != "missing_vcf":
        vcf.write_text(VCF_HEADER + record * (2 if name == "duplicate_vcf" else 1), encoding="ascii", newline="\n")
    return 3 if name.startswith("missing_") else 2


def check_summary(path, oracle):
    counts, expected, ratio, rate, label = oracle
    lines = path.read_text(encoding="utf8").splitlines()
    assert len(lines) == 2 and lines[0].split("\t") == COLUMNS, (path, lines[:2])
    row = dict(zip(COLUMNS, lines[1].split("\t"), strict=True))
    assert row["sample"] == SAMPLE and row["classification"] == label, (path, label, row)
    assert row["reason"].strip() and (row["reason"] == "OK") == (label != "NO_RESULT"), row
    for key in COLUMNS[1:10]:
        assert row[key] == str(counts[key]), (path, key, row[key], counts[key])
    assert Fraction(Decimal(row["expected"])) == expected, (path, row["expected"], expected)
    for key, value in (("ratio", ratio), ("call_rate", rate)):
        if value is None:
            assert row[key] == "NA", (path, row)
        else:
            observed = Fraction(Decimal(row[key]))
            assert abs(observed - value) < Fraction(1, 10**22), (path, key, observed, value)
    return {key: row[key] for key in COLUMNS[1:-1]}


def verify(root, command, name, sites=None, opts=None):
    case = root / name
    case.mkdir()
    compressed = name == "large_gzip"
    panel = case / ("panel.tsv.gz" if compressed else "panel.tsv")
    vcf = case / ("calls.vcf.gz" if compressed else "calls.vcf")
    output = case / "result"
    if sites is None:
        code = invalid(panel, vcf, name)
        status = "failed" if code == 2 else "skipped"
        marker = "FAIL2" if code == 2 else "SKIP3"
    else:
        oracle = create(panel, vcf, sites, opts)
        label = oracle[-1]
        code = 0
        status = "no_result" if label == "NO_RESULT" else "completed"
        marker = label if label in {"NO_RESULT", "UNDETERMINED"} else None
    inputs = {f.name: sha(f) for f in (panel, vcf) if f.exists()}
    flags = [token for key, value in (opts or {}).items() for token in ("--" + key, value)]
    p = subprocess.run([*command, "--panel", panel, "--input", vcf, "--out", output,
                        "--no-config", "--no-log", *flags], cwd=case, capture_output=True, timeout=180)
    assert p.returncode == code, (name, code, p.returncode, p.stderr[-1000:])
    assert inputs == {f.name: sha(f) for f in (panel, vcf) if f.exists()}, name
    status_json = json.loads((output / "analysis-status.json").read_bytes())
    assert status_json["status"] == status and status_json["exit_code"] == code, (name, status_json)
    warnings = (output / "WARNINGS.md").read_text(encoding="utf8")
    assert warnings.strip() and (marker is None or marker in warnings), (name, marker, warnings)
    result = dict(status=status, exit_code=code, options=opts or {}, inputs_sha256=inputs)
    summary = output / "summary.tsv"
    if code:
        assert not summary.exists(), name
    else:
        result["summary"] = check_summary(summary, oracle)
        result["summary_sha256"] = sha(summary)
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output JSON.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply a Java executable.")
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True), verifier=Path(__file__))
    hashes = {k + "_sha256": sha(path) for k, path in paths.items()}
    command = [paths["java"], "-jar", paths["jar"], "gvcf-sexcheck"]
    results = {}
    with tempfile.TemporaryDirectory(prefix="gvcf-sexcheck-") as tmp:
        root = Path(tmp)
        for name, sites, opts in cases():
            results[name] = verify(root, command, name, sites, opts)
        for name in ("duplicate_panel", "duplicate_vcf", "raw_gvcf", "raw_mixed", "raw_star",
                     "missing_panel", "missing_vcf"):
            results[name] = verify(root, command, name)
    assert hashes == {k + "_sha256": sha(path) for k, path in paths.items()}, "Verification input changed"
    report = dict(status="verified", method="Independent synthetic rational checks of R047 paragraph 2244",
                  cases=results, **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as out:
        json.dump(report, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
