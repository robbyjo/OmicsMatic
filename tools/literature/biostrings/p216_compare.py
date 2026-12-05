"""Compare a packaged exon-gc run with the frozen P216 design and original Biostrings."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import struct
from tempfile import TemporaryDirectory

FIELDS = "chrom start end length width A T G C GC ATGC gc_fraction gc_rounded".split()


def identical(a, b, field):
    if field in ("gc_fraction", "gc_rounded"):
        x, y = float(a), float(b)
        return x == y or (math.isnan(x) and math.isnan(y))
    return a == b


def ulps(a, b):
    # GC fractions are nonnegative. Adjacent finite values differ by one in this encoding.
    return abs(struct.unpack("<Q", struct.pack("<d", a))[0] - struct.unpack("<Q", struct.pack("<d", b))[0])


def compare(work, native, jar_hash, r_parsed):
    direct = json.loads((work/"direct-check.json").read_text())
    cases = {}
    with ((work/"panels.tsv").open() as f, (work/"original.tsv").open() as x, native.open() as y,
          (work/"original-doubles.bin").open("rb") as binary, r_parsed.open("rb") as reparsed):
        original = csv.DictReader(x, delimiter="\t")
        packaged = csv.DictReader(y, delimiter="\t")
        if original.fieldnames != FIELDS or packaged.fieldnames != FIELDS:
            raise ValueError("Invalid result schema")
        for panel in csv.DictReader(f, delimiter="\t"):
            rows = int(panel["rows"])
            differences = dict.fromkeys(FIELDS, 0)
            zero = 0
            columns = ("gc_fraction", "gc_rounded")
            binary_disagreements = dict.fromkeys(columns, 0)
            parser_check = {k: dict(different_elements=0, maximum_ulp_difference=0, maximum_absolute_difference=0.0) for k in columns}
            for _ in range(rows):
                a, b = next(original), next(packaged)
                zero += int(a["ATGC"]) == 0
                expected = struct.unpack("<dd", binary.read(16))
                via_r = struct.unpack("<dd", reparsed.read(16))
                for k, src, parsed in zip(columns, expected, via_r):
                    if math.isnan(src):
                        binary_disagreements[k] += not math.isnan(float(b[k]))
                        parser_check[k]["different_elements"] += not math.isnan(parsed)
                        continue
                    binary_disagreements[k] += struct.pack("<d", float(b[k])) != struct.pack("<d", src)
                    if parsed != src:
                        delta = parser_check[k]
                        delta["different_elements"] += 1
                        delta["maximum_ulp_difference"] = max(delta["maximum_ulp_difference"], ulps(parsed, src))
                        delta["maximum_absolute_difference"] = max(delta["maximum_absolute_difference"], abs(parsed-src))
                for name in FIELDS:
                    differences[name] += not identical(a[name], b[name], name)
            cases[panel["panel"]] = dict(rows=rows, ordered_field_disagreements=differences,
                                        original_R_binary64_disagreements=binary_disagreements,
                                        R_read_delim_diagnostics=parser_check, undefined_fractions_compared=zero)
        if next(original, None) is not None or next(packaged, None) is not None or binary.read(1) or reparsed.read(1):
            raise ValueError("Output has extra rows")
    passed = all(sum(x["ordered_field_disagreements"].values()) == sum(x["original_R_binary64_disagreements"].values()) == 0 for x in cases.values())
    authors = direct["published_reference_design"]
    original_matches = all(n == 0 for key, n in authors.items() if key.endswith("disagreements"))
    return dict(jar_sha256=jar_hash, release_commit="9244f6760b0a3200ad45389a65798217a05a49dc",
                operation="biostrings exon-gc", original=direct, comparisons=cases,
                fields=FIELDS, total_rows=sum(x["rows"] for x in cases.values()),
                all_native_fields_match_original=passed,
                all_recomputed_deposited_values_match=original_matches,
                scope="Human reference exon designs only; no study participant or copy-number results.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True, help="Directory populated by p216_original.R")
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--out", type=Path, required=True, help="New public technical JSON")
    a = p.parse_args()
    with a.jar.open("rb") as r:
        jar_hash = hashlib.file_digest(r, "sha256").hexdigest()
    if jar_hash != a.jar_sha256:
        p.error("Executable SHA-256 does not match")
    native = a.work/("native-" + jar_hash + ".tsv")
    if native.exists() or a.out.exists():
        p.error("Provide a new output path and work directory or move your previous comparison aside")
    ref = a.inputs/"Homo_sapiens_assembly38.fasta"
    subprocess.run(["java", "-jar", a.jar, "biostrings", "exon-gc", "--fasta", ref,
                    "--index", str(ref) + ".fai", "--ranges", a.work/"ranges.tsv", "--out", native], check=True)
    # Check the native text with R's ordinary read.delim separately from correctly rounded parsing.
    with TemporaryDirectory(dir=a.work) as tmp:
        parsed = Path(tmp)/"read-delim.bin"
        diagnostic = ('a<-commandArgs(TRUE); d<-read.delim(a[1]); '
                      'writeBin(as.double(rbind(d$gc_fraction, d$gc_rounded)), a[2], size=8, endian="little")')
        subprocess.run(["Rscript", "--vanilla", "-e", diagnostic, native, parsed], check=True)
        report = compare(a.work, native, jar_hash, parsed)
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    if not report["all_native_fields_match_original"] or not report["all_recomputed_deposited_values_match"]:
        raise SystemExit("The report records a comparison discrepancy")
