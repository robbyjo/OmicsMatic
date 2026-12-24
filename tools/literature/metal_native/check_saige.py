#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare independent SAIGE input conversion and Java pooling with original METAL."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile

ROOT = "https://raw.githubusercontent.com/saigegit/SAIGE/b77885915195951308f96128ec858dbb975645cf/extdata/output/"
FILES = {
    "genotype_100markers_marker_bgen_Firth.txt": "b79dd4738a689efb384679fc907a915b4a03fd1717000e1cd249955f0f01de22",
    "genotype_100markers_marker_bgen.txt": "33e52fa937859243e47a197ba3782260fcc032492673e8782733763d292f2a6f",
}

HEADER = "CHR POS MarkerID Allele1 Allele2 AF_Allele2 BETA SE p.value N_case N_ctrl".split()
EXAMPLES = [
    ["1 11 shared C A 0.2 0.2 0.1 0.0455 20 80", "1 12 edge C A 0.005 0.1 0.1 0.317 20 80",
     "1 13 high C A 0.996 0.1 0.1 0.317 20 80", "1 14 low C A 0.004 0.2 0.2 0.317 20 80"],
    ["1 11 shared A C 0.6 -0.3 0.2 0.1336 30 270", "1 12 edge C A 0.006 0.1 0.1 0.317 30 270",
     "1 13 high C A 0.98 -0.2 0.1 0.0455 30 270"],
]
CONTROL = """SEPARATOR TAB
SCHEME STDERR
TRACKPOSITIONS ON
AVERAGEFREQ ON
MINMAXFREQ ON
MARKER MarkerID
WEIGHT N
ALLELE Allele2 Allele1
EFFECT BETA
STDERR SE
PVALUE p.value
FREQ AF_Allele2
CHROMOSOMELABEL CHR
POSITIONLABEL POS
ADDFILTER AF_Allele2 > 0.005
PROCESS a.tsv
PROCESS b.tsv
OUTFILE answer .tbl
ANALYZE HETEROGENEITY
QUIT
"""


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def cases(directory):
    values = []
    for filename, expected in FILES.items():
        data = (directory / filename).read_bytes()
        require(hashlib.sha256(data).hexdigest() == expected, filename + " checksum")
        rows = list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))
        require(len(rows) == 32, "Incomplete SAIGE example")
        values.append(rows)
    for a, b in zip(*values):
        require((a["MarkerID"], a["Allele1"], a["Allele2"]) ==
                (b["MarkerID"], b["Allele2"], b["Allele1"]), "Expected reversed coding")
    # Same samples twice. This deliberately stresses allele swaps and is not an association analysis.
    yield "coding", (98, 98), values
    yield "threshold", (20, 30), [[dict(zip(HEADER, s.split())) for s in rows] for rows in EXAMPLES]


def sources(counts, cohorts):
    files = {"control.txt": CONTROL,
             "studies.tsv": "ancestry\tcases\tfile\nA\t%d\ta.tsv\nB\t%d\tb.tsv\n" % counts}
    for name, cohort in zip(("a.tsv", "b.tsv"), cohorts):
        output = io.StringIO()
        writer = csv.DictWriter(output, fieldnames=list(cohort[0]) + ["N"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in cohort:
            writer.writerow(dict(row, N=int(row["N_case"]) + int(row["N_ctrl"])))
        files[name] = output.getvalue()
    return files


def index(stream, field):
    result = {}
    for row in csv.DictReader(stream, delimiter="\t"):
        require(row[field] and row[field] not in result, "Invalid or repeated " + field)
        result[row[field]] = row
    require(result, "No results")
    return result


def compare(directory, cohorts, table):
    with (directory / "primary.tsv").open(encoding="utf-8") as stream:
        results = index(stream, "MarkerName")
    with (directory / "positions.tsv").open(encoding="utf-8") as stream:
        loci = index(stream, "MarkerID")
    expected = index(io.StringIO(table), "MarkerName")
    require(results.keys() == expected.keys() == loci.keys(), "Marker sets differ")
    counts = {}
    for i, original in enumerate(cohorts, 1):
        retained = {r["MarkerID"]: r for r in original if float(r["AF_Allele2"]) > 0.005}
        with (directory / f"study-{i}.tsv").open(encoding="utf-8") as stream:
            inputs = index(stream, "MARKER")
        require(inputs.keys() == retained.keys(), "Study filter mismatch")
        for key, src in retained.items():
            n = int(src["N_case"]) + int(src["N_ctrl"])
            counts[key] = counts.get(key, 0) + n
            require(inputs[key] == dict(MARKER=key, ALLELE1=src["Allele2"], ALLELE2=src["Allele1"],
                                        EFFECT=src["BETA"], PVALUE="-", N=str(n), STDERR=src["SE"],
                                        FREQ=src["AF_Allele2"], STRAND="+"), key + " coding mismatch")
    errors = {}
    for key, ref in expected.items():
        row = results[key]
        require(counts[key] == float(row["DeclaredN"]), key + " count")
        require((loci[key]["CHR"], loci[key]["POS"]) == (ref["Chromosome"], ref["Position"]), key + " locus")
        for name in ("Allele1", "Allele2", "Direction", "HetDf"):
            require(row[name] == ref[name], f"{key} {name}")
        for name in ("Effect", "StdErr", "Freq1", "FreqSE", "MinFreq", "MaxFreq",
                     "HetISq", "HetChiSq", "P-value", "HetPVal"):
            target = float(ref[name])
            if name in ("P-value", "HetPVal"):
                field = "log10P" if name == "P-value" else "metalLog10HetP"
                observed = 10 ** float(row[field])
                # METAL's %g output uses four significant figures and drops trailing zeros.
                tolerance = .5 * 10 ** (math.floor(math.log10(target)) - 3)
            else:
                observed = float(row[name])
                tolerance = {"HetISq": .05, "HetChiSq": .0005}.get(name, .00005)
            error = abs(observed - target)
            require(error <= tolerance + 1e-12, f"{key} {name} {observed} vs METAL {target}")
            errors[name] = max(errors.get(name, 0), error)
    return dict(markers=len(results), input_rows=sum(map(len, cohorts)),
                retained_rows=sum(1 for c in cohorts for r in c if float(r["AF_Allele2"]) > .005),
                maximum_difference_from_printed_METAL=errors,
                original_table_sha256=hashlib.sha256(table.encode()).hexdigest())


def execute(java, jar, directory, original):
    report = {}
    for label, counts, cohorts in cases(directory):
        with tempfile.TemporaryDirectory(prefix="saige-metal-") as tmp:
            root = Path(tmp)
            for name, text in sources(counts, cohorts).items():
                (root / name).write_bytes(text.encode())
            table = original(root, label)
            subprocess.run([java, "-jar", jar, "metal-native", "--saige", "p191",
                            "--studies", "studies.tsv", "--out", "fit", "--no-config", "--no-log"],
                           cwd=root, check=True)
            report[label] = compare(root / "fit", cohorts, table)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "metal", "examples", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists() and args.out.parent.is_dir(), "Choose a new report file")
    metal = args.metal.resolve(strict=True)

    def upstream(root, label):
        result = subprocess.run([metal, "control.txt"], cwd=root, check=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        require("## ERROR" not in result.stdout, f"{label} METAL error")
        return (root / "answer1.tbl").read_text(encoding="utf-8")

    report = execute(args.java.resolve(strict=True), args.jar.resolve(strict=True), args.examples, upstream)
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
