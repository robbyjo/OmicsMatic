# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a private copy of the numeric example, then independently check EPICC outcomes."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile

from p137_outcomes import outcomes


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def records(text):
    return list(csv.DictReader(io.StringIO(text), delimiter="\t", quoting=csv.QUOTE_NONE))


ALLELES = ("hla_a_01_01_01_01", "hla_a_24_02_01_01")
REGION = "example_tumor_sorted"
NORMAL = "example_BS_GL_sorted"
EXPECTED = ("example.10.DNA.IntegerCPN_CI.xls", "example.10.DNA.HLAlossPrediction_CI.xls")


def project(load, folder):
    """Keep only numeric counts and positions. Prediction columns are withheld."""
    unique_counts = {}
    coords = []
    with (folder / "depths.tsv").open("x", encoding="ascii", newline="") as out:
        out.write("allele\tposition\ttumor\tnormal\n")
        for side, allele in enumerate(ALLELES, 1):
            base = REGION + "." + allele
            coords.append([int(v.split("\t")[2]) for v in load(base + ".bed").splitlines()])
            counts = {}
            for kind, sample in (("normal", NORMAL), ("tumor", REGION)):
                depths = {}
                for row in load(f"{sample}.{allele}.{kind}.mpileup").splitlines():
                    name, pos, _, n = row.split("\t", 4)[:4]
                    require(name == allele and int(pos) not in depths, "Invalid depth record")
                    depths[int(pos)] = int(n)
                counts[kind] = depths
                file = base + "." + kind + ".mismatch.unique.reads.bed"
                unique_counts[side, kind] = Counter(int(r["V3"]) for r in records(load(file)))
            for pos, n in sorted(counts["normal"].items()):
                t = counts["tumor"].get(pos, 0)
                out.write(f"{side}\t{pos}\t{t}\t{n}\n")
    with (folder / "pairs.tsv").open("x", encoding="ascii", newline="") as out:
        out.write("site1\tsite2\tunique_tumor1\tunique_normal1\tunique_tumor2\tunique_normal2\n")
        for pair in zip(*coords, strict=True):
            v = [unique_counts[i, k][p] for i, p in enumerate(pair, 1) for k in ("tumor", "normal")]
            out.write("\t".join(map(str, [*pair, *v])) + "\n")
    flags = [int(load(f"flagstat/{k}.bam.proc.flagstat").split()[0]) for k in (NORMAL, REGION)]
    require(flags == [4005, 2401], "Unexpected depth totals")
    return ["--coverage", folder / "depths.tsv", "--pairs", folder / "pairs.tsv", "--min-depth", "10",
            "--normal-total", str(flags[0]), "--tumor-total", str(flags[1]), "--region", REGION,
            "--allele1", ALLELES[0], "--allele2", ALLELES[1], "--purity", "0.8", "--ploidy", "2"]


PINS = {
    "example.10.DNA.IntegerCPN_CI.xls":
        "4b3e2084852ab7d0eb9a2453c5fe4147b4322f40fc023e2bdc8ae6db12f0e0e2",
    "example.10.DNA.HLAlossPrediction_CI.xls":
        "5aec7f807341a253c3c61e7169768c7d3761b54c0a7a8bc5b9d60accfab01510",
    "flagstat/example_BS_GL_sorted.bam.proc.flagstat":
        "60298e6d38c25e152259b4ef75317a089598487aa36ff0b3094759fed03fd465",
    "flagstat/example_tumor_sorted.bam.proc.flagstat":
        "a97369a6b5c5083ca943354d6cd65eee80c8a7d5d0d6fd40e5587eedeb38dcf3",
    "example_BS_GL_sorted.hla_a_01_01_01_01.normal.mpileup":
        "84a6869cf83a268ac34f6c9be88b8b5f63631a89e8a605dee345ed4e1e602989",
    "example_tumor_sorted.hla_a_01_01_01_01.tumor.mpileup":
        "52fb9f568309586498279b28f9b71abbc6ff3257a614066ec07f17fb863e972e",
    "example_tumor_sorted.hla_a_01_01_01_01.bed":
        "2b17c7572340c8e7fcd177b68342b78505d5c3050138876d1b64012e94ff49da",
    "example_tumor_sorted.hla_a_01_01_01_01.normal.mismatch.unique.reads.bed":
        "0925d65caa0991f9e3540ef5d2f9570577533ed669a9d01bb40e18038859be65",
    "example_tumor_sorted.hla_a_01_01_01_01.tumor.mismatch.unique.reads.bed":
        "156184858d6d3339ccc119e769f47a29d8e0f7c5d214fd8158d4e27a31984d43",
    "example_BS_GL_sorted.hla_a_24_02_01_01.normal.mpileup":
        "a6982894c6cd2d8d6ab9c9b2c79dc92013968a1e4668dec5e1fa86daebd15d13",
    "example_tumor_sorted.hla_a_24_02_01_01.tumor.mpileup":
        "43f4e6ab5d36d4b6de01f6f5ce34d3a2ab0e6628470f8932ac759969d7c7043e",
    "example_tumor_sorted.hla_a_24_02_01_01.bed":
        "427d870531e678b33badce9617d8d723c4743b78dd3fe278f9f25064183522c0",
    "example_tumor_sorted.hla_a_24_02_01_01.normal.mismatch.unique.reads.bed":
        "f790305e3d38da8e9f7bfaf375a80e9a43b2f87cf8bea5bc5aabfbf851151dc1",
    "example_tumor_sorted.hla_a_24_02_01_01.tumor.mismatch.unique.reads.bed":
        "585bc38fb0848c70dc3b1294283a731187a3f8940c76fd4b854518a61027a634",
}

HERE = Path(__file__).resolve().parent


def example(folder):
    def load(name):
        data = (folder / name).read_bytes()
        require(digest(data) == PINS[name], "Check the upstream example bytes for " + name)
        return data.decode("ascii")
    return load


def run(args, out, code, *argv):
    command = [args.java, "-jar", args.jar, "hla-copy", *argv, "--out", out, "--no-config", "--no-log"]
    proc = subprocess.run(command, capture_output=True, timeout=180)
    require(proc.returncode == code, f"Unexpected exit {proc.returncode} for {out.name}")
    status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == code, "Wrong recorded exit")
    require((out / "WARNINGS.md").stat().st_size, "Missing warning")
    if code:
        require(not list(out.glob("*.tsv")), "Partial files on failure")


def evaluate(actual, expected, *, sensitivity=False):
    require(len(actual) == len(expected) > 0, "Unexpected number of rows")
    max_error = 0.0
    p_error = 0.0
    changed = checked = 0
    for row, ref in zip(actual, expected, strict=True):
        for key, value in ref.items():
            checked += 1
            if key in ("region", "HLA_A_type1", "HLA_A_type2", "LossAllele", "KeptAllele"):
                require(row[key] == value, key)
                continue
            a, b = float(row[key]), float(value)
            require(math.isfinite(a) and math.isfinite(b), key)
            copy = "copyNum_" in key or key.startswith(("nA", "nB"))
            if key.lower().startswith(("pval", "unpairedpval")):
                require(b > 0 and abs(a / b - 1) < 2e-11, key)
                p_error = max(p_error, abs(a / b - 1))
            elif copy and sensitivity:
                changed += abs(a - b) > 2e-11
            else:
                require(abs(a - b) < 2e-11, key)
                max_error = max(max_error, abs(a - b))
    return dict(rows=len(actual), fields=checked, changed_copy_fields=changed,
                max_abs_error_excluding_sensitivity_and_p=max_error, max_p_relative_error=p_error)


def table(path):
    return records(path.read_text(encoding="utf-8"))


def verify(args, temp):
    jar_hash = sha(args.jar)
    load = example(args.example)
    argv = project(load, temp)
    expected_sites = records(load(EXPECTED[0]))
    expected_pred = records(load(EXPECTED[1]))
    require(len(expected_sites) == 92 and len(expected_pred) == 1, "Unexpected example")
    subprocess.run([args.rscript, "--vanilla", HERE / "profile.R", args.example / EXPECTED[0], temp],
                   timeout=90, check=True)
    fits = {}
    for ploidy in ("1.8", "2"):
        dest = temp / ("fit" + ploidy)
        run(args, dest, 0, "estimate", *argv[:-1], ploidy)
        sites = table(dest / "sites.tsv")
        prediction = table(dest / "prediction.tsv")
        require(list(sites[0]) == list(expected_sites[0]), "Site schema")
        require(list(prediction[0]) == [*expected_pred[0], "sequenza_minor"], "Profile schema")
        check = table(dest / "review.tsv")[0]
        require(check["lohhla_candidate"] == "yes" and check["comparison"] == "INCOMPLETE",
                "Missing Sequenza input must remain unresolved")
        case = dict(archived_sites=evaluate(sites, expected_sites, sensitivity=ploidy == "2"),
                    archived_summary=evaluate(prediction, expected_pred, sensitivity=ploidy == "2"),
                    independent_sites=evaluate(sites, table(temp / ("sites" + ploidy))),
                    independent_summary=evaluate(prediction, table(temp / ("pred" + ploidy))),
                    outputs={p.name: sha(p) for p in dest.glob("*.tsv")})
        require(case["archived_summary"]["changed_copy_fields"] == (24 if ploidy == "2" else 0),
                "Review changes to supplied vs historical ploidy")
        if ploidy == "2":
            require(case["archived_sites"]["changed_copy_fields"] > 0, "Expected site sensitivity")
        fits[ploidy] = case
    run(args, temp / "direct", 0, "review", "--input", args.example / EXPECTED[1])
    released = table(temp / "direct" / "review.tsv")[0]
    inferred = table(temp / "fit1.8" / "review.tsv")[0]
    for key in released:
        if key in ("lost_copy", "lost_upper", "kept_copy", "PVal_unique"):
            require(math.isclose(float(released[key]), float(inferred[key]), rel_tol=2e-11), key)
        else:
            require(released[key] == inferred[key], key)
    run(args, temp / "skip", 3, "review", "--input", temp / "missing")
    run(args, temp / "fail", 2, "estimate", *argv[:-1], "0")
    require(jar_hash == sha(args.jar), "Package changed")
    for name in PINS:
        load(name)
    return dict(status="PASS", jar_sha256=jar_hash, profiles=fits, direct_review_equal=True,
                upstream_runtime="SKIPPED", full_study_reproduction=False, private_inputs=PINS,
                skip_exit=3, invalid_exit=2, study=outcomes(),
                scripts={name: sha(HERE / name) for name in ("verify.py", "profile.R", "p137_outcomes.py")})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example", type=Path, required=True, help="Private correct-example-out directory")
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--java", default="java")
    args = p.parse_args()
    require(not args.out.exists(), "Use a new output path")
    with tempfile.TemporaryDirectory() as tmp:
        report = verify(args, Path(tmp))
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2, sort_keys=True)
        out.write("\n")
    print("PASS including documented discrepancies. Check the ploidy comparison and P137 caveats.")


if __name__ == "__main__":
    main()
