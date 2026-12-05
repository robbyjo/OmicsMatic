"""Compare packaged P036 site QC to the selected statements from the authors' frozen Python code."""
import argparse
import ast
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np
import pandas as pd


COMMIT = "e7bbb9e48c41ddec2a87db557f1d937bfd6d5042"
URL = ("https://raw.githubusercontent.com/oriolpich/normal_tissues_nature_2025/"
       + COMMIT + "/src/preprocessing/qc_mutations.py")
SHA = "595ed617eea1a0dc6a50d262344379c16a7ccd2359b92638b2a929a2a48853bc"
COLUMNS = ["CHROM", "POS", "ID", "TYPE", "NM", "MSI", "FRACTION_N", "CLASS_COVERAGE", "DEPTH",
           "PATIENT", "SAMPLE", "MUT_ID", "VAF", "REF_COUNTS", "VAR_COUNTS"]
INITIAL = [320, 324, 327]
REMAINING = [333, 334, 364, 365, 369, 370, 371]
LINES = INITIAL + REMAINING


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def original_program(local):
    if local is None:
        with urlopen(URL, timeout=60) as stream:
            data = stream.read()
    else:
        data = local.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Author QC script checksum mismatch")
    tree = ast.parse(data)
    functions = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    helper = functions["filter_somatic_function_nicky"]
    excluded = next(ast.literal_eval(stmt.value) for stmt in helper.body if isinstance(stmt, ast.Assign)
                    and isinstance(stmt.targets[0], ast.Name) and stmt.targets[0].id == "samples_to_remove")
    main = functions["main_filtering_pipeline"]
    def block(numbers, prefix=()):
        selected = [n for n in main.body if n.lineno in numbers]
        if [n.lineno for n in selected] != numbers:
            raise ValueError("Original QC source statements changed")
        return compile(ast.Module(body=list(prefix) + selected, type_ignores=[]), "qc_mutations.py@" + COMMIT, "exec")
    return block(INITIAL, (helper,)), block(REMAINING), excluded[0]


def write_controls(path, excluded_sample):
    with gzip.open(path, "wt", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for i in range(18037):
            identity = "repeated" if i % 5 else "group-" + str(i % 137)
            patient = "control-" + str(i % 7)
            sample = patient + ("_M_B" if i % 13 else "_N_A")
            vaf = 0.0003
            if i % 577 == 0:
                vaf = 0.16
            elif i % 431 == 0:
                vaf = 0.01
            elif i % 419 == 0:
                vaf = 0.0101
            if i % 389 == 0:
                sample = excluded_sample
            nm = 4.125 if i % 2 else 3.875
            if i % 197 == 0:
                nm = "NA"
            writer.writerow(["chr" + str(i % 3 + 1), 1000 + i % 257,
                             "NA" if i % 151 == 0 else identity, "SNV" if i % 7 == 0 else "INDEL",
                             nm, 6 if i % 367 == 0 else 5,
                             0.1 if i % 149 == 0 else (0.05 if i % 113 == 0 else 0.02),
                             "LOW" if i % 127 == 0 else "OK", "NA" if i % 257 == 0 else i % 139,
                             patient, sample, patient + "-" + str(i % 251), vaf,
                             9997 if i % 79 == 0 else 15000, 3])
        # Rows at the same coordinate test whether a removed high-MSI observation spreads its mask.
        for pos, high_sample, high_vaf, high_total in [(90001, excluded_sample, .005, 20000),
                (90002, "control-X_M_A", .011, 20000), (90003, "control-X_N_A", .005, 10000),
                (90004, "control-X_N_A", .005, 10001)]:
            for k in (0, 1):
                vaf, total = (high_vaf, high_total) if k == 0 else (.005, 20000)
                writer.writerow(["chrX", pos, f"probe-{pos}-{k}", "INDEL" if k == 0 else "SNV",
                                 2, 6 if k == 0 else 1, .01, "OK", 10, "control-X",
                                 high_sample if k == 0 else "control-X_N_B", f"mut-{pos}-{k}", vaf,
                                 total - 2, 2])


def project_fixture(vcf, out):
    rows = []
    with vcf.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, filt, info, _, sample = line.rstrip("\n").split("\t")
            ad = sample.split(":")[3].split(",")
            if len(ad) < 2:
                continue
            info = [x.split("=", 1) for x in info.split(";") if "=" in x]
            # Match the P036 parser's first substring match. The source VCF puts MSI before MSILEN.
            msi = float(next(v for k, v in info if "MSI" in k))
            nm = float(next(v for k, v in info if k == "NM"))
            kind = "SNV" if len(ref) == len(alt) == 1 and "-" not in {ref, alt} else "INDEL"
            reads = float(ad[0]) + float(ad[1])
            dp = int(dict(info)["DP"])
            rows.append([chrom, int(pos), "_".join([chrom, pos, ref, alt]), kind, nm, msi, 0.0,
                         reads, dp, "public-fixture", "public-fixture_N_cellline", "_".join([chrom, pos, ref, alt]),
                         float(ad[1]) / reads if reads else np.nan, float(ad[0]), float(ad[1]), filt])
    frame = pd.DataFrame(rows, columns=COLUMNS + ["FILTER"])
    reads = frame.CLASS_COVERAGE
    lower, upper = reads.median() - 3 * reads.std(), reads.median() + 3 * reads.std()
    frame["CLASS_COVERAGE"] = np.select([reads < lower, reads > upper], ["LOW", "HIGH"], default="OK")
    frame = frame[frame.FILTER.isin(["PASS", "f0.0000000000000001"])]
    frame[COLUMNS].to_csv(out, sep="\t", index=False)
    if frame.empty:
        raise ValueError("Public fixture projection was empty")
    return len(frame)


def comparison(java, jar, data, target, source, msi, nm, depth):
    frame = pd.read_csv(data, sep="\t")
    env = dict(all_coding=frame.copy(), high_msi=msi, mean_nm=nm, min_cov=depth)
    exec(source[0], env)
    initial = frame.index.isin(env["all_coding"].index)
    exec(source[1], env)
    kept = env["all_coding"]
    msi_sites, nm_sites = set(env["high_msi_indels"]), set(env["high_mismatches"])
    pos = frame.CHROM.astype(str) + ":" + frame.POS.astype(str)
    eligible = frame.index.isin(kept.index)
    passed = eligible & ~pos.isin(msi_sites | nm_sites)
    subprocess.run([java, "-jar", str(jar), "vardict", "p036-site-qc", "--table", str(data),
                    "--high-msi", str(msi), "--mean-nm", str(nm), "--min-cov", str(depth), "--out", str(target)], check=True,
                   stdout=subprocess.PIPE)
    result = pd.read_csv(target / "results/rows.tsv", sep="\t", float_precision="round_trip")
    sites = pd.read_csv(target / "results/sites.tsv", sep="\t")
    if len(result) != len(frame) or result.input_row.tolist() != list(range(1, len(frame) + 1)):
        raise ValueError("Input row axis changed")
    if not (result.CHROM.to_numpy() == frame.CHROM.to_numpy()).all() or not result.POS.equals(frame.POS):
        raise ValueError("Input coordinates changed")
    if not result.ID.equals(frame.ID):
        raise ValueError("Variant identities changed")
    if not np.array_equal(initial, result.initially_eligible) or not np.array_equal(eligible, result.pre_mask_eligible):
        raise ValueError("Initial eligibility differs")
    for observed, expected in [(result.high_msi_site, pos.isin(msi_sites)),
                               (result.high_mean_nm_site, pos.isin(nm_sites)),
                               (result.passes_selected_rules, passed)]:
        if not np.array_equal(observed, expected):
            raise ValueError("Coordinate propagation differs")
    means = kept.MEAN_NM.reindex(frame.index).to_numpy()
    if not np.array_equal(result.mean_nm.to_numpy(), means, equal_nan=True):
        raise ValueError("Per-identity means differ from the author code")
    observed_sites = sites.CHROM.astype(str) + ":" + sites.POS.astype(str)
    if (len(sites) != len(msi_sites | nm_sites)
            or set(observed_sites[sites.high_msi.astype(bool)]) != msi_sites
            or set(observed_sites[sites.high_mean_nm.astype(bool)]) != nm_sites):
        raise ValueError("Unique coordinate masks differ")
    return dict(rows=len(frame), initially_eligible=int(initial.sum()), mask_eligible=int(eligible.sum()), min_coverage=depth, msi_sites=len(msi_sites),
                mismatch_sites=len(nm_sites), passing=int(passed.sum()), mean_nm_cutoff=nm, msi_cutoff=msi,
                differing_site_flags=0, differing_row_decisions=0, differing_means=0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", required=True, type=Path)
    ap.add_argument("--java", default="java")
    ap.add_argument("--original", type=Path)
    ap.add_argument("--fixture-vcf", required=True, type=Path)
    ap.add_argument("--report", required=True, type=Path)
    ap.add_argument("--temp-parent", type=Path)
    args = ap.parse_args()
    source = original_program(args.original)
    with TemporaryDirectory(dir=args.temp_parent) as tmp:
        work = Path(tmp)
        data = work / "constructed.tsv.gz"
        write_controls(data, source[2])
        real = work / "colocalls.tsv"
        project_fixture(args.fixture_vcf, real)
        # A separate artificial count overlay exercises the measured MSI/NM values at study depth.
        overlay = work / "colocalls-depth-overlay.tsv"
        modified = pd.read_csv(real, sep="\t")
        modified = modified.assign(REF_COUNTS=19900, VAR_COUNTS=100, VAF=.005, DEPTH=20000)
        modified.to_csv(overlay, sep="\t", index=False)
        cases = {}
        for label, path, msi, nm, depth in [("constructed-default", data, 5, 4, 10000),
                                    ("constructed-changed", data, 4.75, 3.9999, 9999),
                                    ("colocalls-default", real, 5, 4, 10000), ("colocalls-depth-zero", real, 2, 2, 0),
                                    ("colocalls-constructed-count-overlay", overlay, 5, 4, 10000)]:
            cases[label] = comparison(args.java, args.jar.resolve(), path, work / label, source, msi, nm, depth)
    report = dict(source_commit=COMMIT, source_sha256=SHA, executed_statement_lines=LINES, executed_author_function="filter_somatic_function_nicky",
                  jar_sha256=digest(args.jar), public_fixture_vcf_sha256=digest(args.fixture_vcf),
                  pandas=pd.__version__, numpy=np.__version__, cases=cases,
                  fixture_scope="Public Colo829 software-fixture VCF from the P036 calling profile. "
                  "FRACTION_N was set to zero and DEPTH uses VCF DP because the study pileup input is unavailable. "
                  "The separate constructed-count overlay sets ref/alt counts to 19,900/100 and VAF to 0.005. "
                  "Patient calls and the other cohort QC operations require separate inputs.")
    with args.report.open("x", encoding="utf-8") as dest:
        json.dump(report, dest, indent=2, allow_nan=False)
        dest.write("\n")


if __name__ == "__main__":
    main()
