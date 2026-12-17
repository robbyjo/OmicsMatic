#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare OmicsMatic to the pinned PyClone-VI Click entrypoint on synthetic SNVs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


HEADER = ("chromosome", "mutation_id", "sample_id", "ref_counts", "alt_counts",
          "major_cn", "minor_cn", "normal_cn", "tumour_content")
def synthetic():
    for i in range(18):
        for j, sample in enumerate(("baseline", "relapse", "followup")):
            major, minor = ((1,1), (2,1), (2,0))[i % 3]
            purity = (.7, .8, .65)[j]
            ccf = ((.95,.96,.95),(.70,.10,.18),(.05,.55,.72))[i // 6][j]
            depth = 300 + 10*(i % 4)
            alt = round(ccf * purity * depth / (2*(1-purity) + (major+minor)*purity)) + i % 5 - 2
            yield (str(i+1), f"mut{i:02}", sample, depth-alt, alt, major, minor, 2, purity)


def write(path, columns, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


# Construct input independently, run both upstream Click subcommands, and compare
# full-precision parameters and traces before rounding any CCF or probability.
REFERENCE = """
import json
from pyclone_vi.cli import main
import h5py
import numpy as np

main(args=['fit', '-i', 'reference.tsv', '-o', 'reference.h5', '--seed', '42'], standalone_mode=False)
main(args=['write-results-file', '-i', 'reference.h5', '-o', 'direct.tsv'], standalone_mode=False)
keys = ['data/mutations', 'data/samples', 'data/log_p', 'priors/pi', 'priors/theta',
        'var_params/pi', 'var_params/theta', 'var_params/z', 'stats/elbo']
with h5py.File('reference.h5', 'r') as ref, h5py.File('fit/fit.h5', 'r') as actual:
    for key in keys:
        np.testing.assert_array_equal(ref[key][()], actual[key][()], err_msg=key)
    z = actual['var_params/z'][()]
    theta = actual['var_params/theta'][()]
    np.testing.assert_equal(z.shape, (18,10))
    np.testing.assert_equal(theta.shape, (10,3,100))
    np.testing.assert_allclose(z.sum(axis=1), 1.0)
    np.testing.assert_allclose(theta.sum(axis=2), 1.0)
    with open('metrics.json', 'x') as handle:
        json.dump(dict(hdf5_arrays_equal=keys, clusters=len(set(z.argmax(axis=1))),
                       elbo_updates=len(actual['stats/elbo'])-1), handle)
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "python", "work", "receipt"):
        parser.add_argument("--"+name, type=lambda x: Path(x).absolute(), required=True)
    args = parser.parse_args()
    check(not args.receipt.exists(), "Supply a fresh receipt path")
    work = args.work
    work.mkdir(parents=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    exits = {}

    def command(name, op, data, *extra, expected=0):
        out = work / name
        result = subprocess.run([args.java, "-jar", args.jar, "pyclone-vi", op, "--input", data,
                                 "--out", out, *extra, "--no-config", "--no-log"],
                                env=env, cwd=work, capture_output=True, text=True, timeout=300)
        check(result.returncode == expected, (name, result.returncode, result.stderr))
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"] == expected, name)
        exits[name] = result.returncode
        if expected:
            marker = "FAIL2" if expected == 2 else "SKIP3"
            check(marker in result.stderr and marker in (out/"WARNINGS.md").read_text(), name)
            check(not list(out.glob("*.tsv")) and not (out/"fit.h5").exists(), name)
        return out

    snvs = list(synthetic())
    data = work / "snvs.tsv"
    extra = [("X", "sex", *snvs[0][2:]), ("chrY", "sex2", *snvs[0][2:]),
             ("chr9", "partial", *snvs[1][2:]),
             ("7", "deletion", *snvs[0][2:5], 0, 0, 2, .7),
             ("7", "deletion", *snvs[1][2:]), ("7", "deletion", *snvs[2][2:])]
    write(data, HEADER, snvs+extra)
    write(work/"reference.tsv", HEADER[1:], (r[1:] for r in snvs))
    prep = command("prepare", "prepare", data)
    fit = command("fit", "fit", data, "--seed", "42", "--python", args.python)
    check(rows(prep/"input.tsv") == rows(fit/"input.tsv") ==
          [dict(row, error_rate="0.001") for row in rows(work/"reference.tsv")], "Prepared values")
    excluded = rows(fit/"excluded.tsv")
    reasons = sorted(r["reason"] for r in excluded)
    check(reasons == ["missing_sample", "sex_chromosome", "sex_chromosome", "zero_major_cn"], reasons)
    if os.name == "nt":
        env["NUMBA_DISABLE_JIT"] = "1"
    subprocess.run([args.python, "-I", "-B", "-c", REFERENCE], env=env, cwd=work, check=True, timeout=300)
    direct = rows(work/"direct.tsv")
    check(len(direct) == 54 and direct == rows(fit/"results.tsv"), "CCF output mismatch")
    command("missing", "fit", data, "--python", work/"missing-executable", expected=3)
    invalid = work/"duplicate.tsv"
    write(invalid, HEADER, snvs+[snvs[0]])
    command("duplicate", "prepare", invalid, expected=2)
    write(work/"unsafe-id.tsv", HEADER, [(r[0], r[1], "NA" if r[2] == "baseline" else r[2], *r[3:]) for r in snvs])
    command("missing_token", "fit", work/"unsafe-id.tsv", "--python", args.python, expected=2)
    report = dict(tool="pyclone-vi", study="R005", fixture="synthetic", seed=42,
                  upstream="6607ea19d26095455f4dfee49d9e441954555270",
                  jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  versions=(fit/"versions.txt").read_text().splitlines(),
                  mutations=18, samples=3, exact_result_rows=len(direct),
                  excluded=reasons, exits=exits, exit_codes=sorted(set(exits.values())),
                  **json.loads((work/"metrics.json").read_text()))
    with args.receipt.open("x", encoding="utf8", newline="\n") as handle:
        print(json.dumps(report, sort_keys=True, indent=2), file=handle)
    print(report)


if __name__ == "__main__":
    main()
