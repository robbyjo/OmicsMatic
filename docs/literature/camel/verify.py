"""Check native human CpG region calls against the pinned original camel DMR program."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

import h5py
import numpy as np


REV = "d0f9119102f32c4a55558a62e0797ee9aff26fab"
SOURCE_HASH = "88049a7239135d4852e07846d21cc08b504c8f0eaab16482c9d3017287180aeb"
VERSION_HASH = "fbbac8c32d74cc52bf41ecd51d4519e8bf0ff323b0b67f3ec35e90bc6e81e7bb"
CHRS = list(map(str, range(1, 23))) + ["X"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def original(source, root):
    with zipfile.ZipFile(source/"cam.zip") as archive:
        prefix = "christopherschroeder-camel-" + REV[:12] + "/camel/"
        module = archive.read(prefix+"modules/dmr.py")
        assert hashlib.sha256(module).hexdigest() == SOURCE_HASH
        assert hashlib.sha256(archive.read(prefix+"version.py")).hexdigest() == VERSION_HASH
    script = root/"dmr.py"
    script.write_bytes(module)
    return script


def fixture(root):
    rng = np.random.default_rng(12708)
    names = ["A", "B", "C", "D", "E", "F"]
    files = [root/(x+".h5") for x in names]
    sample_rows = ["sample\tgroup\tfile"] + [
        "\t".join((name, "case" if i < 3 else "control", files[i].name))
        for i, name in enumerate(names)]
    (root/"samples.tsv").write_text("\n".join(sample_rows)+"\n", encoding="utf8")
    profiles = {}
    n = 1280
    for chrom in CHRS:
        pos = np.cumsum(rng.integers(2, 25, size=n)).astype("i")
        # Unequal coverage, two 1-2 site gaps and isolated CpGs.
        counts = rng.integers(4, 35, size=(6, n, 4), dtype=np.int32)
        for direction, offset in ((1, 70), (-1, 610)):
            for start in (offset, offset+180, offset+400):
                for j in range(9):
                    if start == offset and j in (3, 4):
                        continue
                    for k in range(6):
                        m = 8 + k % 3 if k < 3 else 92 + k % 3
                        if start == offset+180 and k == 2:
                            m = 34
                        if direction < 0:
                            m = 100-m
                        counts[k, start+j] = [m-2, 98-m, 2, 2]
            counts[0, offset+183] = 0
            counts[1, offset+4] = [1, 0, 0, 1]
        counts[:, 1:8] = [3, 11, 0, 0]
        with h5py.File(root/"index.h5", "a") as f:
            f.create_group(chrom).create_dataset("cpg_positions", data=pos, maxshape=pos.shape)
        for i, path in enumerate(files):
            with h5py.File(path, "a") as f:
                f.create_group(chrom).create_dataset("methylation", data=counts[i], maxshape=(n, 4))
        profiles[chrom] = pos, counts
    return profiles, files


def run(cmd, root, code):
    r = subprocess.run(cmd, cwd=root, capture_output=True, timeout=180)
    if r.returncode != code:
        raise AssertionError((r.returncode, r.stdout[-500:], r.stderr[-900:]))
    return r


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(args, root):
    script = original(args.source, root)
    profiles, files = fixture(root)
    upstream = [sys.executable, "-B", "-I", script, "index.h5",
                "--case", *files[:3], "--control", *files[3:]]
    packaged = [args.java, "-jar", args.jar, "camel", "dmr", "--samples", "samples.tsv"]

    def check(folder, cov, sites, diff, sensitivity):
        contrast = [*upstream, "--min_cov", str(cov), "--min_cpg", str(sites), "--min_diff", str(diff)]
        reference = run(contrast, root, 0).stdout.decode("ascii").splitlines()
        extra = ["--min-cov", str(cov), "--min-cpg", str(sites), "--min-diff", str(diff)] if folder != "paper" else []
        if sensitivity:
            extra.extend(["--max-case-range", "0.15", "--max-control-range", "0.30"])
        run([*packaged, "--index", "index.h5", "--out", folder, *extra], root, 0)
        calls = read(root/folder/"dmrs.tsv")
        reviews = read(root/folder/"review.tsv")
        filtered = read(root/folder/"selected.tsv")
        assert len(reference) == len(calls) == len(reviews) > 0
        stats = read(root/folder/"chromosomes.tsv")
        assert [s["chrom"] for s in stats] == CHRS
        assert sum(int(s["masked"]) for s in stats) == (92 if cov > 2 else 46)
        max_error, holes = 0.0, 0
        retained = []
        for ref, row, review in zip(reference, calls, reviews):
            chrom, start, stop, n, core = ref.split("\t")
            assert [chrom, start, stop, n] == [row[k] for k in ("chrom", "start", "stop", "n")]
            err = abs(float(row["core_diff"])-float(core))
            assert err < 1e-10, (row, core)
            max_error = max(max_error, err)
            pos, counts = profiles[chrom]
            x = counts[:, (pos >= int(start)) & (pos < int(stop))]
            assert x.shape[1] == int(n)
            total = x.sum(axis=2)
            valid = np.all(total >= cov, axis=0)
            fractions = (x[:, valid, 0]+x[:, valid, 2])/total[:, valid]
            means = fractions.mean(axis=1)
            case, control = np.ptp(means[:3]), np.ptp(means[3:])
            assert math.isclose(case, float(review["case_range"]), abs_tol=1e-12)
            assert math.isclose(control, float(review["control_range"]), abs_tol=1e-12)
            if int(review["significant_sites"]) < int(n):
                holes += 1
            if not sensitivity or (case <= .15 and control <= .30):
                retained.append(row)
        assert retained == filtered and (holes > 0 or not sensitivity)
        if sensitivity:
            assert 0 < len(retained) < len(calls)
        return dict(matched_regions=len(calls), matched_fields=5*len(calls), range_checks=2*len(calls),
                    selected=len(retained), runs_with_gaps=holes, max_abs_error=max_error)

    results = {"paper": check("paper", 5, 5, 0.2, True), "custom": check("custom", 2, 8, 0.80, False)}
    assert results["custom"]["matched_regions"] < results["paper"]["matched_regions"]
    missing = run([*packaged, "--index", "absent.h5", "--out", "absent"], root, 3)
    assert b"SKIP3" in missing.stderr and not (root/"absent/dmrs.tsv").exists()
    # The original script fails on an empty percentile tail. A partial result must never escape.
    for f in files:
        with h5py.File(f, "r+") as db:
            db["X/methylation"][:] = 10
    broken = run([*upstream, "--min_cov", "5", "--min_cpg", "5", "--min_diff", "0.2"], root, 1)
    assert b"IndexError" in broken.stderr
    bad = run([*packaged, "--index", "index.h5", "--out", "rejected"], root, 2)
    assert b"FAIL2" in bad.stderr and b"upper tail on X" in bad.stderr and not (root/"rejected/dmrs.tsv").exists()
    return dict(results=results, missing_exit=3, empty_tail_exit=2, upstream_empty_tail="IndexError",
                chromosomes=len(CHRS), samples=len(files), indexed_sites=sum(len(x[0]) for x in profiles.values()))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "source", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    for k, v in vars(args).items():
        setattr(args, k, v.resolve())
    with tempfile.TemporaryDirectory() as folder:
        report = compare(args, Path(folder))
    report.update(jar_sha256=sha(args.jar), revision=REV, dmr_sha256=SOURCE_HASH, version_sha256=VERSION_HASH,
                  numpy=np.__version__, h5py=h5py.__version__)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print(report["results"])


if __name__ == "__main__":
    main()
