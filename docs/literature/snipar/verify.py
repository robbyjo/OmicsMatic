"""R023. Check Java against the upstream snipar BED path in the pinned source package."""
import argparse
import ast
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile

os.environ.setdefault("NUMBA_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numba
import numpy as np
from pysnptools.snpreader import Bed

SHA = "42879ffa7c12e8b1c7697d26396f99aa0ce7df202069b3130fe124df02641039"


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def prepare(archive, work):
    if sha(archive) != SHA:
        raise ValueError("Expected the PyPI snipar 0.0.25 sdist")
    ns = dict(np=np, ma=np.ma, njit=numba.njit, prange=numba.prange, gzip=gzip, Bed=Bed)
    # Import the unmodified definitions, including decorators. The unrelated
    # imputation extension and BGEN dependencies need not be installed.
    names = {
        "utilities": "make_id_dict outfile_name",
        "gtarray": "gtarray",
        "pedigree": "get_sibpairs_from_king",
        "read/bed": "read_sibs_from_bed",
        "ld": "compute_ld_scores r2_est",
        "ibd": "transition_matrix p_ibd_0 p_ibd_1 p_ibd_2 p_obs_given_IBD make_dynamic "
               "viterbi infer_ibd segment find_segments smooth_segments smooth_ibd write_segs infer_ibd_chr",
    }
    with tarfile.open(archive) as src:
        def read(name):
            return src.extractfile("snipar-0.0.25/snipar/" + name).read()
        for name in ("chr_1.bed", "chr_1.bim", "chr_1.fam", "king.kin0"):
            (work / name).write_bytes(read("example/example_data/" + name))
        for module, selection in names.items():
            tree = ast.parse(read(module + ".py"))
            tree.body = [x for x in tree.body if isinstance(x, (ast.FunctionDef, ast.ClassDef))
                         and x.name in selection.split()]
            if len(tree.body) != len(selection.split()):
                raise ValueError(module)
            exec(compile(tree, module + ".py", "exec"), ns)
    return ns


def reference(ns, work, prefix, king, chrom, minimum=0.01):
    pairs = ns["get_sibpairs_from_king"](str(work / king))
    recorded = {}
    upstream = ns["infer_ibd"]

    def trace(*args):
        recorded["freq"] = args[2].copy()
        states = upstream(*args)
        recorded["raw"] = states.copy()
        return states

    ns["infer_ibd"] = trace
    try:
        ns["infer_ibd_chr"](pairs, 0.00045, None, str(work / prefix),
                            bedfile=str(work / (prefix + ".bed")), chrom=chrom,
                            min_length=minimum, ibdmatrix=True, ld_out=True)
    finally:
        ns["infer_ibd"] = upstream
    return recorded


def stress(work):
    # Two populations of markers. Contrasting runs force state changes,
    # including a short terminal run and missing calls.
    rng = np.random.RandomState(235)
    n = 160
    king = "ID1\tID2\tInfType\n"
    king += "".join(f"S{i}\tS{i+1}\tFS\n" for i in range(0, n, 2))
    king += "S0\tS2\tFS\nS1\tS3\tPO\n"
    (work / "pairs.tsv").write_text(king, encoding="utf-8")
    for chrom in (1, 2):
        prefix = work / f"c{chrom}"
        genos = rng.binomial(2, 0.5, (100, n))
        genos[:40, :2] = [0, 2]
        genos[40:80, :2] = [2, 2]
        genos[80:, :2] = [2, 0]
        genos[21, 3] = -1
        codes = np.array([3, 2, 0, 1], dtype=np.uint8)[genos]
        packed = sum(codes[:, i::4] << (2*i) for i in range(4))
        prefix.with_suffix(".bed").write_bytes(bytes((108, 27, 1)) + packed.tobytes())
        prefix.with_suffix(".fam").write_text(
            "".join(f"f\tS{i}\t0\t0\t0\t-9\n" for i in range(n)), encoding="utf-8")
        prefix.with_suffix(".bim").write_text(
            "".join(f"{chrom}\ts{i}\t{chrom*i/4}\t{500+10*i}\tA\tT\n" for i in range(100)), encoding="utf-8")


def compare(work, output, records):
    def table(name):
        with (output / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            next(reader)
            yield from reader

    def check(condition, msg):
        if not condition:
            raise AssertionError(msg)

    ld_error = freq_error = share_error = 0.0
    changes = n = ns = 0
    tables = [table(key) for key in ("states", "markers", "segments", "sharing")]
    states, markers, segments, sharing = tables
    by_pair = {}
    for chrom, (prefix, recorded) in enumerate(records, 1):
        def ref(suffix):
            return gzip.open(work / f"{prefix}_chr_{chrom}.{suffix}.gz", "rt")

        with ref("l2.ldscore") as f:
            next(f)
            for i, line in enumerate(f):
                actual, expected = next(markers), line.split()
                check(actual[:3] == expected[:3], (actual, expected))
                check(np.isfinite([float(actual[4]), float(actual[5]), float(expected[3]), recorded["freq"][i]]).all(),
                      "nonfinite marker value")
                freq_error = max(freq_error, abs(float(actual[4]) - recorded["freq"][i]))
                ld_error = max(ld_error, abs(float(actual[5]) - float(expected[3])))
        with ref("ibdmatrix") as f:
            ids = next(f).split()[2:]
            for i, line in enumerate(f):
                a, b, *path = line.split()
                check(len(path) == len(ids) == recorded["raw"].shape[1], "marker count")
                for snp, raw, value in zip(ids, recorded["raw"][i], path):
                    row = next(states)
                    check(row == [a, b, str(chrom), snp, str(raw), value], (row, raw, value))
                    n += 1
                    changes += int(str(raw) != value)
        totals = {}
        with ref("ibd.segments") as f:
            next(f)
            for line in f:
                actual, expected = next(segments), line.split()
                check(actual[:8] == expected[:8] and abs(float(actual[8])-float(expected[8])) < 1e-12,
                      (actual, expected))
                t = totals.setdefault(tuple(expected[:2]), np.zeros((2, 3)))
                t[:, int(expected[2])] += [float(expected[8]), int(expected[5])-int(expected[4])]
                ns += 1
        for pair, lengths in totals.items():
            by_pair.setdefault(pair, np.zeros((2, 3)))[:] += lengths
        for scope, values in [(str(chrom), totals)] + ([("ALL", by_pair)] if chrom == len(records) else []):
            for pair, lengths in values.items():
                row = next(sharing)
                check(row[:3] == [*pair, scope], row)
                expected = lengths @ [0, 0.5, 1] / lengths.sum(axis=1)
                check(np.isfinite([float(row[11]), float(row[17]), *expected]).all(), "nonfinite sharing")
                share_error = max(share_error, max(abs(expected - [float(row[11]), float(row[17])])))
    check(all(next(it, None) is None for it in tables), "unexpected Java rows")
    check(np.isfinite([ld_error, freq_error, share_error]).all() and ld_error < 1e-10
          and freq_error < 1e-12 and share_error < 1e-12, (ld_error, freq_error, share_error))
    return dict(pairs=len(by_pair), loci=sum(x["raw"].shape[1] for _, x in records),
                pair_markers=n, smoothed_changes=changes, segments=ns,
                max_abs_ld_error=float(ld_error), max_abs_freq_error=float(freq_error),
                max_abs_sharing_error=float(share_error))

def oracle(archive, path):
    if sha(archive) != SHA:
        raise ValueError("Unexpected snipar archive")
    if not path.exists():
        path.mkdir()
        ns = prepare(archive, path)
        stress(path)
        for prefix, kin, chrom, minimum in (("c1", "pairs.tsv", 1, 6),
                                             ("c2", "pairs.tsv", 2, 6),
                                             ("chr_1", "king.kin0", 1, 0.01)):
            if chrom == 1:
                np.random.seed(1)
            data = reference(ns, path, prefix, kin, chrom, minimum)
            np.savez_compressed(path / (prefix + ".npz"), **data)
        manifest = dict(numba=numba.__version__, numpy=np.__version__, source_sha256=SHA,
                        files={p.name: sha(p) for p in sorted(path.iterdir())})
        (path / "oracle.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    saved = json.loads((path / "oracle.json").read_text(encoding="utf-8"))
    files = saved.pop("files")
    if saved["source_sha256"] != SHA or files != {p.name: sha(p) for p in path.iterdir() if p.name != "oracle.json"}:
        raise ValueError("Inconsistent scratch oracle. Supply a fresh --reference directory")
    saved["reference_manifest_sha256"] = sha(path / "oracle.json")
    return saved


def verify(launch, archive, work, path=None):
    work.mkdir()
    path = path or work / "reference"
    report = oracle(archive, path)

    def record(prefix):
        with np.load(path / (prefix + ".npz")) as d:
            return prefix, {"freq": d["freq"], "raw": d["raw"]}
    def run(name, bed, king, *extra, expected=0):
        output = work / name
        result = subprocess.run([*launch, "ibd", "--bed", path / bed, "--king", path / king,
                                 "--states", "yes", "--out", output, *extra], capture_output=True, text=True)
        if result.returncode != expected:
            raise AssertionError((result.returncode, result.stderr, result.stdout))
        if expected:
            label = "SKIP3" if expected == 3 else "FAIL2"
            if (label not in result.stderr or label not in (output / "WARNINGS.md").read_text(encoding="utf-8")
                    or any(output.glob("*.tsv"))):
                raise AssertionError(label)
        return output

    run("missing", "absent", "king.kin0", expected=3)
    run("invalid", "chr_1", "king.kin0", "--p-error", "0.02", expected=2)
    report.update(missing_exit=3, malformed_exit=2)
    tutorial = [record("chr_1")]
    report["tutorial"] = compare(path, run("tutorial", "chr_1", "king.kin0"), tutorial)
    synthetic = [record("c1"), record("c2")]
    report["synthetic"] = compare(path, run("synthetic", "c@", "pairs.tsv", "--chromosomes", "1,2",
                                           "--qc", "prefiltered", "--min-length", "6"), synthetic)
    if report["tutorial"]["pair_markers"] != 2014000 or not report["synthetic"]["smoothed_changes"]:
        raise AssertionError(report)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    for name in ("jar", "source", "work", "receipt"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Private scratch directory for repeated JAR checks")
    args = parser.parse_args()
    report = verify([args.java, "-jar", args.jar, "snipar", "--no-config", "--no-log"],
                    args.source, args.work.resolve(), args.reference.resolve() if args.reference else None)
    report["jar_sha256"] = sha(args.jar)
    report["verifier_sha256"] = sha(__file__)
    receipt = json.dumps(report, indent=2) + "\n"
    args.receipt.write_text(receipt, encoding="utf-8")
    print(receipt)


if __name__ == "__main__":
    main()
