#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native SMRegions to pinned upstream source on generated controls only."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

REVISION = "c7f4a22cbab9b7584f43088a6b8c25c06995f783"
SOURCE = {
    "smregions/__init__.py": "aeac99b6dd5d8e6a14dafc581ac951815e136815abc4af2e7ac3ff5da8bff3e5",
    "smregions/config.py": "e3e28f4411a8d3a64a875bc2c93989339904bb1d26d7e1f725884780092fb06d",
    "smregions/executor.py": "f5f58294d14448826c88b2ad249181c89e7cade2de026116267aa14ab64aab05",
    "smregions/load.py": "f58d663fed44eb02fdf3124163eea1432e567fa834acabffae0c27de76f0915f",
    "smregions/main.py": "f8e104601db51f107867d53d8e0645a5be91e2300b852b0a703f09ec223c3b6e",
    "smregions/reference.py": "e435c9dca57e7e81f10ef537e01f67a3d99827b1d1a303553e1ce102dc117d6d",
    "smregions/smregions.conf.template": "8ee4e367815332e68a87fc3ea826024ba3b5322ff5f14c6d7e79c9acffa2c093",
    "smregions/smregions.conf.template.spec": "048ce13f8553518a7f3d13b222c4b51d261688445ccfa86b319cbc86984f4079",
    "smregions/smregions.py": "76db63a64c753dd088251133805d331933091d592ce244de3d0016d6a6b8f729",
    "smregions/utils.py": "111e15388f442df5bcaf0462d9ccaf93458d38dee6db6a442fc7a4e2a2cd83f6",
    "smregions/walker.py": "e01c82eaecfc5d03ea78630a01db63e656fd5d2ee222dc82096be582ed48ffd6"
}
HEADER = "REGION HUGO_SYMBOL TOTAL_MUTS_GENE OBSERVED_REGION MEAN_SIMULATED U P_VALUE Q_VALUE".split()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(folder):
    folder.mkdir(parents=True)
    seq = ("GCTAACCGATCTGAGC" * 9) + "NTACG" + ("TTGGCCAA" * 4)
    (folder/"chr1.txt").write_bytes(seq.encode())
    (folder/"ref.fa").write_text(">chr1\n" + seq + "\n", encoding="ascii")
    header = "CHROMOSOME\tSTART\tEND\tSTRAND\tELEMENT_ID\tSEGMENT\tSYMBOL\n"

    def segments(filename, rows):
        text = "".join(f"1\t{s}\t{e}\t+\t{name}\ts{i}\t{gene}\n"
                       for i, (s, e, name, gene) in enumerate(rows))
        (folder/filename).write_text(header+text, encoding="ascii")

    segments("elements.tsv", [
        (40, 54, "gB", "B"), (5, 19, "gA", "A"), (24, 32, "gA", "A"),
        (3, 33, "gC", "C"), (70, 80, "before", "NO_REGION"),
        (91, 105, "gD", "D"), (136, 151, "gE", "E"), (165, 172, "gF", "F")])
    segments("regions.tsv", [
        (5, 8, "hot", "A"), (7, 10, "near", "A"), (11, 18, "cold", "A"),
        (18, 23, "boundary", "A"), (24, 26, "second", "A"), (5, 32, "span", "A"),
        (20, 28, "gap", "C"), (40, 44, "left", "B"), (48, 52, "right", "B"),
        (54, 56, "endpoint", "B"), (91, 95, "minimum", "D"), (139, 146, "masked", "E"),
        (165, 167, "below", "F"), (122, 128, "unmapped", "U")])
    mutations = ["CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE"]
    sites = [5, 6, 7, 7, 8, 8, 11, 19, 24, 25, 26, 32, 21, 22, 41, 41, 42, 51, 54,
             70, 70, 71, 91, 92, 93, 139, 140, 141, 144, 145, 146, 150, 166, 167, 130]
    for i, pos in enumerate(sites):
        ref = seq[pos-1]
        alt = "C" if ref == "A" else "A"
        mutations.append(f"1\t{pos}\t{ref if ref != 'N' else 'T'}\t{alt}\ts{i}")
    mutations.extend(["M\t5\tA\tC\tignored", "1\t5\tT\tC\tmismatch", "1\t7\tCC\tTT\tmnv"])
    (folder/"variants.tsv").write_text("\n".join(mutations)+"\n", encoding="ascii")
    sig = {a+b+c+">"+d: (i+1)*(j+2) for i, a in enumerate("ACGT") for b in "ACGT"
           for c in "ACT" for j, d in enumerate("ACGT") if b != d}
    (folder/"weights.json").write_text(json.dumps(sig), encoding="ascii")
    (folder/"zero.json").write_text("{}", encoding="ascii")


def bind_reference():
    # The Windows worker imports this module again. Supply the same generated bgreference files.
    import bgreference
    from smregions import reference
    bgreference.REF_PATHS["hg38"] = os.environ["SMREGIONS_CONTROL"]
    bgreference.REF_MMAPS["hg38"] = {}
    reference.set_build("hg38")


if "SMREGIONS_CONTROL" in os.environ and __name__ == "__mp_main__":
    bind_reference()


def reference_run(root, seed, samples, minimum, signature, output):
    from smregions.main import main
    bind_reference()
    config = output.with_suffix(".conf")
    config.write_text(f"reference_genome = hg38\nmuts_min = {minimum}\nsampling = {samples}\n"
                      f"sampling_chunk = 100\nseed = {seed}\ncores = 1\n", encoding="ascii")
    main(str(root/"variants.tsv"), str(root/"elements.tsv"), str(root/"regions.tsv"),
         str(root/signature) if signature else None, str(output), str(config))


def table(path):
    with gzip.open(path, "rt", encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        check(reader.fieldnames == HEADER, "Unexpected SMRegions header")
        # Region iteration in a Python IntervalTree is unordered. Retain every duplicate.
        return sorted(reader, key=lambda row: tuple(row[k] for k in HEADER[:5]))


def compare(original, native):
    a, b = table(original), table(native)
    check(len(a) == len(b), "Number of retained regions differs")
    errors = dict.fromkeys(HEADER[4:], 0.0)
    for left, right in zip(a, b):
        check(all(left[k] == right[k] for k in HEADER[:4]), f"Mismatch {left} {right}")
        for k in errors:
            if not left[k] or not right[k]:
                check(left[k] == right[k], "Undefined value mismatch")
                continue
            x, y = float(left[k]), float(right[k])
            if x != y:
                check(k != "MEAN_SIMULATED" and math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-14),
                      f"{k} differs {left} {right}")
                errors[k] = max(errors[k], abs(x-y))
    return dict(rows=len(a), exact_simulation_means=True, max_absolute_error=errors,
                undefined_p=sum(not row["P_VALUE"] for row in a),
                infinite_u=sum(row["U"] == "inf" for row in a))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "source", "work"):
        parser.add_argument("--"+key, required=True, type=Path)
    parser.add_argument("--linux-seeds", action="store_true",
                        help="On Windows only, request int64 explicitly for NumPy's per-element randint")
    args = parser.parse_args()
    src = args.source.resolve()
    root = args.work.resolve()
    jar = args.jar.resolve()
    if not jar.is_file() or any(not (src/f).is_file() for f in SOURCE):
        print("SKIP3. Supply the built JAR and original SMRegions checkout at", REVISION, file=sys.stderr)
        return 3
    for f, digest in SOURCE.items():
        check(sha(src/f) == digest, "Check release and line endings for " + f)
    if sys.platform == "win32" and not args.linux_seeds:
        print("SKIP3. Run on Linux or request --linux-seeds for the Windows integer width.", file=sys.stderr)
        return 3
    root.mkdir(parents=True)
    os.environ.update(SMREGIONS_CONTROL=str(root), BGCACHE_HOME=str(root/"bgcache"),
                      BBGLAB_HOME=str(root/"bbglab"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    sys.path.insert(0, str(src))
    import numpy as np
    import pandas
    import scipy
    import statsmodels
    import smregions
    check(Path(smregions.__file__).resolve().parent == src/"smregions", "Unexpected SMRegions module")
    if sys.platform == "win32":
        # RandomState.randint defaults to C long, 32 bits on Windows and 64 on Linux.
        import numpy as np
        original = np.random.randint
        def linux_seed(low, high):
            check((low, high) == (0, 2**32-1), "Unexpected randint call")
            return original(low, high, dtype=np.int64)
        np.random.randint = linux_seed

    control = root/"inputs"
    prepare(control)
    os.environ["SMREGIONS_CONTROL"] = str(control)
    reports = {}
    exits = {}
    base = [args.java, "-jar", str(jar), "intogen", "smregions", "--elements", control/"elements.tsv",
            "--regions", control/"regions.tsv", "--reference", control/"ref.fa", "--mutations", control/"variants.tsv"]

    def run(name, expected, *extra):
        dst = root/name
        p = subprocess.run([*base, "--out", dst, *extra], cwd=root, capture_output=True, timeout=120)
        if p.returncode == 3 and not expected:
            print("SKIP3. Check missing inputs in", dst/"WARNINGS.md", file=sys.stderr)
            sys.exit(3)
        check(p.returncode == expected, f"Unexpected exit for {name}. Check {dst}")
        check(json.loads((dst/"analysis-status.json").read_text())["exit_code"] == expected, name)
        warnings = (dst/"WARNINGS.md").read_text(encoding="utf8")
        exits[name] = expected
        if expected:
            check(("SKIP3" if expected == 3 else "FAIL2") in warnings, name)
            check(not (dst/"smregions.tsv.gz").exists() and not (dst/"elements.tsv").exists(), name)
        else:
            check("P042" in warnings and "endpoint" in warnings, "Missing scope warning")
        return dst/"smregions.tsv.gz"

    cases = [("uniform", 17, 1000, 3, None), ("weighted", 4294967295, 113, 2, "weights.json"),
             ("zero", 71, 29, 3, "zero.json")]
    for name, seed, samples, minimum, signature in cases:
        dst = root/(name+".tsv.gz")
        reference_run(control, seed, samples, minimum, signature, dst)
        opts = ["--seed", str(seed), "--sampling", str(samples), "--muts-min", str(minimum)]
        if signature:
            opts += ["--signature", control/signature]
        native = run(name, 0, *opts)
        reports[name] = compare(dst, native)
    check(reports["uniform"]["undefined_p"] and reports["uniform"]["infinite_u"], "Boundary cases missing")
    check(reports["weighted"]["rows"] and not reports["zero"]["rows"], "Check simulation controls")
    run("missing", 3, "--seed", "3", "--signature", control/"absent")
    run("bad", 2, "--seed", "-1")
    run("partition", 2, "--seed", "1", "--sampling", "30000000")
    report = dict(status="PASS", source_revision=REVISION, source_hashes=SOURCE,
                  cases=reports, exits=exits, synthetic=True, jar=sha(jar), verifier=sha(Path(__file__)),
                  windows_int64_override=sys.platform == "win32",
                  python=sys.version.split()[0], scipy=scipy.__version__, numpy=np.__version__,
                  pandas=pandas.__version__, statsmodels=statsmodels.__version__)
    (root/"comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    print("PASS", reports)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ImportError as e:
        print("SKIP3.", e, "Install the comparison dependencies only where permitted.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        print("FAIL2.", e, "Correct the inputs and retry in a new directory.", file=sys.stderr)
        sys.exit(2)
