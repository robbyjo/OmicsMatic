# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate two-trait quantitative controls with a supplied REGENIE 4.1.3 executable.

Run this file alongside reference.py and releases.json. No network access, installation,
patient data or redistribution of the original runtime is required.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from reference import FIXTURES, RELEASES, mask_calls


TRAITS = ("Y1", "Y2")
SCENARIOS = ("full", "strict", "per_trait", "rint", "masked")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def lines(file, rows):
    file.write_bytes(("".join(" ".join(row) + "\n" for row in rows)).encode("utf-8"))


def write_json(file, data):
    file.write_bytes((json.dumps(data, indent=2) + "\n").encode("utf-8"))


def inputs(fixtures, engine):
    file = fixtures / "provenance.json"
    require(digest(file) == "946d7839bdebf28d53e156f07ed339194beefebed9175094675c1f286a5c60aa",
            "Restore the shipped example provenance.json with its original LF endings")
    pins = json.loads(file.read_bytes())
    for name in FIXTURES:
        require(digest(fixtures / name) == pins["files"][name], f"Changed example input {name}")
    release = RELEASES["4.1.3"]
    require(release["source"]["sha256"] == pins["archive_sha256"], "Source archive mismatch")
    expected = {"cygwin": pins["reference_runtime_sha256"], "linux": release["linux"]["executable_sha256"]}
    sha = digest(engine)
    require(sha in expected.values(), "Supply the recorded 4.1.3 example build or pinned Linux executable")
    return dict(executable_sha256=sha, profile=next(k for k, v in expected.items() if v == sha),
                sources=release["source"], fixtures={k: pins["files"][k] for k in FIXTURES})


def scores(root, name, column_masks):
    """Apply deterministic gaps by 1-based example sample number, after checking both IDs."""
    rows = [s.split() for s in (root / name).read_text().splitlines()]
    require(len(rows) == 501 and rows[0][:2] == ["FID", "IID"], f"Unexpected sample count in {name}")
    for i, row in enumerate(rows[1:], 1):
        require(row[:2] == [str(i)] * 2 and "NA" not in row, f"Unexpected sample {i} in {name}")
        for field, interval in column_masks.items():
            if i % interval == 0:
                row[rows[0].index(field)] = "NA"
    lines(root / name, rows)


def check_counts(root, params):
    """Independently count nonmissing BED calls per trait before genotype imputation."""
    def table(name):
        return [row.split() for row in (root / name).read_text().splitlines()]

    pheno, covar = table("phenotype.txt")[1:], table("covariates.txt")[1:]
    samples = [{i for i, row in enumerate(pheno) if row[j] != "NA" and "NA" not in covar[i]}
               for j in (2, 3)]
    if params["missing"] == "complete":
        samples = [samples[0] & samples[1]] * 2
    roster = sorted(f"{i+1}_{i+1}" for i in set.union(*samples))
    bed, bim = (root / "example_3chr.bed").read_bytes(), table("example_3chr.bim")
    require(bed[:3] == b"\x6c\x1b\x01" and len(bed) == 3 + 125 * len(bim), "Expected SNP-major BED")
    first = params["allele_order"] == "first"
    dosage = (0, None, 1, 2) if first else (2, None, 1, 0)
    kept = []
    for trait, eligible in zip(TRAITS, samples):
        label = f"{params['name']} {trait}"
        require(table(trait + ".loco")[0] == ["FID_IID", *roster], f"Unexpected LOCO roster in {label}")
        expected = {}
        for j, (_, marker, _, _, a1, a2) in enumerate(bim):
            calls = [dosage[(bed[3 + j * 125 + i // 4] >> (2 * (i % 4))) & 3] for i in eligible]
            n, ac = len(calls) - calls.count(None), sum(x for x in calls if x is not None)
            if min(ac, 2 * n - ac) >= params["min_mac"]:
                expected[marker] = (n, ac / (2 * n), [a1, a2] if first else [a2, a1])
        result = table(trait + ".regenie")[1:]
        require([row[2] for row in result] == list(expected), f"Wrong markers after MAC filter in {label}")
        for row in result:
            n, freq, alleles = expected[row[2]]
            require(int(row[6]) == n and abs(float(row[5]) - freq) <= 5.01e-7 and row[3:5] == alleles,
                    f"Wrong called N, A1FREQ or allele order in {label} {row[2]}")
        kept.append(set(expected))
    if params["name"] == "masked":
        require(kept[0] != kept[1], "Expected trait-specific MAC filtering")


def make_case(out, name, fixtures, engine, env):
    root = out / name
    root.mkdir()
    masked, strict, rint = name == "masked", name == "strict", name == "rint"
    for filename in FIXTURES:
        shutil.copyfile(fixtures / filename, root / filename)
    if name != "full":
        scores(root, "phenotype.txt", {"Y1": 7, "Y2": 11})
        scores(root, "covariates.txt", {"V2": 23})

    # Use the original genotypes for fitting in all cases. The step-2 reader always
    # uses example_3chr, whose BED alone is changed in the masked case.
    if masked:
        for ext in ("bed", "bim", "fam"):
            shutil.copyfile(fixtures / ("example_3chr." + ext), root / ("train." + ext))
        bed = root / "example_3chr.bed"
        bed.write_bytes(mask_calls(bed.read_bytes()))
    params = dict(name=name, missing="complete" if strict else "per-trait", rint=rint,
                  allele_order="first" if masked else "last", min_mac=50 if masked else 1)
    common = ["--phenoFile", "phenotype.txt", "--phenoColList", "Y1,Y2",
              "--covarFile", "covariates.txt", "--covarColList", "V1,V2,V3",
              "--bsize", "100", "--threads", "1", "--seed", "17"]
    if strict:
        common.append("--strict")
    if rint:
        common.append("--apply-rint")
    if masked:
        common.append("--ref-first")
    commands = []

    def invoke(args):
        commands.append(args)
        run = subprocess.run([str(engine), *args], cwd=root, env=env, timeout=180,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if run.returncode:
            raise RuntimeError(f"{name} step {args[1]} exited {run.returncode}. "
                               + run.stdout.decode(errors="replace")[-900:])

    invoke(["--step", "1", "--bed", "train" if masked else "example_3chr", *common,
            "--cv", "5", "--lowmem", "--lowmem-prefix", "lowmem", "--use-relative-path", "--out", "fit"])
    predictions = [line.split() for line in (root / "fit_pred.list").read_text().splitlines()]
    require(len(predictions) == 2 and [row[0] for row in predictions] == list(TRAITS),
            f"Unexpected prediction order in {name}")
    for trait, filename in predictions:
        require(Path(filename).parent == Path('.'), "Expected local prediction files")
        shutil.copyfile(root / filename, root / (trait + ".loco"))
    lines(root / "predictions.list", [(trait, trait + ".loco") for trait in TRAITS])
    invoke(["--step", "2", "--bed", "example_3chr", *common, "--minMAC", str(params["min_mac"]),
            "--pred", "predictions.list", "--out", "assoc"])
    published = [*FIXTURES, "predictions.list"]
    rows = {}
    for trait in TRAITS:
        file = root / (trait + ".regenie")
        shutil.copyfile(root / f"assoc_{trait}.regenie", file)
        data = file.read_text().splitlines()
        require(len(data) > 1, f"No test results for {name} {trait}")
        rows[trait] = len(data) - 1
        published.extend((trait + ".loco", file.name))
    check_counts(root, params)
    params.update(rows=rows, commands=commands, sha256={k: digest(root / k) for k in published})
    print(name, rows, flush=True)
    return params


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--fixtures", type=Path,
                        default=Path(__file__).resolve().parents[3] / "src/test/resources/regenie")
    config = parser.parse_args()
    exe, dest = config.exe.resolve(), config.output.resolve()
    info = inputs(config.fixtures, exe)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
               LC_ALL="C", TMPDIR=".", TMP=".", TEMP=".")
    dest.mkdir()
    version = subprocess.run([str(exe), "--version"], cwd=dest, env=env, capture_output=True, timeout=30)
    require(version.returncode == 0 and version.stdout.strip() == b"v4.1.3", "Check REGENIE 4.1.3 and runtime dependencies")
    write_json(dest / "runtime.json", info)
    cases = [make_case(dest, name, config.fixtures, exe, env) for name in SCENARIOS]
    require(digest(exe) == info["executable_sha256"], "Runtime changed during comparison")
    write_json(dest / "cases.json", cases)


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. {exc}. Supply missing executable and checked examples, then use a new directory.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Inspect the inputs, runtime and outputs. Retry in a new directory.", file=sys.stderr)
        sys.exit(2)
