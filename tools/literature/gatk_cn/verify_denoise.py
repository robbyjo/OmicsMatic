# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the GATK 4.7.0.0 DenoiseReadCounts integration grid using public controls.

Python 3.11+. Run --inputs NEW --fetch to obtain and verify the five inputs.
For a comparison add --jar JAR --out NEW and either --gatk470 LOCAL_JAR
or --reference DIR with 96 upstream outputs. Example pair names are
tsv_plain_none_default.s.tsv and tsv_plain_none_default.d.tsv. Direct
runs put those files under NEW/reference for independent replay.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request


VERSION = "4.7.0.0"
BASE = f"broadinstitute/gatk/{VERSION}/src/test/resources/"
CONTROLS = ("https://raw.githubusercontent.com/" + BASE +
            "org/broadinstitute/hellbender/tools/copynumber/")
PANELS = "https://media.githubusercontent.com/media/" + BASE + "large/cnv_somatic_workflows_test_files/"
SAMPLE = "denoise-read-counts-wgs-read-counts-HCC1143_BL-n1-chr20-downsampled-deduplicated"
PINS = {
    "tsv": (CONTROLS, SAMPLE + ".tsv", 2207,
            "29864018447546726a8502627b761a3c00f238aec6437c09b2afe7aaf7e5fc91"),
    "hdf5": (CONTROLS, SAMPLE + ".hdf5", 15272,
             "af8f2fd904a0a515d9d4827f8a09a3c8d845ba6d44280d1fc21971d1600380ec"),
    "annot": (CONTROLS, "denoise-read-counts-wgs-annotated-intervals.tsv", 2450,
              "1b92a393bdee1879f3ca0c4697aaf742cdd70bec6e5b01f621a799351a91d942"),
    "nogc": (PANELS, "wgs-no-gc.pon.hdf5", 28472,
             "b916357182a024e126b7754e41d134e67e26d6328538eee8865ac264c981ab04"),
    "dogc": (PANELS, "wgs-do-gc.pon.hdf5", 30248,
             "5a3578671c9b2e96e081e9a0dad3bd62c0769428ff17b37f2740a7838db58304"),
}
# GATK serializes copy ratios to six decimal places. Allow half a unit
# in the last place and a small double-precision guard.
TOL = 5.00001e-7


class Skip(Exception):
    pass


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inputs(folder, fetch=False):
    if fetch:
        check(not folder.exists(), "Supply a new directory for --fetch.")
        data = {}
        for base, name, size, expected in PINS.values():
            try:
                with urllib.request.urlopen(base + name, timeout=45) as stream:
                    raw = stream.read(size + 1)
            except OSError as error:
                raise Skip("Public control unavailable. Restore the pinned files or retry --fetch.") from error
            check(len(raw) == size and hashlib.sha256(raw).hexdigest() == expected,
                  "Check the size and release digest of " + name)
            data[name] = raw
        folder.mkdir(parents=True)
        for name, raw in data.items():
            with (folder / name).open("xb") as stream:
                stream.write(raw)
    paths = {}
    for key, (_, name, size, expected) in PINS.items():
        f = folder / name
        if not f.is_file():
            raise Skip("Restore " + name + " or use --fetch with a new input directory.")
        check(f.stat().st_size == size and sha(f) == expected, "Input mismatch for " + name)
        paths[key] = f
    return paths


def run(cmd, cwd, case):
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=240)
    log = (proc.stdout + proc.stderr).decode("utf-8", "replace")
    if proc.returncode and ("Cannot load the required HDF5 library" in log or
                            "UnsatisfiedLinkError" in log and "hdf5" in log.lower()):
        raise Skip("GATK HDF5 support unavailable. Run on a supported host or supply --reference DIR.")
    if proc.returncode == 3:
        raise Skip("Missing runtime or input for " + case + ". Check the analysis warnings.")
    check(proc.returncode == 0, f"{case} exited {proc.returncode}. Review tool output.\n{log[-1200:]}")


def parse(path):
    samples, keys, values = [], [], []
    header = False
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        cells = line.split("\t")
        if line.startswith("@") and not header:
            if cells[0] == "@RG":
                samples.extend(v[3:] for v in cells if v.startswith("SM:"))
        elif not header:
            check(cells == ["CONTIG", "START", "END", "LOG2_COPY_RATIO"],
                  "Unexpected output header in " + path.name)
            header = True
        else:
            contig, start, end, ratio = cells
            keys.append((contig, int(start), int(end)))
            values.append(float(ratio))
    check(header and samples == ["HCC1143 BL"], "Missing or changed sample identity in " + path.name)
    check(keys and len(keys) == len(set(keys)) and all(map(math.isfinite, values)),
          "Missing or repeated intervals or nonfinite values in " + path.name)
    return keys, values


def command(java, jar, files, key, dest, original):
    fmt, annot, panel, count = key
    case = "_".join(key)
    cmd = [java, "-Duser.language=en", "-Duser.country=US", "-XX:ActiveProcessorCount=1",
           "-Djava.io.tmpdir=" + str(dest), "-Xmx1024m", "-jar", jar]
    if original:
        cmd += ["DenoiseReadCounts", "-I", files[fmt], "--standardized-copy-ratios", case + ".s.tsv",
                "--denoised-copy-ratios", case + ".d.tsv"]
    else:
        cmd += ["gatk-tools", "--method", "denoise-read-counts", "--input", files[fmt],
                "--out", dest / case, "--no-log", "--no-config"]
    if annot == "annot":
        cmd += ["--annotated-intervals", files[annot]]
    if panel != "none":
        cmd += ["--count-panel-of-normals" if original else "--count-panel", files[panel]]
    if count != "default":
        cmd += ["--number-of-eigensamples", count]
    return cmd


def validate_grid(rows, key, result, source):
    fmt, annot, panel, count = key
    label = source + " " + "_".join(key)
    (first, std), (second, den) = result
    check(first == second, label + " changed output intervals")
    check((std == den) == (panel == "none" or count == "0"), label + " incorrect denoising identity")
    if fmt == "hdf5":
        check(result == rows["tsv", annot, panel, count], label + " disagrees with TSV input")
    if panel != "none" and annot == "annot":
        check(result == rows[fmt, "plain", panel, count], label + " used external annotations with a panel")
    if count != "default":
        default = rows[fmt, annot, panel, "default"]
        check(result[0] == default[0], label + " changed standardized data with component count")
        if panel == "none":
            check(result == default, label + " changed results without a panel")
    rows[key] = result


def verify(args, files):
    java = shutil.which(args.java)
    if not java or not args.jar.is_file():
        raise Skip("Supply Java and a built OmicsMatic JAR.")
    java = Path(java).resolve()
    root = args.out.resolve()
    check(not root.exists(), "Use a fresh --out directory.")
    native = root / "native"
    direct = args.gatk470 is not None
    reference = root / "reference" if direct else args.reference.resolve()
    pins = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf8"))
    jar_hash = pins["runtimes"][VERSION]["jar_sha256"]
    if direct:
        if not args.gatk470.is_file():
            raise Skip("Supply the official GATK 4.7.0.0 local JAR or --reference DIR.")
        check(sha(args.gatk470) == jar_hash, "Verify the official GATK 4.7.0.0 local JAR digest.")
    grid = list(itertools.product(("tsv", "hdf5"), ("plain", "annot"), ("none", "nogc", "dogc"),
                                  ("default", "0", "1", "10")))
    if not direct:
        for key in grid:
            for suffix in (".s.tsv", ".d.tsv"):
                name = "_".join(key) + suffix
                if not (reference / name).is_file():
                    raise Skip("Restore the GATK reference outputs including " + name)
    full = not direct and any(reference.glob("*.precision.txt"))
    before = sha(args.jar)
    native.mkdir(parents=True)
    if direct:
        reference.mkdir()
    results, refs, ours, hashes = {}, {}, {}, {}
    for key in grid:
        name = "_".join(key)
        if direct:
            run(command(java, args.gatk470.resolve(), files, key, reference, True), reference, name)
        pair = [reference / (name + ext) for ext in (".s.tsv", ".d.tsv")]
        hashes.update({p.name: sha(p) for p in pair})
        expected = [parse(p) for p in pair]
        validate_grid(refs, key, expected, "GATK")
        run(command(java, args.jar.resolve(), files, key, native, False), native, name)
        output = [native / name / p for p in ("sample.standardizedCR.tsv", "sample.denoisedCR.tsv")]
        actual = [parse(p) for p in output]
        validate_grid(ours, key, actual, "Java")
        errors = []
        for (coords, values), (observed, calculated) in zip(expected, actual, strict=True):
            check(coords == observed, name + " differs in coordinates or order")
            for site, a, b in zip(coords, values, calculated, strict=True):
                check(abs(a - b) <= TOL, f"{name} at {site} has GATK {a} and Java {b}")
                errors.append(abs(a - b))
        results[name] = dict(intervals=len(expected[0][0]), values=len(errors),
                             max_abs_error=max(errors), native_sha256=[sha(p) for p in output])
        if full:
            raw = reference / (name + ".precision.txt")
            check(raw.is_file(), "Incomplete unrounded results. Restore " + raw.name)
            hashes[raw.name] = sha(raw)
            values = [float(x) for x in raw.read_text(encoding="utf8").splitlines()]
            observed = [v for _, ratios in actual for v in ratios]
            check(len(values) == len(observed) and all(map(math.isfinite, values)),
                  "Incomplete or nonfinite unrounded result in " + raw.name)
            delta = max(abs(a-b) for a, b in zip(values, observed, strict=True))
            check(delta <= 1e-12, name + " disagrees with the unrounded GATK result")
            results[name]["unrounded_max_abs_error"] = delta
    check(len(results) == 48 and len(hashes) == (144 if full else 96), "Incomplete integration grid")
    check(all(sha(reference / f) == value for f, value in hashes.items()), "Reference output changed.")
    check(before == sha(args.jar) and (not direct or sha(args.gatk470) == jar_hash), "A JAR changed.")
    inputs(args.inputs.resolve())
    report = dict(status="PASS", version=VERSION, source="direct" if direct else "supplied",
                  input_sha256={f.name: sha(f) for f in files.values()}, reference_sha256=hashes,
                  cases=results, comparisons=len(results), absolute_tolerance=TOL,
                  max_abs_error=max(v["max_abs_error"] for v in results.values()),
                  values=sum(v["values"] for v in results.values()), verified_gatk_sha256=jar_hash if direct else None)
    if full:
        report["unrounded_max_abs_error"] = max(v["unrounded_max_abs_error"] for v in results.values())
        report["unrounded_tolerance"] = 1e-12
    with (root / "comparison.json").open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--out", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--gatk470", type=Path)
    group.add_argument("--reference", type=Path)
    args = parser.parse_args()
    comparing = any((args.jar, args.out, args.gatk470, args.reference))
    if comparing and not (args.jar and args.out and (args.gatk470 or args.reference)):
        parser.exit(2, "FAIL2. Use --jar and --out with --gatk470 or --reference.\n")
    try:
        files = inputs(args.inputs.resolve(), args.fetch)
        if comparing:
            verify(args, files)
            print("PASS. Verified 48 standardized and denoised result pairs.")
        else:
            print("PASS. Verified five public inputs only.")
    except Skip as error:
        parser.exit(3, f"SKIP3. {error}\n")
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        parser.exit(2, f"FAIL2. {error}\n")


if __name__ == "__main__":
    main()
