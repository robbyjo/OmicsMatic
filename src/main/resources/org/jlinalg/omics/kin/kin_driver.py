"""Run the specified original KIN modules and audit their actual inputs and outputs."""
import csv
import hashlib
import importlib
import importlib.util
from importlib import metadata
import itertools
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import traceback

SOURCE = "730066c8d5da174692c5fc66b7a276147e3a705f"
SOURCE_HASHES = {
    "KIN": {
        "__main__.py": "20a74bae4a44b732417db4704fc1acb7edecc835be2d82b056ecf2a1bba4a9ae",
        "hmm_scripts/hmm_functions.py": "53ce517e5fdbed1f86483009a86c55029b5f29c3ad89a9b57b6fad866d6e4da3",
        "hmm_scripts/constants.py": "6e1ead7a50633a7e507d5d5a9aec3a1fa6343c421051995c166ba412f5db6a71",
        "hmm_scripts/helpers.py": "cb6609c7f5f7753a088b3536be3251260738ad5029a337e24dd7c1fb4db3f9d9"
    },
    "KINgaroo": {
        "__main__.py": "fe1c37e65a029a30e7c651aedc02242a83cd3685cd3c11ad7b58b3c54d2b6291",
        "KINgaroo_scripts/helpers.py": "7120db151d800354a7d814707e0b0d09f3bd1482274dfc2ac80eef83d9d9b6c4",
        "KINgaroo_scripts/constants.py": "635f044ca2afe8bea0d1b07908eb6a5ef501bb7e6149e649950076dbbcf7ca1a",
        "KINgaroo_scripts/input_preparation_functions.py": "80eaf670431381c53f70d9cc66db6b7d8c0eb72fc22bd273baf080d292564744",
        "KINgaroo_scripts/hbd_hmm_functions.py": "cc7072ecb0bfff89c2f7c7582fca94afd8c8ac3f0efa6d8f804a8a7e281134cd"
    }
}
MODELS = ("un", "deg5", "deg4", "deg3", "gr", "hsib", "avu", "sib", "pc", "id")
MATRICES = ("input_diffs_hmm.csv", "input_total_hmm.csv", "input_hbd_hmm_diffs.csv", "input_hbd_hmm_total.csv")


class Unavailable(Exception):
    """A required, recoverable input or runtime component is absent."""


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def readable(path):
    if not path.is_file() or not os.access(str(path), os.R_OK):
        raise Unavailable("Cannot read " + str(path))
    return path


def source_record(module, options, stage):
    packages = ["numpy", "pandas", "scipy", "numba"]
    binaries = []
    if module == "KINgaroo":
        packages.extend(["pysam", "pybedtools"])
        binaries.append("samtools")
        if float(options["contamination"]) == 1:
            binaries.append("bcftools")
    versions = {}
    try:
        for package in [module] + packages:
            versions[package] = metadata.version(package)
        importlib.import_module(module + ".__main__")
    except (ImportError, metadata.PackageNotFoundError, OSError) as error:
        raise Unavailable("Original Python package/dependency could not be loaded: " + str(error)) from error
    spec = importlib.util.find_spec(module)
    if not spec or not spec.submodule_search_locations:
        raise Unavailable("Cannot locate the installed " + module + " package")
    prefix = Path(next(iter(spec.submodule_search_locations)))
    hashes = {}
    for file in SOURCE_HASHES[module]:
        actual = readable(prefix / file).read_bytes().replace(b"\r\n", b"\n")
        hashes[file] = hashlib.sha256(actual).hexdigest()
    executables = {}
    for program in binaries:
        loc = shutil.which(program)
        if not loc:
            raise Unavailable(program + " is required by this operation. Install it in the KINgaroo environment or place it on PATH.")
        executable = Path(loc).resolve()
        executables[program] = {"path": str(executable), "sha256": digest(executable)}
    info = {"source_commit": SOURCE, "module": module, "module_sha256_lf": hashes,
            "package_versions": versions, "python": sys.executable, "python_version": sys.version,
            "external_tools": executables, "python_hash_seed": os.environ.get("PYTHONHASHSEED"),
            "byte_matches_reference_modules": hashes == SOURCE_HASHES[module]}
    dump(stage / "runtime.json", info)
    if versions[module] != "0.1.0" or not info["byte_matches_reference_modules"]:
        raise Unavailable("This adapter expects the documented original " + module + " scientific modules. "
                          "Install the packages from Git commit " + SOURCE + " using its pypackage directories.")
    return info


def targets(path, preparing):
    labels = [s.strip() for s in readable(path).read_text(encoding="utf-8").splitlines()]
    if len(labels) < 3:
        raise ValueError("KIN's pairwise matrix implementation needs at least three distinct samples.")
    if len(set(labels)) != len(labels):
        raise ValueError("Duplicate target names produce ambiguous sample pairs")
    for name in labels:
        if (not name or name in (".", "..") or name != name.strip("['']") or "_._" in name
                or any(k in name for k in ("/", "\\", "\x00", "\t", "\n", "\r"))):
            raise ValueError("Target name cannot be represented by original KIN file and pair names: " + repr(name))
        if preparing and (any(c.isspace() for c in name) or name.startswith("-")):
            raise ValueError("KINgaroo tokenizes BAM filenames on whitespace and option prefixes: " + repr(name))
    return labels


def count_windows(path, width):
    counts = [0] * width
    windows = 0
    with readable(path).open(encoding="utf-8") as stream:
        for row in stream:
            row = row.split("#", 1)[0].strip()
            if not row:
                continue
            cells = row.split(",")
            if len(cells) != width:
                raise ValueError("Expected {} target-pair columns in {}, found {} at data row {}."
                                 .format(width, path.name, len(cells), windows+1))
            for i, value in enumerate(cells):
                counts[i] += float(value) > 0
            windows += 1
    if windows == 0:
        raise ValueError("The prepared overlap matrix is empty")
    return windows, counts


def infer_inputs(options):
    base = Path(options["input"])
    roh = Path(options.get("roh-dir", str(base)))
    selected = {n: base / n for n in ("target_samples.txt", "interval.txt", *MATRICES[:2])}
    names = targets(selected["target_samples.txt"], False)
    interval = int(readable(selected["interval.txt"]).read_text().strip())
    if interval not in (1000000, 10000000):
        raise ValueError("Original transition matrices require interval.txt to contain 1000000 or 10000000")
    pairs = list(itertools.combinations(names, 2))
    windows, counts = count_windows(selected["input_total_hmm.csv"], len(pairs))
    eligible = {sample for pair, count in zip(pairs, counts) if count > 10 for sample in pair}
    if eligible:
        selected[MATRICES[3]] = base / MATRICES[3]
        for sample in sorted(eligible):
            name = "hbd_results/pw_" + sample + ".csv"
            selected["roh:" + name] = roh / name
    if "p0" not in options:
        selected["hmm_parameters/p_0.txt"] = base / "hmm_parameters/p_0.txt"
    argv = ["-I", str(base), "-O", "."]
    if "roh-dir" in options:
        argv.extend(["-r", str(roh)])
    return selected, names, argv, (pairs, counts, windows)


def sidecars(path, kind):
    if kind == "bam":
        candidates = [Path(str(path) + suffix) for suffix in (".bai", ".csi")]
        candidates += [path.with_suffix(suffix) for suffix in (".bai", ".csi")]
    else:
        candidates = [Path(str(path) + suffix) for suffix in (".tbi", ".csi")]
    indexes = [p for p in candidates if p.is_file()]
    if not indexes:
        raise Unavailable("Missing index for " + str(path) + ". Prepare its " +
                          ("BAM index or choose --sort-index 1." if kind == "bam" else "tabix/CSI VCF index."))
    return indexes


def stage_copy(source, dest):
    # Upstream reads the BAM/VCF bytes and may generate adjacent indexes. Its output paths
    # are in our private working directory; source files and existing indexes stay separate.
    readable(source)
    try:
        os.symlink(str(source), str(dest))
    except OSError:
        try:
            os.link(str(source), str(dest))
        except OSError:
            shutil.copyfile(str(source), str(dest))


def prepare_inputs(options, work):
    staging = work / "inputs"
    staging.mkdir()
    (staging / "bams").mkdir()
    selected = {"targets": Path(options["targets"]), "bed": Path(options["bed"])}
    names = targets(selected["targets"], True)
    planned = {"targets": "targets.txt", "bed": "sites.bed"}
    sort = int(options.get("sort-index", 1))
    for sample in names:
        path = Path(options["bam-dir"]) / (sample + ".bam")
        readable(path)
        selected["BAM:" + sample] = path
        planned["BAM:" + sample] = "bams/" + path.name
        if not sort:
            for index in sidecars(path, "bam"):
                key = "index:" + index.name
                selected[key], planned[key] = index, "bams/" + index.name
    args = ["-bam", "../inputs/bams", "-bed", "../inputs/sites.bed", "-T", "../inputs/targets.txt",
            "-cnt", options["contamination"]]
    if "estimates" in options:
        selected["estimates"] = Path(options["estimates"])
        planned["estimates"] = "estimates.tsv"
        args += ["-cest", "../inputs/estimates.tsv"]
    if "noisy-windows" in options:
        selected["noisy-windows"] = Path(options["noisy-windows"])
        planned["noisy-windows"] = "noisy.txt"
        args += ["-n", "../inputs/noisy.txt"]
    if float(options["contamination"]) == 1:
        for field in ("target-id", "contaminant-id"):
            if any(c.isspace() or c == "," for c in options[field]) or options[field].startswith("-"):
                raise ValueError("Original bcftools sample selection requires one ID without commas or whitespace for --" + field)
        vcf = Path(options["divergence-vcf"])
        readable(vcf)
        selected["divergence-vcf"], planned["divergence-vcf"] = vcf, "divergence.vcf.gz"
        for index in sidecars(vcf, "vcf"):
            key = "vcf-index:" + index.suffix
            selected[key], planned[key] = index, "divergence.vcf.gz" + index.suffix
        args += ["-d", "../inputs/divergence.vcf.gz", "-tar", options["target-id"], "-cont", options["contaminant-id"]]
    for key, name in planned.items():
        stage_copy(selected[key], staging / name)
    return selected, names, args, None


def completed_file(path, allow_empty=False):
    if not path.is_file() or (not allow_empty and path.stat().st_size == 0):
        raise ValueError("Original execution omitted or truncated " + str(path))


def infer_audit(results, state, work, warnings):
    pairs, counts, windows = state
    for name in ("KIN_results.csv", "IBDadded.csv", "relatable_allLikelihoods_fil0.csv"):
        completed_file(results / name)
    expected = ["_._".join(pair) for pair in pairs]
    with (results / "KIN_results.csv").open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        if not {"Pair", "Relatedness", "Log Likelihood Ratio", "k0", "k1", "k2"}.issubset(rows.fieldnames or []):
            raise ValueError("Original KIN result table lacks the relationship and IBD fields")
        if [r["Pair"] for r in rows] != expected:
            raise ValueError("Original KIN result table did not return all requested pairs in target order")
    insufficient = nonfinite = 0
    with (work / "pair-status.tsv").open("w", newline="", encoding="utf-8") as f:
        rows = csv.writer(f, delimiter="\t", lineterminator="\n")
        rows.writerow(["pair", "positive_overlap_windows", "finite_model_likelihoods", "status"])
        for pair, covered in zip(expected, counts):
            likelihood = results / "likfiles" / (pair + ".csv")
            completed_file(likelihood)
            scores = [float(v) for v in likelihood.read_text().split()]
            if len(scores) != len(MODELS):
                raise ValueError("Original KIN likelihood vector has the wrong number of model scores for " + pair)
            for directory in ("gammafiles", "resfiles"):
                for model in MODELS:
                    completed_file(results / directory / ("pw_" + pair) / ("rel_" + model + ".csv"))
            finite = sum(math.isfinite(x) for x in scores)
            if covered <= 10:
                if not all(x == -math.inf for x in scores):
                    raise ValueError("Unexpected likelihoods for an insufficient-overlap pair")
                status = "INSUFFICIENT_OVERLAP"
                insufficient += 1
            elif finite != len(MODELS):
                status = "NONFINITE_MODEL_SCORES"
                nonfinite += 1
            else:
                status = "FITTED"
            rows.writerow([pair, covered, finite, status])
    if insufficient:
        warnings.append("{} pair(s) have at most ten positive-overlap windows. The original emits ten -Inf likelihoods and "
                        "-9 state/posterior sentinels. The classification printed for these rows is uninformative. "
                        "See pair-status.tsv and obtain additional overlapping data before interpreting them.".format(insufficient))
    if nonfinite:
        warnings.append("{} pair(s) have nonfinite model scores despite enough overlapping windows. "
                        "Inspect the model files and input diversity estimates in pair-status.tsv before interpreting classifications.".format(nonfinite))
    return {"target_pairs": len(pairs), "windows": windows, "insufficient_overlap_pairs": insufficient,
            "nonfinite_model_pairs": nonfinite, "models_per_pair": len(MODELS)}


def prepare_audit(results, names, options, work, warnings):
    for name in (*MATRICES, "chrm_list.csv", "interval.txt", "target_samples.txt", "hmm_parameters/p_0.txt",
                 "hmm_parameters/p_2.txt", "hmm_parameters/p_all.csv", "hmm_parameters/identical_p_all.csv",
                 "overlap.csv", "identical_overlap.csv"):
        completed_file(results / name)
    for name in ("filtered_windows.txt", "goodpairs.csv", "goodlibraries.csv"):
        completed_file(results / name, allow_empty=True)
    if targets(results / "target_samples.txt", False) != names:
        raise ValueError("Original preparation target list differs from the requested samples")
    windows, overlap = count_windows(results / MATRICES[1], len(names)*(len(names)-1)//2)
    p0 = (results / "hmm_parameters/p_0.txt").read_text().strip()
    if not math.isfinite(float(p0)) or not 0 < float(p0) < 1:
        warnings.append("The original estimated p0 is {}. Inspect goodpairs.csv, overlap.csv and the cohort's informative "
                        "windows. For an independently justified p0, supply --p0 to each applicable stage.".format(p0))
    missing_roh = 0
    if int(options.get("roh", 1)) == 1:
        with (work / "hbd-status.tsv").open("w", encoding="utf-8", newline="") as f:
            out = csv.writer(f, delimiter="\t", lineterminator="\n")
            out.writerow(["target", "windows", "original_g_noin_9", "nonfinite_g_noin"])
            for name in names:
                file = results / "hbd_results" / ("pw_" + name + ".csv")
                completed_file(file)
                completed_file(results / "hbd_results" / "likelihoods" / ("pw_" + name + ".txt"))
                count = sentinel = nonfinite = 0
                with file.open(encoding="utf-8", newline="") as table:
                    for row in csv.DictReader(table):
                        g = float(row["g_noin"])
                        count += 1
                        sentinel += g == 9
                        nonfinite += not math.isfinite(g)
                if count != windows:
                    raise ValueError("Incomplete ROH results for " + name)
                if sentinel + nonfinite == count:
                    missing_roh += 1
                out.writerow([name, count, sentinel, nonfinite])
        if missing_roh:
            warnings.append("{} target(s) have no usable ROH probability (g_noin=9 or nonfinite throughout). "
                            "Inspect hbd-status.tsv and coverage before interpreting ROH.".format(missing_roh))
    else:
        warnings.append("ROH estimation was disabled. Supply --roh-dir with a compatible preparation root containing "
                        "hbd_results/pw_<sample>.csv for samples in pairs with more than ten positive-overlap windows.")
    return {"targets": len(names), "positive_overlap_pairs": sum(n>0 for n in overlap),
            "windows": windows, "estimated_p0": p0, "roh_samples_without_usable_probabilities": missing_roh}


def run(op, options, stage):
    work, results = Path.cwd(), Path.cwd() / "results"
    module = "KIN" if op == "infer" else "KINgaroo"
    # Prefix the supplied Python installation's own external tools without resolving away a venv symlink.
    os.environ["PATH"] = str(Path(sys.executable).absolute().parent) + os.pathsep + os.environ.get("PATH", "")
    source_record(module, options, stage)
    if op == "infer":
        base = Path(options["input"])
        seeds = {key: digest(readable(base/key)) for key in ("target_samples.txt", "interval.txt", "input_total_hmm.csv")}
        selected, names, arguments, state = infer_inputs(options)
    else:
        seeds = {"targets": digest(readable(Path(options["targets"])))}
        selected, names, arguments, state = prepare_inputs(options, work)
    hashes = {key: {"path": str(path), "sha256": digest(readable(path))} for key, path in selected.items()}
    if any(hashes[key]["sha256"] != sha for key, sha in seeds.items()):
        raise ValueError("An input changed while selecting the requested sample/pair files")
    dump(stage / "input-sha256.json", hashes)
    flags = {"p0": "-p", "cores": "-c", "threshold": "-t", "interval": "-i", "chromosomes": "-N",
             "sort-index": "-s", "roh": "-r"}
    for key, flag in flags.items():
        if key in options:
            arguments.extend([flag, options[key]])
    results.mkdir()
    command = [sys.executable, "-B", "-m", module, *arguments]
    dump(stage / "invocation.json", {"argv": command, "cwd": "results/", "original_commit": SOURCE})
    status = subprocess.run(command, cwd=str(results)).returncode
    if status:
        raise ValueError("Original {} exited {}. Check runtime.log for its error; validate numeric matrices, sample names, "
                         "autosomal contig names, overlap and supplied preprocessing options.".format(module, status))
    warnings = []
    if op == "prepare":
        with (stage / "runtime.log").open(encoding="utf-8", errors="replace") as runtime_log:
            if any("In contamination correction step we detect" in line for line in runtime_log):
                warnings.append("Original contamination correction removed comparison data because coverage or "
                                "contamination estimates were unsuitable. Inspect runtime.log, hmm_parameters/p_all.csv, "
                                "hmm_parameters/identical_p_all.csv and the supplied per-sample percentages.")
    summary = infer_audit(results, state, work, warnings) if op == "infer" else prepare_audit(results, names, options, work, warnings)
    for key, path in selected.items():
        if not path.is_file() or digest(path) != hashes[key]["sha256"]:
            raise ValueError("Input changed during original execution: " + str(path))
    summary.update({"completed": True, "upstream_exit": status, "scientific_inputs_reverified": len(hashes)})
    dump(work / "stage-summary.json", summary)
    if warnings:
        (stage / "WARNINGS.md").write_text("".join("WARNING. " + w + "\n" for w in warnings), encoding="utf-8")


def main():
    op, config, dest = sys.argv[1:]
    stage = Path(dest)
    try:
        run(op, json.loads(Path(config).read_text(encoding="utf-8")), stage)
    except Exception as error:
        traceback.print_exc()
        missing = isinstance(error, Unavailable)
        action = ("Provide the missing readable files or install the documented KIN runtime if permitted."
                  if missing else "Inspect runtime.log and the scientific inputs.")
        warning = ("SKIP3. " if missing else "FAIL2. ") + str(error) + "\n" + action + " Retry in a new directory.\n"
        (stage / "WARNINGS.md").write_text(warning, encoding="utf-8")
        return 3 if missing else 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
