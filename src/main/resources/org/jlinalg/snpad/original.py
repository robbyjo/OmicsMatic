"""Execute an authenticated local build of snpAD 0.3.11 without modifying its source."""
import csv
import gzip
import hashlib
import heapq
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


class Missing(Exception):
    pass


READ = re.compile(rb"[ACGT]:[+-]:(?:[0-9]{1,3})")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path, join=False, fit=False):
    previous = None
    with path.open("rb") as stream:
        for number, line in enumerate(stream, 1):
            if not line.endswith(b"\n") or not line.strip():
                raise ValueError(f"Blank or unterminated source line {number} in {path.name}")
            fields = line.split()
            if len(fields) < 3 or fields[2] not in (b"A", b"C", b"G", b"T", b"N"):
                raise ValueError(f"Malformed site at line {number} in {path.name}")
            coord = int(fields[1])
            if not 0 < coord < 2**31 - 1:
                raise ValueError("Site coordinate is outside the upstream integer range")
            if join and (len(fields) < 4 or line.rstrip(b"\r\n") != line.rstrip()):
                raise ValueError("The upstream join requires read-bearing rows without trailing whitespace")
            tokens = fields[3:]
            if fit and tokens and tokens[0] in (b"A", b"C", b"G", b"T"):
                if len(tokens) < 2 or not 0 <= float(tokens[1]) <= 1:
                    raise ValueError(f"Invalid optional alternative allele frequency at line {number}")
                tokens = tokens[2:]
            for token in tokens:
                if not READ.fullmatch(token) or int(token[4:]) > 255:
                    raise ValueError(f"Invalid base, strand or error class at line {number} in {path.name}")
            key = (fields[0], coord)
            if join and previous and (key[0] != previous[0] or coord <= previous[1]):
                raise ValueError("Join one strictly coordinate-sorted chromosome at a time")
            previous = key
            yield key, fields[2], len(tokens)


def site_stats(path, fit=False):
    count = reads = 0
    for unused, ref, depth in rows(path, fit=fit):
        if depth:
            count += 1
            reads += depth
    return count, reads


def check_errors(path):
    seen = set()
    with path.open() as handle:
        for row in handle:
            parts = row.split()
            if (len(parts) != 4 or not 0 <= int(parts[0]) <= 255 or parts[1] not in ("A","C","G","T")
                    or parts[2] not in ("A","C","G","T") or not 0 <= float(parts[3]) <= 1):
                raise ValueError("Malformed error matrix. Supply profile (0..255), base, observed base and probability (0..1).")
            key = int(parts[0]), parts[1], parts[2]
            if key in seen:
                raise ValueError("Duplicate error probability for the same profile and base pair")
            seen.add(key)
    if not seen:
        raise ValueError("The error profile is empty")
    return len(seen)


def check_join(paths):
    # heapq consumes one row per library at a time. Original C++ compares integer position only.
    previous = last_ref = None
    unique = 0
    for key, ref, depth in heapq.merge(*(rows(p, True) for p in paths)):
        if previous and previous[0] != key[0]:
            raise ValueError("All joined libraries must use the same chromosome")
        if key == previous and ref != last_ref:
            raise ValueError("Joined libraries disagree on a reference allele")
        unique += key != previous
        previous, last_ref = key, ref
    return unique


def execute(job):
    opt = job["options"]
    release = json.loads(Path(job["release"]).read_text())
    product = Path(job["products"])
    scratch = Path(job["scratch"])
    stage = Path(job["stage"])
    product.mkdir(exist_ok=True)
    tracked = {}
    warnings = []
    counts = {}

    def track(path):
        p = Path(path).absolute()
        if not p.is_file():
            raise Missing(f"Required file unavailable: {p}. Restore the specified input before retrying.")
        if p not in tracked:
            tracked[p] = sha(p)
        return p

    def plain(path):
        p = track(path)
        with p.open("rb") as fh:
            compressed = fh.read(2) == b"\x1f\x8b"
        if compressed:
            local = scratch / (str(len(tracked)) + "-" + hashlib.sha256(os.fsencode(p)).hexdigest())
            if not local.exists():
                with gzip.open(p, "rb") as inp, local.open("xb") as out:
                    shutil.copyfileobj(inp, out)
            return local
        return p

    def yes(name):
        return str(opt.get(name, "false")).lower() == "true"

    def flag(name, flagname):
        return [flagname] if yes(name) else []

    def value(name, flagname):
        return [flagname, str(opt[name])] if name in opt else []

    rt = Path(opt["runtime-dir"]).absolute()
    bindir = rt / "bin" if (rt / "bin").is_dir() else rt
    prefix = bindir.parent
    source = Path(opt.get("source", prefix / "source"))
    for rel, expected in release["files"].items():
        p = track(source / rel)
        if tracked[p] != expected:
            raise Missing(f"Unexpected source file {rel}. Restore the pinned snpAD 0.3.11 release.")
    manifest = track(prefix / "RUNTIME.json")
    rtdata = json.loads(manifest.read_text())
    if rtdata.get("archive_sha256") != release["archive_sha256"] or rtdata.get("release") != release["version"]:
        raise Missing("Install the pinned runtime using original_runtime.py and its verified release archive.")
    op = job["operation"]
    tool = {"prepare-original":"Bam2snpAD", "fit-original":"snpAD", "call-original":"snpADCall",
            "join-original":"snpADjoin"}[op]
    exe = track(bindir / tool)
    if tracked[exe] != rtdata.get("binary_sha256", {}).get(tool) or not os.access(exe, os.X_OK):
        raise Missing(f"Rebuild {tool} with the pinned installer; binary checksum or executable permission differs.")
    if tool != "snpADjoin":
        version = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=20)
        if version.returncode or version.stdout.strip() != "snpAD " + release["version"]:
            raise Missing(f"{tool} or a required dynamic library is unavailable; expected snpAD 0.3.11.")
    cmd = [exe]
    expected = None
    if op == "prepare-original":
        if ("region" in opt) == ("regions" in opt):
            raise ValueError("Select exactly one of --region or --regions")
        bam = track(opt["bam"])
        index = opt.get("index")
        if not index:
            options = [p for p in (Path(str(bam) + ".bai"), bam.with_suffix(".bai")) if p.is_file()]
            if not options:
                raise Missing("Supply --index or create the coordinate-sorted BAM index using samtools index.")
            if len(options) > 1 and sha(options[0]) != sha(options[1]):
                raise ValueError("Multiple different BAM indexes exist. Select the intended --index.")
            index = options[0]
        cmd += ["-i", track(index), "-f", plain(opt["reference"])]
        if "regions" in opt:
            cmd += ["-F", plain(opt["regions"])] + flag("bed", "-b") + flag("array", "-A")
        else:
            cmd += ["-r", opt["region"]]
        end = int(opt.get("profile-end-length", 15))
        offset = int(opt.get("offset", 0))
        if min(end, offset) < 0 or (end if yes("merge-ends") else end * 2) + offset > 255:
            raise ValueError("The chosen end length/offset exceeds the 256 upstream error profiles")
        for a, b in (("mapping-quality", "-Q"), ("base-quality", "-q"), ("profile-end-length", "-s"),
                     ("offset", "-o"), ("read-groups", "-R")):
            cmd += value(a, b)
        cmd += flag("merge-ends", "--merge_ends") + flag("no-paired", "-P") + [bam]
        output = product / "sites.snpAD"
    elif op == "join-original":
        table = track(opt["inputs"])
        with table.open(newline="") as f:
            records = csv.reader(f, delimiter="\t")
            if next(records, None) != ["input"]:
                raise ValueError("The join manifest must have a single input column")
            paths = []
            for row in records:
                if len(row) != 1 or not row[0]:
                    raise ValueError("Expected exactly one path per join manifest row")
                paths.append(plain(table.parent / row[0]))
        if len(paths) < 2 or len(set(paths)) != len(paths):
            raise ValueError("Supply at least two different library input files")
        expected = check_join(paths)
        cmd += paths
        output = product / "sites.snpAD"
    else:
        sites = plain(opt["input"])
        expected, reads = site_stats(sites, fit=op == "fit-original")
        if not expected:
            raise ValueError("The input contains no read-bearing positions to fit or call.")
        counts.update(input_sites=expected, observations=reads)
        if op == "fit-original":
            output = product / "fit.log"
            cmd += ["-o", product / "priors.txt"]
            if yes("no-repeat"):
                cmd += ["-R"]
                warnings.append("This single-pass fit writes priors only. The original does not re-estimate errors in --norepeat mode. Supply the original initial error profile for subsequent calling.")
            else:
                cmd += ["-O", product / "errors.txt"]
            if "initial-errors" in opt:
                errors = plain(opt["initial-errors"])
                check_errors(errors)
                cmd += ["-e", errors]
            for a, b in (("cpus", "-c"), ("prior-error", "-p"), ("max-genotype-frequency", "--max_gt_freq")):
                cmd += value(a,b)
            if yes("estimate-ref-bias"):
                cmd += ["-B", "--refbias_out", product / "ref-bias.txt"]
            cmd += flag("fast", "-F") + [sites]
        else:
            prior = plain(opt["priors"])
            prior_values = [float(v) for v in prior.read_text().strip().split(",")]
            if len(prior_values) != 10 or not all(math.isfinite(v) and 0 <= v <= 1 for v in prior_values):
                raise ValueError("Expected ten nonnegative finite genotype priors in source order")
            output = product / "calls.vcf"
            errors = plain(opt["errors"])
            check_errors(errors)
            cmd += ["-e", errors, "-p", prior]
            for a, b in (("name", "-N"), ("ref-bias", "-B"), ("set-zero-priors", "-Z")):
                cmd += value(a,b)
            cmd += flag("gl", "--gl") + flag("pplog", "--pplog") + [sites]
    with output.open("xb") as out:
        p = subprocess.run(cmd, stdout=out, cwd=scratch)
    if p.returncode:
        raise ValueError(f"{tool} exited {p.returncode}. See runtime.log for the original diagnostic.")
    if op in ("prepare-original", "join-original"):
        count, depth = site_stats(output)
        counts.update(output_sites=count, observations=depth)
        if expected is not None and expected != count:
            raise ValueError("The joined row count differs from the coordinate union of the inputs.")
        if not count:
            warnings.append("The original tool returned no read-bearing positions. Check the reference, interval, read-group and quality filters before fitting.")
    elif op == "call-original":
        count = 0
        with output.open() as vcf:
            for line in vcf:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) != 10:
                    raise ValueError("Malformed original VCF row")
                fields = dict(zip(cols[8].split(":"), cols[9].split(":")))
                if cols[5] == "9223372036854775808" or fields.get("GQ") == "9223372036854775808":
                    raise ValueError("Undefined original posterior quality (unsigned integer sentinel). Check error probabilities, priors, and coverage; these calls are unreportable.")
                count += 1
        if count != expected:
            raise ValueError("Original VCF site count differs from the read-bearing input count")
        counts["calls"] = count
    else:
        priors = [float(v) for v in (product / "priors.txt").read_text().strip().split(",")]
        if len(priors) != 10 or any(not math.isfinite(v) or v < 0 or v > 1 for v in priors):
            raise ValueError("Original fit did not produce ten finite genotype priors")
        if not yes("no-repeat"):
            counts["fitted_error_cells"] = check_errors(product / "errors.txt")
        if yes("estimate-ref-bias") and not math.isfinite(float((product / "ref-bias.txt").read_text())):
            raise ValueError("Original fit returned non-finite reference bias")
        if any(v == 0 for v in priors):
            warnings.append("The original fit returned one or more zero priors. Supply a justified --set-zero-priors value to call, or fit more informative sites.")
        counts["zero_priors"] = priors.count(0)
    if any(sha(path) != before for path, before in tracked.items()):
        raise ValueError("An input, library file, original program or source file changed during execution")
    result = {"operation": op, "version": release["version"], "binary_sha256": tracked[exe],
              "metrics": counts, "warnings": warnings,
              "inputs": [{"file": p.name, "sha256": h} for p,h in tracked.items() if source not in p.parents]}
    (stage / "original-result.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    request = json.loads(Path(sys.argv[1]).read_text())
    try:
        execute(request)
    except (Missing, OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        (Path(request["stage"]) / "runtime-error.txt").write_text(str(exc) + "\n")
        print(str(exc), file=sys.stderr)
        sys.exit(3 if isinstance(exc, Missing) else 2)
