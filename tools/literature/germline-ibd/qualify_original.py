"""Validate classic GERMLINE on the published 10-person chromosome 22 panel."""
import argparse
from bisect import bisect_left
from collections import Counter
import hashlib
import json
from pathlib import Path
import struct
import subprocess

from install_original import ARCHIVE_SHA, BINARY_SHA, MEMBERS

# Slice size, minimum length, hom/het errors, extension type, haploid flag, map.
PROFILES = {
    "published": (50, 1, 2, 0, "haplotype", False, "observed"),
    "default": (128, 3, 1, 0, "haplotype", False, "observed"),
    "genotype-ten-errors": (128, 3, 10, 10, "genotype", False, "observed"),
    "genotype-no-errors": (128, 3, 0, 0, "genotype", False, "observed"),
    "haploid": (128, 3, 1, 0, "haplotype", True, "observed"),
    "none": (128, 1000, 1, 0, "haplotype", False, "observed"),
    "zero-map": (50, 1, 2, 0, "haplotype", False, "zero"),
    "positive-map": (50, 1, 2, 0, "haplotype", False, "positive"),
    "sparse-map": (50, 1, 2, 0, "haplotype", False, "sparse"),
    "mixed-map": (50, 1, 2, 0, "haplotype", False, "mixed"),
}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def f32(n):
    return struct.unpack("f", struct.pack("f", float(n)))[0]


def maps(source, stage):
    records = [line.split() for line in source.read_text().splitlines()]
    paths = {"observed": source}
    for name in ("zero", "positive", "sparse", "mixed"):
        path = stage / (name + ".map")
        with path.open("x") as out:
            for i, (chrom, snp, cm, bp) in enumerate(records):
                if name == "zero":
                    cm = "0"
                elif name == "positive":
                    cm = str(1 + i * 0.01)
                elif name == "sparse":
                    cm = "3" if i == 20000 else "0"
                elif i < len(records) // 2:
                    cm = "0"
                out.write(" ".join([chrom, snp, cm, bp]) + "\n")
        paths[name] = path
    return paths


def coordinates(path):
    rows = [line.split() for line in path.read_text().splitlines()]
    bp = [int(r[3]) for r in rows]
    cm = [f32(r[2]) for r in rows]
    positive = [i for i, value in enumerate(cm) if value > 0]
    positive_bp = [bp[i] for i in positive]

    def resolved(i):
        if cm[i] > 0:
            return cm[i]
        right = bisect_left(positive_bp, bp[i])
        nearby = positive[max(0, right - 1):right + 1]
        if not nearby:
            return None
        j = min(nearby, key=lambda k: (abs(bp[k] - bp[i]), -bp[k]))
        return cm[j] if abs(bp[j] - bp[i]) < 100000 else None

    return {r[1]: (i, bp[i], resolved(i)) for i, r in enumerate(rows)}


def rows(path):
    return [tuple(line.split()) for line in path.read_text().splitlines()]


def check_coordinates(calls, mapping):
    units = Counter()
    padded = 0
    worst = 0.
    for f in calls:
        if len(f) != 15 or f[4] != "22":
            raise ValueError("Unexpected original record")
        left, bp1, cm1 = mapping[f[7]]
        right, bp2, cm2 = mapping[f[8]]
        if (bp1, bp2) != tuple(map(int, f[5:7])):
            raise ValueError("Physical endpoints disagree with marker names")
        extra = int(f[9]) - (right - left + 1)
        if extra:
            if extra < 0 or right != len(mapping) - 1:
                raise ValueError("Unexpected counted-marker discrepancy")
            padded += 1
        unit = "MB" if cm1 is None or cm2 is None else "cM"
        distance = f32(f32(bp2-bp1) / 1000000.) if unit == "MB" else f32(cm2-cm1)
        error = abs(float(f[10]) - distance)
        if f[11] != unit or error > .000501:
            raise ValueError("Incorrect unit or rounded length: " + repr(f))
        worst = max(worst, error)
        units[unit] += 1
    return dict(units=dict(units), max_rounding_error=worst, padded_terminal_marker_counts=padded)


def execute(args):
    args.stage.mkdir()
    refs = {Path(n).name: digest(args.refs / Path(n).name) for n in MEMBERS}
    if refs != {Path(n).name: d for n, d in MEMBERS.items()} or digest(args.germline) != BINARY_SHA:
        raise ValueError("The source genotypes, expected calls or executable differ from the release")
    jar = digest(args.jar) if args.jar else None
    paths = maps(args.refs / "CEU.22.map", args.stage)
    positions = {k: coordinates(v) for k, v in paths.items()}
    ped = args.refs / "CEU.22.ped"
    results = {}
    for label, (bits, length, hom, het, extension, haploid, map_name) in PROFILES.items():
        root = args.stage / label
        root.mkdir()
        mp = paths[map_name]
        direct = [str(args.germline), "-silent", "-bits", str(bits), "-min_m", str(length),
                  "-err_hom", str(hom), "-err_het", str(het),
                  "-h_extend" if extension == "haplotype" else "-g_extend"]
        if haploid:
            direct.append("-haploid")
        direct += ["-input", str(ped), str(mp), "-output", "segments"]
        with (root / "runtime.log").open("xb") as log:
            upstream = subprocess.run(direct, cwd=root, stdout=log, stderr=subprocess.STDOUT, timeout=300)
        if upstream.returncode != 1:
            raise RuntimeError("Original release failed: " + label)
        raw = root / "segments.match"
        lines = rows(raw)
        result = dict(segments=len(lines), direct_sha256=digest(raw), direct_exit=upstream.returncode,
                      map_check=check_coordinates(lines, positions[map_name]))
        results[label] = result
        if label == "published" and result["direct_sha256"] != refs["expected.match"]:
            raise ValueError("Published fixture differs")
        if args.jar:
            for command in ("original", "call"):
                dest = root / command
                cli = ["java", "-Xmx650m", "-jar", str(args.jar), "germline-ibd", command,
                       "--bits", str(bits), "--min-length", str(length), "--err-hom", str(hom), "--err-het", str(het),
                       "--extension", extension, "--haploid", str(haploid).lower(), "--ped", str(ped),
                       "--map", str(mp), "--out", str(dest)]
                if command == "original":
                    cli += ["--germline", str(args.germline)]
                with (root / (command + ".log")).open("xb") as log:
                    subprocess.run(cli, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=300)
                observed = rows(dest / "segments.match")
                if rows(dest / "segments.tsv")[1:] != observed or Counter(lines) != Counter(observed):
                    raise ValueError("Reported fields differ: " + label + "/" + command)
                result[command] = dict(sha256=digest(dest / "segments.match"), rows=len(observed), all_15_fields_equal=True)
                if command == "original" and result[command]["sha256"] != result["direct_sha256"]:
                    raise ValueError("Original adapter changed raw bytes")
    if args.jar and digest(args.jar) != jar:
        raise ValueError("Package changed during execution")
    with args.out.open("x") as out:
        json.dump(dict(status="PASS", release="1.5.3", archive_sha256=ARCHIVE_SHA, g1_sha256=BINARY_SHA,
                       jar_sha256=jar, reference_sha256=refs, profiles=results,
                       map_profile_sha256={k: digest(v) for k, v in paths.items()}), out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("refs", "germline", "stage", "out", "jar"):
        p.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=key != "jar")
    execute(p.parse_args())
