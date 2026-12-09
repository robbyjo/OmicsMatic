"""Compare the released and packaged classic GERMLINE callers on known discordances."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import itertools
import json
from pathlib import Path
import re
import subprocess

from ceu_classic_metrics import examine, marker_map, ped_alleles
from ceu_discordance import BITS, PROFILES, checksum


SETTINGS = {
    "haplotype-exact": ("haplotype", 0, 0), "haplotype-one": ("haplotype", 1, 0),
    "haplotype-two": ("haplotype", 2, 0), "haplotype-ten": ("haplotype", 10, 0),
    "genotype-exact": ("genotype", 0, 0), "genotype-two": ("genotype", 0, 2),
    "genotype-ten": ("genotype", 0, 10), "genotype-ten-both": ("genotype", 10, 10)}
ORIGINAL_SHA256 = "e916edb0150c7fbabf197d2ab0da4b97e20e5dfc66076836a706ee2a8bebc7e0"


def invoke(command, log, expected_code):
    with log.open("xb") as stream:
        executed = subprocess.run([str(v) for v in command], stdout=stream, stderr=subprocess.STDOUT, timeout=300)
    if executed.returncode != expected_code:
        raise RuntimeError(f"Unexpected exit {executed.returncode}. Inspect {log}")


def run(args):
    args.output.mkdir()
    metadata = json.loads((args.panels / "inputs.json").read_bytes())
    map_file = args.panels / "chr22.map"
    if checksum(args.germline) != ORIGINAL_SHA256 or checksum(map_file) != metadata["map_sha256"]:
        raise ValueError("Unexpected release executable or marker map")
    coords, markers = marker_map(map_file)
    if len(coords) != metadata["markers"]:
        raise ValueError("Marker count differs from the prepared panel")
    samples = {}
    for profile in PROFILES:
        ped = args.panels / (profile + ".ped")
        if checksum(ped) != metadata["profiles"][profile]["ped_sha256"]:
            raise ValueError("Unexpected PED digest: " + profile)
        samples[profile] = ped_alleles(ped, len(markers))
    jar_hash = checksum(args.jar) if args.jar else None

    def compare(job):
        profile, label = job
        extension, hom, het = SETTINGS[label]
        stage = args.output / (profile + "_" + label)
        stage.mkdir()
        ped = args.panels / (profile + ".ped")
        prefix = stage / "direct"
        cmd = [args.germline, "-input", ped, map_file, "-output", prefix, "-min_m", 1,
               "-bits", BITS, "-err_hom", hom, "-err_het", het]
        if extension == "genotype":
            cmd.append("-g_extend")
        invoke(cmd, stage / "direct.console", 1)
        reported = re.search(r"Total IBD segments:\s+(\d+)", prefix.with_suffix(".log").read_text())
        paths = {"direct": prefix.with_suffix(".match")}
        if args.jar:
            for op in ("call", "original"):
                dest = stage / op
                command = [args.java, "-Xmx512m", "-jar", args.jar, "germline-ibd", op,
                           "--ped", ped, "--map", map_file, "--min-length", 1, "--bits", BITS,
                           "--err-hom", hom, "--err-het", het, "--extension", extension, "--out", dest]
                if op == "original":
                    command += ["--germline", args.germline]
                invoke(command, stage / (op + ".console"), 0)
                paths[op] = dest / "segments.match"
        checks = {}
        expected = None
        for name, path in paths.items():
            calls, check = examine(path, samples[profile], coords, markers, metadata["known_copied_tract"], hom, het)
            if expected is None:
                expected = calls
                if not reported or int(reported.group(1)) != check["rows"]:
                    raise ValueError("Release completion count differs from its match file")
            elif expected != calls:
                raise ValueError(f"{profile} {label} {name}: differences in the 15-field multiset "
                                 f"{list((expected - calls).items())[:1]} {list((calls - expected).items())[:1]}")
            checks[name] = check
        return profile + "_" + label, checks

    with ThreadPoolExecutor(max_workers=2) as pool:
        profiles = dict(pool.map(compare, itertools.product(PROFILES, SETTINGS)))
    if checksum(args.germline) != ORIGINAL_SHA256 or (args.jar and checksum(args.jar) != jar_hash):
        raise ValueError("Runtime changed during validation")
    return {"status": "PASS", "package_sha256": jar_hash, "original_sha256": ORIGINAL_SHA256,
            "scripts": {name: checksum(Path(__file__).with_name(name)) for name in
                        ("ceu_discordance.py", "ceu_classic_metrics.py", "ceu_classic_validate.py")},
            "inputs": metadata, "settings": SETTINGS, "comparisons": profiles}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("panels", "germline", "output", "report"):
        parser.add_argument("--" + key, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--jar", type=lambda s: Path(s).resolve())
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    result = run(args)
    with args.report.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
