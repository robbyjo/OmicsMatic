"""Run classic GERMLINE on the released Hazleton panels at prespecified settings."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import subprocess

from study_inputs import sha


SETTINGS = {
    "default": ("haplotype", 1, 0),
    "genotype": ("genotype", 1, 0),
    "genotype-1-1": ("genotype", 1, 1),
    "genotype-5-5": ("genotype", 5, 5),
    "genotype-10-10": ("genotype", 10, 10),
}
BINARY = "e916edb0150c7fbabf197d2ab0da4b97e20e5dfc66076836a706ee2a8bebc7e0"


def records(path):
    counts = Counter()
    with path.open() as src:
        for line in src:
            cols = line.split()
            if len(cols) != 15 or cols[11] not in ("cM", "MB"):
                raise ValueError("Unexpected classic GERMLINE record in " + str(path))
            row = (*cols[:5], int(cols[5]), int(cols[6]), *cols[7:9], int(cols[9]), float(cols[10]),
                   cols[11], *(int(x) for x in cols[12:]))
            counts[row] += 1
    return counts


def execute(args, profile, setting, engine):
    extension, hom, het = SETTINGS[setting]
    panel = args.inputs / profile
    dest = args.output / profile / setting
    ped, genetic_map = panel / "input.ped", panel / "input.map"
    dest.mkdir(parents=True, exist_ok=True)
    if engine == "direct":
        prefix = dest / "direct"
        command = [args.germline, "-silent", "-bits", "128", "-min_m", "3", "-err_hom", str(hom),
                   "-err_het", str(het)]
        if extension == "genotype":
            command.append("-g_extend")
        command.extend(["-input", ped, genetic_map, "-output", prefix])
        match = prefix.with_suffix(".match")
    else:
        command = ["java", "-Xmx768m", "-jar", args.jar, "germline-ibd", engine, "--ped", ped,
                   "--map", genetic_map, "--bits", "128", "--min-length", "3",
                   "--err-hom", str(hom), "--err-het", str(het), "--extension", extension,
                   "--out", dest / engine]
        if engine == "original":
            command.extend(["--germline", args.germline])
        match = dest / engine / "segments.match"
    with (dest / (engine + ".console")).open("xb") as output:
        run = subprocess.run(command, stdin=subprocess.DEVNULL, stdout=output, stderr=subprocess.STDOUT,
                             timeout=600)
    if engine == "direct":
        log = (dest / "direct.log").read_text()
        total = re.search(r"Total IBD segments:\s+(\d+)", log)
        if run.returncode != 1 or not total or "Total runtime (sec)" not in log:
            raise RuntimeError("Classic GERMLINE did not finish: " + str(dest))
    elif run.returncode != 0:
        raise RuntimeError("Packaged engine failed: " + str(dest / engine))
    calls = records(match)
    if engine == "direct" and int(total.group(1)) != sum(calls.values()):
        raise ValueError("Inconsistent upstream log and match file")
    return calls, sha(match)


def evaluate(job):
    args, profile, setting = job
    direct_path = args.direct / profile / setting / "direct.match" if args.direct else None
    if direct_path:
        baseline, direct_sha = records(direct_path), sha(direct_path)
    else:
        baseline, direct_sha = execute(args, profile, setting, "direct")
    result = dict(profile=profile, setting=setting, bits=128, min_length=3,
                  extension=SETTINGS[setting][0], err_hom=SETTINGS[setting][1], err_het=SETTINGS[setting][2],
                  rows=sum(baseline.values()), output_sha256={"direct": direct_sha}, differences={})
    if args.jar:
        for engine in ("original", "call"):
            called, fingerprint = execute(args, profile, setting, engine)
            result["output_sha256"][engine] = fingerprint
            result["differences"][engine] = {"missing": sum((baseline - called).values()),
                                             "extra": sum((called - baseline).values())}
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "germline", "output"):
        p.add_argument(name, type=lambda n: Path(n).resolve())
    for name in ("jar", "direct"):
        p.add_argument("--" + name, type=lambda n: Path(n).resolve())
    a = p.parse_args()
    if sha(a.germline) != BINARY:
        raise ValueError("Classic upstream executable differs from the verified 1.5.3 reference build")
    a.output.mkdir()
    manifest = a.inputs / "STUDY-INPUTS.json"
    panels = json.loads(manifest.read_bytes())["profiles"]
    for name, row in panels.items():
        for file, label in (("input.ped", "ped_sha256"), ("input.map", "map_sha256")):
            if sha(a.inputs / name / file) != row[label]:
                raise ValueError("Changed study input: " + name + "/" + file)
    jobs = [(a, profile, setting) for profile in sorted(panels) for setting in SETTINGS]
    with ThreadPoolExecutor(max_workers=3) as workers:
        runs = list(workers.map(evaluate, jobs))
    report = dict(status="DISCREPANCY" if any(any(any(d.values()) for d in r["differences"].values())
                                             for r in runs) else "PASS",
                  input_manifest_sha256=sha(manifest), g1_sha256=BINARY,
                  jar_sha256=sha(a.jar) if a.jar else None, runs=runs)
    with (a.output / "RUNS.json").open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")
    print([(r["profile"], r["setting"], r["rows"]) for r in runs])
