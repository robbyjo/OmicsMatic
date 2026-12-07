"""Compare BEAST 2.6.0 primate traces with a direct execution and the release's published expectations."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

CASES = {"testBSPNoClock": "TreePriorTest.java", "testUCRelaxedClockLogNormal": "ClockModelTest.java"}
TAXA = {"human", "chimp", "bonobo", "gorilla", "orangutan", "siamang"}


def read_trace(folder, step):
    paths = list(folder.rglob("*.log"))
    # OmicsMatic also writes a process transcript. A trace starts with BEAST's Sample header.
    candidates = []
    for path in paths:
        with path.open(encoding="utf-8") as stream:
            first = next((s.strip() for s in stream if s.strip() and not s.startswith("#")), "")
        if first.split("\t")[0] == "Sample":
            candidates.append(path)
    if len(candidates) != 1:
        raise ValueError(f"Expected one original parameter trace in {folder}, found {candidates}")
    with candidates[0].open() as source:
        reader = csv.reader((s for s in source if s.strip() and not s.startswith("#")), delimiter="\t")
        names = next(reader)
        while names and not names[-1].strip():
            names.pop()
        values = []
        for record in reader:
            if len(record) > len(names) and all(not x.strip() for x in record[len(names):]):
                record = record[:len(names)]
            if len(record) != len(names):
                raise ValueError("Incomplete trace row")
            row = tuple(map(float, record))
            if not all(map(math.isfinite, row)):
                raise ValueError("Non-finite value in the primate trace")
            values.append(row)
    if len(names) != len(set(names)) or [r[0] for r in values] != list(range(0, 10_000_001, step)):
        raise ValueError("Original trace does not cover the declared chain")
    return names, values, candidates[0]


def expectations(refs, case):
    lines = (refs / CASES[case]).read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if re.search(r"case\s+\d+:", line) and case + ".xml" in line)
    result = {}
    pattern = r'^\s*addExpIntoList\(expList,\s*"([^"]+)",\s*([^,]+),\s*([^)]*)\);'
    for line in lines[start + 1:]:
        if "break;" in line:
            break
        match = re.match(pattern, line)
        if match:
            name, mean, se = match.groups()
            result[name] = (float(mean), float(se))
    if not result:
        raise ValueError("Source expectations unavailable for " + case)
    return result


def statistic(x):
    n = len(x)
    mean = math.fsum(x) / n
    z = [v - mean for v in x]
    variance = math.fsum(v * v for v in z) / n
    if variance <= 0:
        raise ValueError("Constant parameter in the primate source's expectation list")
    integral = variance
    previous = 0.0
    for lag in range(1, min(2000, n - 1)):
        cov = math.fsum(a * b for a, b in zip(z, z[lag:])) / (n - lag)
        if lag % 2 == 0:
            if previous + cov <= 0:
                break
            integral += 2 * (previous + cov)
        previous = cov
    return mean, math.sqrt(integral / n), n * variance / integral


def summarize(case, refs, direct, independent, packaged=None):
    xml = ET.parse(refs / (case + ".xml")).getroot()
    sequences = list(xml.iter("sequence"))
    if {s.get("taxon") for s in sequences} != TAXA or any(len(s.get("value", "") or (s.text or "").strip()) != 768 for s in sequences):
        raise ValueError("Unexpected primate alignment")
    run = xml.find("run")
    if run.get("chainLength") != "10000000":
        raise ValueError("Model differs from the release's original chain")
    step = int(next(n for n in run.iter("logger") if n.get("fileName")).get("logEvery"))
    targets = expectations(refs, case)
    profiles = {}
    for seed, path in [(128, direct), (129, independent)]:
        columns, trace, file = read_trace(path, step)
        measurements = {}
        for key, (expected, source_se) in targets.items():
            i = columns.index(key)
            vals = [row[i] for row in trace if row[0] >= 1_000_000]
            mean, se, ess = statistic(vals)
            threshold = 2 * (se + source_se)
            measurements[key] = dict(mean=mean, mcse=se, ess=ess, published_mean=expected, published_mcse=source_se,
                                     within_source_tolerance=abs(mean - expected) <= threshold, ess_above_100=ess > 100)
        profiles[str(seed)] = dict(trace_sha256=hashlib.sha256(file.read_bytes()).hexdigest(), means=measurements,
                                  estimates_within_source_tolerance=sum(m["within_source_tolerance"] for m in measurements.values()),
                                  effective_sizes_above_100=sum(m["ess_above_100"] for m in measurements.values()))
        if seed == 128:
            original_cols, original_trace = columns, trace
    result = dict(taxa=sorted(TAXA), sites=768, final_state=10_000_000, log_every=step,
                  sampled_rows=len(original_trace), retained_rows=9_000_000 // step + 1,
                  expected_parameters=len(targets), numeric_columns=len(original_cols) - 1, direct_runs=profiles)
    if packaged:
        cols, rows, file = read_trace(packaged, step)
        if cols != original_cols or rows != original_trace:
            raise ValueError(f"Packaged {case} trace differs from same-seed direct result")
        result.update(packaged_trace_values_compared=len(rows)*(len(cols)-1), all_packaged_trace_values_identical=True,
                      packaged_trace_sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "direct", "independent", "report"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--packaged", type=Path)
    p.add_argument("--jar", type=Path)
    a = p.parse_args()
    if bool(a.jar) != bool(a.packaged):
        p.error("Supply --packaged and --jar together")
    out = dict(release="2.6.0", upstream_seed=128, independent_seed=129, burn_in_states=1_000_000,
               source_tolerance="abs(observed mean - published mean) <= 2 * (observed MCSE + published MCSE)",
               cases={c:summarize(c,a.refs,a.direct/c,a.independent/c,a.packaged/c if a.packaged else None) for c in CASES})
    if a.jar:
        with a.jar.open("rb") as f:
            out["jar_sha256"] = hashlib.file_digest(f,"sha256").hexdigest()
    a.report.write_bytes((json.dumps(out,indent=2)+"\n").encode())
    print({k:{seed:(r["estimates_within_source_tolerance"],v["expected_parameters"]) for seed,r in v["direct_runs"].items()}
           for k,v in out["cases"].items()})
