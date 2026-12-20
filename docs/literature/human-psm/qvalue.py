#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Cross-check human P032 spectrum-level target/decoy sensitivity against Pyteomics."""
import argparse
from collections import Counter, defaultdict
import csv
import importlib.util
from importlib.metadata import version
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import tempfile
from xml.etree import ElementTree as ET

import sys

try:
    import numpy as np
    from pyteomics import auxiliary
except ImportError as exc:
    print(f"SKIP3. Install numpy==2.4.2 and pyteomics==5.0.2 if allowed, or skip this check. {exc}", file=sys.stderr)
    raise SystemExit(3) from exc


spec = importlib.util.spec_from_file_location("p032_counts", Path(__file__).with_name("verify.py"))
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
require = base.require
base.RUN_COLUMNS = ("run state assay replicate spectra kept rejected decoy mixed contaminant "
                    "above_q shared residual_over_0_001 unestimable").split()
SCORES = ("probability", "hyperscore", "expect")
CUTOFF = .01


def read_matches(folder, layout):
    matches, fields = [], Counter()
    for run in sorted(layout.values()):
        path = folder / f"interact-{run}.pep.xml"
        with path.open("rb") as inp:
            for _, node in ET.iterparse(inp):
                if node.tag != base.NS + "spectrum_query":
                    continue
                hit, = node.findall(base.NS + "search_result/" + base.NS + "search_hit")
                status, probability, accessions = base.spectrum(hit)
                if status == "decoy":
                    names = [hit.get("protein")] + [v.get("protein") for v in hit.findall(base.NS+"alternative_protein")]
                    if any(k.startswith("rev_contam_") for k in names):
                        status = "contaminant"
                scores = {v.get("name"): float(v.get("value")) for v in hit.findall(base.NS+"search_score")}
                fields.update(scores.keys())
                residual = float(node.get("precursor_neutral_mass")) - float(hit.get("calc_neutral_pep_mass")) - float(hit.get("massdiff"))
                matches.append((run, node.get("spectrum"), status or "target", accessions, abs(residual) > .001,
                                (probability, scores["hyperscore"], scores["expect"])))
                node.clear()
    require(len(matches) == 174196 and fields["hyperscore"] == fields["expect"] == len(matches), "Incomplete sources")
    return matches, fields


def reference(matches, score, scope, correction):
    field = SCORES.index(score)
    inputs = defaultdict(list)
    for run, _, status, _, _, scores in matches:
        if status in ("target", "decoy"):
            inputs[run if scope == "run" else "pooled"].append((scores[field], status == "decoy"))
    curves, pools = {}, {}
    for pool in sorted(inputs):
        x = np.array([p[0] for p in inputs[pool]], dtype=np.float64)
        rev = np.array([p[1] for p in inputs[pool]], dtype=bool)
        require(rev.any() and not rev.all(), "Unexpected one-sided P032 scores")
        plus = int(correction == "plus-one")
        # Pass the complete observed PSM population, without a preliminary score filter.
        with np.errstate(divide="ignore"):
            answer = auxiliary.qvalues(x, key=x, is_decoy=rev, reverse=score != "expect",
                                       correction=plus, ratio=1, formula=1, remove_decoy=False, full_output=False)
        require(len(answer) == len(x), "Reference dropped observations")
        estimates = {}
        for level, value in zip(answer["score"], answer["q"]):
            require(estimates.setdefault(level, value) == value, "Tied PSM estimates differ")
        counts = Counter(inputs[pool])
        t = d = kept = 0
        boundary = None
        for level in sorted(estimates, reverse=score != "expect"):
            nt, nd = counts[level, False], counts[level, True]
            t, d = t + nt, d + nd
            q = estimates[level]
            curves[pool, level] = (nt, nd, t, d, (d + plus) / t if t else None, q)
            if q <= CUTOFF and nt:
                kept += nt
                boundary = float(level)
        pools[pool] = (t, d, len(estimates), kept, boundary, "OK" if kept else "NO_RESULT")
    return curves, pools


def numeric(text, value, name):
    require(text == "NA" if value is None else float(text) == value, f"{name} differs from reference")


def rows(file):
    with file.open(encoding="utf-8", newline="") as inp:
        yield from csv.DictReader(inp, delimiter="\t", quoting=csv.QUOTE_NONE)


def check(target, matches, source, layout, score, scope, correction):
    require(json.loads((target / "analysis-status.json").read_text())["status"] == "completed", "Incomplete run")
    curves, pools = reference(matches, score, scope, correction)
    levels, seen = set(), set()
    for r in rows(target / "curve.tsv"):
        key = (r["pool"], float(r["score"]))
        require(key in curves and key not in levels, "Unexpected or duplicate tier")
        levels.add(key)
        for name, expected in zip(("targets", "decoys", "cumulative_targets", "cumulative_decoys", "fdr", "q"), curves[key]):
            numeric(r[name], expected, name)
    require(len(levels) == len(curves), "Missing tiers")
    for r in rows(target / "pools.tsv"):
        p = r["pool"]
        require(p not in seen and p in pools and r["status"] == pools[p][-1], "Unexpected pool")
        seen.add(p)
        for name, value in zip(("targets", "decoys", "tiers", "accepted_targets", "boundary_score"), pools[p]):
            numeric(r[name], value, name)
    require(len(seen) == len(pools), "Missing pools")
    totals = {run: Counter() for run in layout.values()}
    lookup = {(v[0], v[1]): v for v in matches}
    require(len(lookup) == len(matches), "Repeated raw spectrum")
    counts = defaultdict(lambda: [0, 0, 0])
    for row in rows(target / "spectra.tsv"):
        run, _, flag, accessions, large, scores = lookup.pop((row["run"], row["spectrum"]))
        pool = run if scope == "run" else "pooled"
        level = scores[SCORES.index(score)]
        require(row["pool"] == pool, "Wrong score family")
        numeric(row["score"], level, "score")
        q = curves[pool, level][-1] if flag in ("target", "decoy") else None
        numeric(row["q"], q, "spectrum q")
        if flag == "target":
            flag = "kept" if q <= CUTOFF else "above_q"
        require(row["decision"] == flag, "Different PSM admission")
        tally = totals[run]
        tally["spectra"] += 1
        tally["residual_over_0_001"] += large
        tally[flag] += 1
        if flag == "kept":
            tally["shared"] += len(accessions) > 1
            for j, accession in enumerate(accessions):
                vector = counts[run, accession]
                vector[0] += j == 0
                vector[1] += len(accessions) == 1
                vector[2] += 1
    require(not lookup, "Missing PSM decisions")
    profile = base.verify_profile(target, source, counts, totals, layout)
    profile.update(pools=pools, tiers=len(curves), eligible=sum(v[0]+v[1] for v in pools.values()))
    for name in ("spectra.tsv", "pools.tsv", "curve.tsv", "provenance.tsv"):
        profile["files_sha256"][name] = base.sha(target / name)
    return profile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("inputs", "jar", "java", "out"):
        parser.add_argument("--"+option, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Supply a new JSON report path")
    if version("pyteomics") != "5.0.2" or np.__version__ != "2.4.2":
        raise FileNotFoundError("Restore numpy==2.4.2 and pyteomics==5.0.2 or skip verification")
    args.inputs = args.inputs.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    base.check_files(args.inputs)
    source = base.source_counts(args.inputs)
    design, other = (base.design(args.inputs / file) for file in base.DESIGNS)
    require(design == other, "Different designs")
    data, fields = read_matches(args.inputs, design)
    result = dict(jar_sha256=base.sha(args.jar), inputs_sha256=base.sha(Path(__file__).with_name("sources.json")),
                  matches=len(data), score_fields=fields, pyteomics=version("pyteomics"), numpy=np.__version__,
                  cutoff=CUTOFF, profiles={}, search_execution="SKIPPED")
    with tempfile.TemporaryDirectory(prefix="observed-psm-") as root:
        published = Path(root) / "published.tsv"
        published.write_bytes(base.as_tsv(source))
        for score, scope, correction in product(SCORES, ("pooled", "run"), ("plus-one", "none")):
            name = "/".join((score, scope, correction))
            with tempfile.TemporaryDirectory(dir=root) as run:
                out = Path(run) / "results"
                command = [args.java, "-Xmx2g", "-jar", args.jar, "human-psm", "qvalue",
                           "--design", args.inputs / base.DESIGNS[0], "--check-design", args.inputs / base.DESIGNS[1],
                           "--reports", args.inputs, "--published", published, "--score", score, "--scope", scope,
                           "--correction", correction, "--max-q", str(CUTOFF), "--out", out]
                p = subprocess.run(command, cwd=run, text=True, capture_output=True, timeout=480)
                require(p.returncode == 0, f"{name} {p.stdout} {p.stderr}")
                report = check(out, data, source, design, score, scope, correction)
                result["profiles"][name] = report
                print(name, report["retained"], report["tiers"],
                      [report["assignment_metrics"][key]["unordered_matches"] for key in base.ASSIGNMENTS], flush=True)
    base.check_files(args.inputs)
    require(base.sha(args.jar) == result["jar_sha256"], "Package changed")
    result["status"] = "PASS"
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. Check original reports, JAR, Java and permissions. {exc}", file=sys.stderr)
        raise SystemExit(3) from exc
    except (ValueError, KeyError, IndexError, OSError, subprocess.TimeoutExpired, ET.ParseError) as exc:
        print(f"FAIL2. Check score fields, digests and destination. Use a fresh report path. {exc}", file=sys.stderr)
        raise SystemExit(2) from exc
