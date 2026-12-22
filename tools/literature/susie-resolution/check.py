#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare susie-tools resolution with base R and R038 Extended Data Fig. 6."""

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError
from urllib.request import urlopen
from zipfile import ZipFile, BadZipFile


BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/"
MEMBERS = "41586_2025_9720_MOESM4_ESM.gz"
FIGURE = "41586_2025_9720_MOESM13_ESM.zip"
FILES = {
    MEMBERS: (20316675, "aefab9d3fb6c0b19d0916eedb9f2dcd296ce5b8213a1033d22c56a3c34e46e40"),
    FIGURE: (851448, "a97364203b8a9210ec7f64d156300f78a72c0a50080454a4c477545597a848a2"),
}


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as stream:
        for buf in iter(lambda: stream.read(1048576), b""):
            h.update(buf)
    return h.hexdigest()


def sources(args):
    location = args.source_dir or args.out
    for filename, (size, digest) in FILES.items():
        path = location / filename
        if not args.source_dir:
            with urlopen(BASE + filename, timeout=150) as response:
                payload = response.read(size + 1)
            check(len(payload) == size and hashlib.sha256(payload).hexdigest() == digest,
                  f"Download changed for {filename}")
            with path.open("xb") as handle:
                handle.write(payload)
        check(path.stat().st_size == size and sha(path) == digest, f"Check original bytes for {filename}")
    return location / MEMBERS, location / FIGURE


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def panel(archive, letter):
    # Files with an underscore before the letter contain unrelated annotation data.
    name = f"2025-01-00892B-sf6/Ext_Figure6{letter}.csv"
    with io.TextIOWrapper(archive.open(name), encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def check_quantiles(path, archive):
    rows = table(path)
    values = {(r["Set"], r["variant_loci"], float(r["quantile"])): float(r["pip"]) for r in rows}
    check(len(rows) == len(values) == 5886, "Expected six complete PIP quantile series")
    max_error = {}
    for letter, paper, data in (("a", "HRC+UK10K", "UK10K"), ("b", "TOPMed", "TOPMed")):
        observed = panel(archive, letter)
        check(len(observed) == 1962, f"Check panel {letter} length")
        for x, y in ((paper, data), ("WGS", "WGS")):
            errors = []
            seen = set()
            for r in observed:
                key = y, r["variant_loci"], float(r["quantile"])
                check(key not in seen, f"Duplicate quantile in panel {letter}")
                seen.add(key)
                errors.append(abs(values[key] - float(r[x])))
            check(all(d <= 2e-13 for d in errors), f"Check panel {letter} quantiles for {x}")
            max_error[letter + "_" + x] = max(errors)
    return max_error


def check_sets(path, archive):
    sets = table(path)
    lead_ids = len({r["loci"] for r in sets})
    traits = len({r["trait"] for r in sets})
    panel_loci = len({(r["Set"], r["trait"], r["loci"]) for r in sets})
    check((lead_ids, panel_loci, traits) == (31957, 35496, 34), "Check distinct lead IDs versus panel-specific loci")
    sizes, spans = Counter(), Counter()
    groups, missing = Counter(), Counter()
    for r in sets:
        name = r["Set"]
        base = ("HRC+UK10K" if name == "UK10K" else name, r["trait"], r["loci"], r["variant_loci"])
        if r["status"] == "NO_CS":
            missing[name] += 1
            check(r["size_group"] == r["span_group_kb"] == "NA", "Missing set assigned to a real bin")
            # Panel c counts the one placeholder row. Keep this convention out of the Java results.
            sizes[base + ("1",)] += 1
        else:
            check(r["status"] == "OK", "Unknown set state")
            groups[name, r["variant_loci"]] += 1
            sizes[base + (r["size_group"],)] += 1
            spans[base + (r["span_group_kb"],)] += 1
    counts = {key: [groups[key, "Common"], groups[key, "Rare"]] for key in missing}
    check(counts == {"UK10K": [23783, 3785], "TOPMed": [24475, 4617], "WGS": [25011, 5048]},
          "Check caption set counts")
    check(missing == {"UK10K": 317, "TOPMed": 282, "WGS": 355}, "Check no-set counts")
    for letter, bins, col in (("c", sizes, "CS_group"), ("d", spans, "Dist_group")):
        # No component ID in the figure data. Keep all repeated bins at the same lead.
        expected = Counter((r["Set"], r["trait"], r["loci"], r["variant_loci"], r[col])
                           for r in panel(archive, letter))
        check(bins == expected, f"Mismatch in panel {letter} by trait, lead or group")
    return dict(lead_ids=lead_ids, panel_loci=panel_loci, traits=traits, rows_c=sum(sizes.values()), rows_d=sum(spans.values()), common_rare=counts,
                no_cs=dict(missing), records=sets)


def check_summary(dest, sets):
    summary = table(dest / "summary.tsv")
    bins = table(dest / "distribution.tsv")
    check(len(summary) == 6 and len(bins) == 66, "Missing stratum or bin")
    check(len({(r["Set"], r["variant_loci"], r["measure"], r["bin"]) for r in bins}) == 66,
          "Duplicate distribution row")
    check(len({(r["Set"], r["variant_loci"]) for r in summary}) == 6, "Duplicate summary")
    medians = {(r["Set"], r["variant_loci"]): float(r["pip"]) for r in table(dest / "quantiles.tsv")
               if float(r["quantile"]) == 0.5}
    for group in summary:
        key = group["Set"], group["variant_loci"]

        def same(r):
            return (r["Set"], r["variant_loci"]) == key

        records = [r for r in sets if same(r)]
        real = [r for r in records if r["status"] == "OK"]
        expected = dict(loci=len({(r["trait"], r["loci"]) for r in records}), sets=len(real),
                        no_cs=len(records) - len(real), members=sum(int(r["members"]) for r in real),
                        singletons=sum(r["members"] == "1" for r in real),
                        multiple_at_same_position=sum(r["span_bp"] == "0" and int(r["members"]) > 1 for r in real))
        check(all(int(group[k]) == v for k, v in expected.items()), f"Check {key} summary")
        check(float(group["median_pip"]) == medians[key], f"Check median for {key}")
        for axis, col in (("members", "size_group"), ("span_kb", "span_group_kb")):
            totals = Counter(r[col] for r in real)
            subset = [r for r in bins if same(r) and r["measure"] == axis]
            check(sum(int(r["count"]) for r in subset) == len(real), f"Check denominator for {key}")
            for r in subset:
                n = totals[r["bin"]]
                check(n == int(r["count"]) and int(r["sets"]) == len(real)
                      and math.isclose(float(r["fraction"]), n / len(real), rel_tol=1e-14),
                      f"Check {key} bin {r['bin']}")
    return summary


def verify(args):
    args.out.mkdir(parents=True, exist_ok=False)
    data, figure = sources(args)
    jar = sha(args.jar)
    dest = args.out / "resolution"
    reference = Path(__file__).with_name("verify.R")
    subprocess.run([args.java, "-Xmx768m", "-jar", args.jar, "susie-tools", "resolution",
                    "--input", data, "--out", dest, "--no-log", "--no-config"], check=True)
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    check(status["exit_code"] == 0 and "NO_CS" in (dest / "WARNINGS.md").read_text(encoding="utf-8"),
          "Missing no-set warning")
    version = subprocess.run([args.rscript, "--vanilla", reference, data, dest],
                             check=True, stdout=subprocess.PIPE, text=True, env=dict(os.environ, LC_ALL="C", LANG="C"))
    check(version.stdout.startswith("R version "), "Missing base R verification")
    with ZipFile(figure) as archive:
        errors = check_quantiles(dest / "quantiles.tsv", archive)
        counts = check_sets(dest / "sets.tsv", archive)
    summary = check_summary(dest, counts.pop("records"))
    check(sha(args.jar) == jar and sha(data) == FILES[MEMBERS][1] and sha(figure) == FILES[FIGURE][1],
          "Inputs changed during validation")
    report = dict(jar_sha256=jar, verifier_sha256=sha(Path(__file__)), reference_sha256=sha(reference),
                  r_version=version.stdout.strip(), sources={name: dict(source=BASE + name, bytes=n, sha256=h)
                                                            for name, (n, h) in FILES.items()},
                  checks=counts, summary=summary, max_pip_error=errors,
                  outputs={p.name: sha(p) for p in dest.glob("*.tsv")})
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("Verified Extended Data Fig. 6a-d and base R checks. See comparison.json.")
    print("WARNING 954 no-set markers count as one only in the published size table.", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--source-dir", type=Path, help="Directory with the two original files for an offline check")
    args = p.parse_args()
    try:
        verify(args)
    except (FileNotFoundError, URLError, TimeoutError) as exc:
        print("SKIP3", exc, "Check Java, JAR, Rscript and both public source files. Retry in a new directory.",
              file=sys.stderr)
        return 3
    except (ValueError, OSError, KeyError, BadZipFile, subprocess.CalledProcessError) as exc:
        print("FAIL2", exc, "Check the source versions, Java warnings and base R output. Retry in a new directory.",
              file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
