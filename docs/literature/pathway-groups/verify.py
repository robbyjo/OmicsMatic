# SPDX-License-Identifier: GPL-3.0-or-later
"""P040 GeoMx input audit and independent statistical replay, without a Metascape server."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

import numpy as np
import openpyxl
import scipy
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.stats import hypergeom

ENRICHR = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName="
SOURCES = {
    "published": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/41586_2026_10954_MOESM3_ESM.xlsx",
        "43149959d21228b6d8f13bef94598313bc4322957175ed7cbab67c6e358c4d69",
    ),
    "authored": (
        "https://raw.githubusercontent.com/pulmed/PLA2G2D-in-tumour-draining-lymph-nodes-regulates-anti-tumour-immunity/"
        "c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/files/DSP/LMM_DFxR.xlsx",
        "4b9449004ed509f6963313868e122b4e7957919d89abe6faefe3b667a074d313",
    ),
    "Reactome_2022": (
        ENRICHR+"Reactome_2022",
        "cfe1adc75aa3137ba74c1b35a3098e88ea1708b204e5edfd788092b7ef5c08f8",
    ),
    "GO_Biological_Process_2023": (
        ENRICHR+"GO_Biological_Process_2023",
        "4be7e1b5ed62ab3a8a4837743fa8c9520fc572c5d28dcad8478ed136189908b9",
    ),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(name):
    url, expected = SOURCES[name]
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic P040 validation"}), timeout=90) as r:
        data = r.read()
    observed = sha256(data).hexdigest()
    check(observed == expected, f"{name} changed, expected {expected}, observed {observed}")
    return data


def workbook(payload, authored):
    book = openpyxl.load_workbook(BytesIO(payload), read_only=True, data_only=True)
    try:
        rows = book.active.iter_rows(min_row=1 if authored else 2, values_only=True)
        expected = ("Gene", "Subset", "Contrast") + (
            ("Estimate", "Pr(>|t|)", "FDR", "Color", "Up in") if authored else
            ("Log2Foldchange", "P.value"))
        check(next(rows) == expected, "Workbook headers changed")
        data = {}
        for row in rows:
            key = row[:3]
            check(key not in data and all(key), f"Duplicate or empty key {key}")
            check(key[2] == "DF - R" and math.isfinite(row[3]) and 0 <= row[4] <= 1, key)
            data[key] = row[3:]
        check(len(data) == 31509, "Workbook row count changed")
        return data
    finally:
        book.close()


def measured(payload, path):
    published = workbook(payload["published"], False)
    full = workbook(payload["authored"], True)
    check(published.keys() == full.keys(), "Gene, subset or contrast differs")
    delta = [max(abs(published[k][i]-full[k][i]) for k in full) for i in (0, 1)]
    check(max(delta) <= 5e-8, f"Full precision versus published error {delta}")
    sets = {key: {} for key in ("geomx", "geomx-display")}
    with path.open("x", encoding="utf-8", newline="") as out:
        out.write("group\tgene\tlog2_fc\tp\n")
        for (gene, group, _), (fc, p, _, color, up) in full.items():
            sign = "positive" if fc > 0 else "negative"
            check(fc != 0 and up == ("DF" if fc > 0 else "R"), f"Unexpected sign {gene}")
            show = p < 0.05 and abs(fc) > 0.5
            check(show == (color == "P < 0.05"), f"Display mask differs at {group} {gene}")
            sets["geomx"][group, gene] = sign if p < 0.05 else "excluded"
            sets["geomx-display"][group, gene] = sign if show else "excluded"
            out.write(f"{group}\t{gene}\t{fc!r}\t{p!r}\n")
    sizes = {k: len(d)-Counter(d.values())["excluded"] for k, d in sets.items()}
    check(sizes == {"geomx": 980, "geomx-display": 670}, sizes)
    return sets, dict(unique_keys=len(full), max_abs_log2_fc_delta=delta[0],
                      max_abs_p_delta=delta[1], selected=sizes, matched_display_labels=len(full))


def annotations(payload):
    terms = {}
    for line in payload.decode("utf-8").splitlines():
        name, _, *genes = line.split("\t")
        members = set(genes)
        if len(members) < 800:
            check(name not in terms, f"Repeated term {name}")
            terms[name] = members
    return terms


def bh(p, tests):
    # Benjamini-Hochberg with the original family size even on the retained subset.
    if not len(p):
        return np.empty(0)
    order = np.argsort(p)
    raw = p[order]*tests/np.arange(1, len(p)+1)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])
    return adjusted


def clusters(sets, n, reverse=False):
    if len(sets) < 2:
        return ([frozenset(sets)] if sets else []), 0
    names = list(sets)
    if reverse:
        names.reverse()
    distances = []
    for i, left in enumerate(names):
        a = sets[left]
        for right in names[i+1:]:
            b = sets[right]
            distances.append(len(a ^ b)/(len(a)+len(b)-2*len(a)*len(b)/n+1e-10))
    labels = fcluster(linkage(distances, method="average"), t=.70, criterion="distance")
    groups = defaultdict(set)
    for name, label in zip(names, labels):
        groups[label].add(name)
    return [frozenset(group) for group in groups.values()], len(distances)-len(set(distances))


def read(out, table):
    with (out/(table+".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(rows, keys):
    result = {tuple(r[k] for k in keys): r for r in rows}
    check(len(result) == len(rows), f"Duplicates in {keys}")
    return result


def compare(out, selections, terms):
    errors = defaultdict(float)

    def close(row, key, expected):
        actual = float(row[key])
        check(math.isclose(actual, expected, rel_tol=2e-9, abs_tol=1e-290),
              f"{key}: {actual} != {expected} at {row.get('term',row.get('representative'))}")
        errors[key] = max(errors[key], abs(actual-expected))

    genes = index(read(out, "genes"), ("group", "gene"))
    check({k: r["selection"] for k, r in genes.items()} == selections, "Selections differ")
    strata = sorted({(g, s) for (g, _), s in selections.items() if s != "excluded"})
    by = ("group", "direction")
    summary = index(read(out, "summary"), by)
    check(set(summary) == set(strata) and len(strata) == 6, "Missing group or direction")
    rows = index(read(out, "terms"), (*by, "term"))
    groups = index(read(out, "groups"), (*by, "cluster"))
    check(len(rows) == len(terms)*len(strata), "Term family differs")
    counts = []
    names = list(terms)
    for g, d in strata:
        universe = {gene for group, gene in selections if group == g}
        chosen = {gene for gene in universe if selections[g, gene] == d}
        N, n = len(universe), len(chosen)
        overlaps = [chosen & terms[t] for t in names]
        hits = np.array([len(x) for x in overlaps])
        sizes = np.array([len(universe & terms[t]) for t in names])
        p = hypergeom.sf(hits-1, N, sizes, n)
        folds = hits*N/(np.maximum(1, sizes)*n)
        qa = bh(p, len(terms))
        kept = (hits >= 3) & (folds >= 1.5) & (p <= .01)
        qr = bh(np.maximum(p[kept], 1e-100), len(terms))
        keep = {}
        rank = {}
        reported = defaultdict(set)
        for i, t in enumerate(names):
            r = rows[g, d, t]
            check((int(r["size"]), int(r["hits"])) == (sizes[i], hits[i]), f"Counts for {t}")
            members = r["members"].split("|") if r["members"] else []
            check(len(members) == hits[i] and set(members) == overlaps[i], f"Members for {t}")
            close(r, "p", p[i])
            close(r, "fold", folds[i])
            close(r, "q_all", qa[i])
            if kept[i]:
                close(r, "q_retained", qr[len(keep)])
                keep[t] = overlaps[i]
                rank[t] = p[i], -folds[i], t
                reported[r["cluster"]].add(t)
            else:
                check(all(r[k] == "NA" for k in ("q_retained", "cluster", "representative")), t)
        # A tied minimum can give different legal merges. Always test GMT order
        # and a reversed-order sensitivity control. Compare sets, never labels.
        forward, repeats = clusters(keep, n)
        backward, _ = clusters(keep, n, reverse=True)
        expected, reversed_sets = set(forward), set(backward)
        observed = {frozenset(parts) for parts in reported.values()}
        check(observed == expected,
              f"{g} {d}: Java partition disagrees with SciPy GMT order")
        linkage_check = dict(scipy_gmt_clusters=len(expected), scipy_reverse_clusters=len(reversed_sets),
                             matches_gmt=observed == expected, matches_reverse=observed == reversed_sets,
                             repeated_pair_distances=repeats)
        if expected != reversed_sets:
            # Retain the actual disagreeing membership sets, in deterministic order.
            for method, sets in (("gmt", expected), ("reverse", reversed_sets)):
                linkage_check[method+"_distinct"] = sorted(sorted(s) for s in sets-(expected & reversed_sets))
            print(f"WARNING: {g} {d} depends on tie order. SciPy GMT {len(expected)}, "
                  f"SciPy reversed {len(reversed_sets)}, Java {len(observed)}", flush=True)
        for label, parts in reported.items():
            r = groups.pop((g, d, label))
            first = min(parts, key=rank.get)
            check(int(r["terms"]) == len(parts) and r["representative"] == first,
                  f"{g} {d} representative {r['representative']} != {first}")
            check(all(rows[g, d, t]["representative"] == first for t in parts), first)
            close(r, "p", rank[first][0])
        stats = dict(universe=N, selected=n, tests=len(names), retained=len(keep), clusters=len(observed))
        check(all(int(summary[g, d][k]) == v for k, v in stats.items()), (g, d, stats))
        counts.append(dict(group=g, direction=d, linkage=linkage_check, **stats))
    check(not groups, "Unexpected groups")
    return dict(measured_rows=len(genes), term_rows=len(rows), zero_hit_rows=sum(r["hits"]=="0" for r in rows.values()),
                retained=sum(r["retained"] for r in counts), clusters=sum(r["clusters"] for r in counts),
                max_abs_error={k: float(v) for k, v in errors.items()}, strata=counts,
                gmt_partition_matches=sum(r["linkage"]["matches_gmt"] for r in counts),
                order_sensitive=sum("gmt_distinct" in r["linkage"] for r in counts))


def verify(a, root):
    libraries = ["Reactome_2022"]
    if a.go:
        libraries.append("GO_Biological_Process_2023")
    names = ["published", "authored", *libraries]
    with ThreadPoolExecutor(max_workers=4) as pool:
        payload = dict(zip(names, pool.map(fetch, names)))
    measured_file = root/"measured.tsv"
    selections, study = measured(payload, measured_file)
    report = dict(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(), study=study,
                  source_sha256={k: SOURCES[k][1] for k in names}, scipy=scipy.__version__,
                  openpyxl=openpyxl.__version__, numpy=np.__version__, metascape_server=False,
                  libraries={}, linkage="average, distance <= 0.70, partitions compared without labels")
    for lib in libraries:
        raw = payload[lib]
        terms = annotations(raw)
        runs = {}
        for mode, selected in selections.items():
            out = root/(lib+"-"+mode)
            result = subprocess.run([a.java, "-jar", a.jar, "pathway-groups", "enrich",
                                     "--input", measured_file, "--profile", mode, "--gmt", "-",
                                     "--out", out, "--no-config", "--no-log"], input=raw,
                                    capture_output=True, cwd=root, timeout=360)
            check(result.returncode == 0, (mode, lib, result.returncode, result.stderr[-1000:]))
            runs[mode] = compare(out, selected, terms)
            print(lib, mode, runs[mode]["term_rows"], runs[mode]["retained"], runs[mode]["clusters"], flush=True)
        report["libraries"][lib] = runs
    check(sha256(a.jar.read_bytes()).hexdigest() == report["jar_sha256"], "JAR changed during replay")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "out"):
        parser.add_argument("--"+key, type=lambda s: Path(s).absolute(), required=True)
    parser.add_argument("--source", type=Path, help="Temporary directory parent, no GMTs saved")
    parser.add_argument("--go", action="store_true", help="Additionally replay GO_Biological_Process_2023")
    args = parser.parse_args()
    check(not args.out.exists(), "Choose a fresh --out file")
    if args.source:
        args.source.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="p040-", dir=args.source) as scratch:
        result = verify(args, Path(scratch).resolve())
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
