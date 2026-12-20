# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks on public PXD002370 Ratio2 MaxQuant exports. Python 3.11+."""
import csv
import hashlib
from itertools import combinations
from math import fsum, isclose, log, log2, prod, sqrt
from statistics import correlation, mean, median

ARCHIVE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/11/PXD002370/Ratio2_txt.zip"
ARCHIVE_SHA256 = "4ba737fe62d3c2b8f1990cf03b733c2cb15baa491a56615a30c185fd6dba14ed"
FILES = {
    "evidence.txt": "96dc192f3da4be6ac4bc3edd505e8d00c3655294a78f643fdc660f826a25a56e",
    "peptides.txt": "5643d227e9c4dcc0631585b6d1225743ea8a509326e21795f9f48a5ff9832271",
    "parameters.txt": "9fda2a483723c1c2f2b0b5d7c9ac8d11aef04c47d15588fe702779c3015402f4",
    "proteinGroups.txt": "6a7b8ef42f2b21ffef4767664be1af1053da5d704e9ba50bca067959d2e5264f",
    "summary.txt": "9b8b968b8c444747112aebc187e0d31baa31c598327785ec47406e2447c46976",
}
SAMPLES = [f"{g}-R{i}" for g in "DE" for i in range(1, 4)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def unique(path, *cols):
    d = {}
    for r in rows(path):
        key = tuple(r[c] for c in cols)
        require(key not in d, "Repeated output identifier")
        d[key] = r
    return d


def read_export(folder):
    require(all(sha(folder / name) == expected for name, expected in FILES.items()), "Wrong export checksum")
    params = {r["Parameter"]: r["Value"] for r in rows(folder / "parameters.txt")}
    require(params["Version"] == "1.5.1.2" and params["Peptides used for protein quantification"] == "Unique"
            and params["Match between runs"] == "True", "Publication settings")
    design = {r["Raw file"]: r["Experiment"] for r in rows(folder / "summary.txt") if r["Experiment"] in SAMPLES}
    require(sorted(design.values()) == SAMPLES, "Six-run study design")
    index = unique(folder / "peptides.txt", "id")
    groups, count = {}, 0
    for r in rows(folder / "evidence.txt"):
        count += 1
        p = index[r["Peptide ID"],]
        group = r["Protein group IDs"]
        require(r["Experiment"] == design[r["Raw file"]] and group == p["Protein group IDs"], "Join mismatch")
        if p["Unique (Groups)"] != "yes" or any(x["Reverse"] or x["Potential contaminant"] for x in (p, r)):
            continue
        features = groups.setdefault(group, {})
        if not float(r["Intensity"] or 0):
            continue
        feature = features.setdefault((r["Modified sequence"], r["Charge"]), {})
        amount, direct = feature.get(r["Experiment"], (0, False))
        feature[r["Experiment"]] = amount + float(r["Intensity"]), direct or int(r["MS/MS Count"]) > 0
    require((len(index), count, len(groups), sum(map(len, groups.values()))) == (14048, 94317, 2360, 15275),
            "Unexpected export counts")
    refs = [p for p in rows(folder / "proteinGroups.txt")
            if not (p["Reverse"] or p["Potential contaminant"] or p["Only identified by site"])]
    require(len(refs) == 2357 and len({p["id"] for p in refs}) == len(refs), "Reference group count")
    return design, groups, refs


def factors(dest, design, groups, delayed):
    table = unique(dest / "normalization.tsv", "run")
    require({k[0]: v["sample"] for k, v in table.items()} == design, "Factor labels")
    f = {r["sample"]: float(r["factor"]) for r in table.values()}
    require(min(f.values()) > 0 and abs(prod(f.values()) - 1) < 1e-10, "Factor gauge")
    # For the six single-run samples the objective is convex and the connected design has full
    # rank after fixing one gauge. Check all partial derivatives instead of reusing a solver.
    gradient = {s: [] for s in SAMPLES}
    loss = []
    for features in groups.values():
        for measurements in features.values():
            for a, b in combinations(measurements, 2):
                d = log(measurements[a][0] * f[a] / (measurements[b][0] * f[b]))
                loss.append(d*d)
                gradient[a].append(2*d)
                gradient[b].append(-2*d)
    largest = max(abs(fsum(v)) for v in gradient.values())
    require(len(loss) == 174392 and (largest < 1e-7 if delayed else set(f.values()) == {1}), "Factor solution")
    return f, {"objective": fsum(loss), "max_abs_gradient": largest, "ratios": len(loss)}


def check_profiles(dest, groups, f, minimum=2, stabilize=False, msms=False):
    profiles = unique(dest / "profiles.tsv", "protein", "sample")
    edges = unique(dest / "edges.tsv", "protein", "left", "right")
    stats = unique(dest / "proteins.tsv", "protein")
    require(len(profiles) == len(groups) * 6 and len(stats) == len(groups), "Output size")
    n_edges = len(edges)
    affected = split = zeros = 0
    max_balance = max_mass_error = 0.0
    for name, features in groups.items():
        obs = {s: {k: v[s] for k, v in features.items() if s in v} for s in SAMPLES}
        totals = {s: fsum(x for x, _ in obs[s].values()) for s in SAMPLES}
        fit = {s: float(profiles[name, s]["lfq"]) for s in SAMPLES}
        ids = {s: int(profiles[name, s]["component"]) for s in SAMPLES}
        links = {s: set() for s in SAMPLES}
        gradient = {s: 0.0 for s in SAMPLES}
        errors = []
        for a, b in combinations(SAMPLES, 2):
            x, y = obs[a], obs[b]
            common = [k for k in x.keys() & y.keys() if not msms or x[k][1] or y[k][1]]
            n = len(common)
            if n < minimum:
                continue
            item = edges.pop((name, a, b))
            mid = median(log2((x[k][0] * f[a]) / (y[k][0] * f[b])) for k in common)
            w = min(1, max(0, max(len(x), len(y)) / n / 2.5 - 1)) if stabilize else 0
            affected += w > 0
            ratio = mid * (1-w) + w * log2(totals[a]*f[a] / (totals[b]*f[b]))
            require(int(item["shared"]) == n and abs(float(item["median_log2"])-mid) < 1e-10
                    and abs(float(item["weight"])-w) < 1e-10
                    and abs(float(item["log2_ratio"])-ratio) < 1e-10, "Pair evidence")
            delta = log2(fit[a]/fit[b]) - ratio
            errors.append(delta**2)
            gradient[a] += delta
            gradient[b] -= delta
            links[a].add(b)
            links[b].add(a)
        max_balance = max(max_balance, max(map(abs, gradient.values())))
        seen, components = set(), 0
        for a in SAMPLES:
            require(isclose(float(profiles[name, a]["raw_sum"]), totals[a], rel_tol=1e-12), "Raw total")
            if not links[a]:
                zeros += 1
                require(fit[a] == 0 and ids[a] == 0, "Isolated sample")
            elif a not in seen:
                components += 1
                group = {a}
                while (expanded := group.union(*(links[s] for s in group))) != group:
                    group = expanded
                require(all(ids[s] == components and fit[s] > 0 for s in group), "Component")
                seen.update(group)
                relative = fsum(fit[s] for s in group) / fsum(totals[s] for s in group)
                max_mass_error = max(max_mass_error, abs(relative - 1))
        split += components > 1
        summary = stats[name,]
        require(int(summary["edges"]) == len(errors) and int(summary["components"]) == components
                and int(summary["features"]) == len(features)
                and int(summary["isolated"]) == 6-len(seen)
                and abs(float(summary["rms_log2"]) - sqrt(mean(errors or [0]))) < 1e-10, "Summary")
    require(not edges and max_balance < 1e-9 and max_mass_error < 1e-10, "Protein fit")
    return profiles, dict(edges=n_edges, split=split, zeros=zeros, checked=len(profiles), stabilized=affected,
                          max_abs_normal_equation_error=max_balance, max_relative_scale_error=max_mass_error)


def compare(profiles, refs):
    # Released values are held out of the fit. Missing IDs and component breaks are explicit.
    counts = {"both_positive": 0, "both_zero": 0, "native_only": 0, "released_only": 0}
    released, native, absence = [], [], 0
    by_type = {"UPS": [], "background": []}
    for row in refs:
        p = row["id"]
        actual = [float(row["LFQ intensity " + s]) for s in SAMPLES]
        if (p, SAMPLES[0]) not in profiles:
            absence += 1
            continue
        pred = [float(profiles[p, s]["lfq"]) for s in SAMPLES]
        for x, y in zip(actual, pred):
            if x and y:
                counts["both_positive"] += 1
                released.append(log2(x))
                native.append(log2(y))
            elif x:
                counts["released_only"] += 1
            elif y:
                counts["native_only"] += 1
            else:
                counts["both_zero"] += 1
        if all(pred) and all(actual) and len({profiles[p, s]["component"] for s in SAMPLES}) == 1:
            def contrast(x):
                return mean(map(log2, x[:3])) - mean(map(log2, x[3:]))
            kind = "UPS" if "UPS" in row["Protein IDs"].upper() else "background"
            by_type[kind].append((contrast(pred), contrast(actual)))
    folds = {}
    for key, values in by_type.items():
        a, b = zip(*values)
        folds[key] = dict(n=len(a), target=1 if key == "UPS" else 0,
                          java_median=median(a), released_median=median(b),
                          median_abs_difference=median(abs(x-y) for x, y in values))
    require(sum(counts.values()) == 6 * (len(refs) - absence), "Reference coverage")
    return dict(reference_groups=len(refs), absent_groups=absence, detection=counts,
                log2_correlation=correlation(released, native),
                median_abs_log2_error=median(abs(a-b) for a, b in zip(released, native)),
                complete_one_component_log2_D_over_E=folds)
