# SPDX-License-Identifier: GPL-3.0-or-later
"""Check P144 reporter bounds, arithmetic and fixed-seed permutation decisions locally."""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import struct
import subprocess
import sys
from xml.etree import ElementTree as ET

from control import CHANNELS, OBSERVED, _allocations, _tail, control

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tmt_figure"))
import study as figure

MODES = ("DOUBLE", "LOG32", "LOG_CENTER32", "INPUT_LOG32", "INPUT_LOG_CENTER32")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


def pooled(row, groups):
    a, b = ([row[i] for i in group] for group in groups)
    x, y = sum(a)/3, sum(b)/3
    v = sum((z-x)**2 for z in a) + sum((z-y)**2 for z in b)
    se = math.sqrt(v/6)
    return x-y, se, _tail(abs(x-y)/se) if se else 1.


def arithmetic(selected, mode, orders):
    values = {}
    for key, row in selected.items():
        if mode.startswith("INPUT"):
            row = list(map(f32, row))
        y = list(map(math.log2, row))
        values[key] = y if mode == "DOUBLE" else list(map(f32, y))
    cast = f32 if "CENTER" in mode else float
    med = [cast(statistics.median(col)) for col in zip(*values.values())]
    centered = {k: [cast(x-m) for x, m in zip(row, med)] for k, row in values.items()}
    fit = {k: pooled(v, OBSERVED) for k, v in centered.items()}
    observed = sorted(t[2] for t in fit.values())
    null = [(w, sorted(pooled(x, g)[2] for x in centered.values())) for g, w in _allocations(orders).items()]
    q = {k: min(1., sum(w*bisect_right(v, p) for w, v in null) /
                (len(orders)*bisect_right(observed, p))) for k, (_, _, p) in fit.items()}
    cutoff = max((v[2] for k, v in fit.items() if q[k] <= .05), default=-1.)
    return med, {k: (*v, q[k], v[2] <= cutoff) for k,v in fit.items()}


def run(args):
    out, refs, jar = args.out.resolve(), args.refs.resolve(), args.jar.resolve()
    figure.validate(refs)
    methods = " ".join(" ".join(x.itertext()) for x in ET.parse(refs/"P144.xml").findall("./body//p"))
    require(all(t in methods for t in ("MaxQuant","1.6.14.0","Perseus","1.6.15.0","at least one group")),
            "Verify P144 methods")
    out.mkdir(parents=True)
    groups = refs/"proteinGroups.txt"
    script = HERE.parents[2]/"docs/literature/perseus/draws.ps1"
    draws_file = out/"draws.txt"
    subprocess.run([args.pwsh, "-NoProfile", "-File", script, "-OutputFile", draws_file],
                   check=True, timeout=120)
    lines = draws_file.read_text().splitlines()
    orders = [tuple(map(int, text.split(","))) for text in lines[100000:100250]]
    require(len(orders)==250 and len(lines)==100500, "Check independent .NET draws")
    reference = control(refs, orders)
    stats = reference["audit"]
    require(stats["selected"] == 55, "Review P144 test family")
    cmd = [args.java, "-Xmx2g", "-jar", jar, "maxquant-tmt"]
    def invoke(action, *options):
        subprocess.run([*cmd, action, "--groups", groups, *options, "--out", out/action],
                       check=True, timeout=240, cwd=out)
        status = json.loads((out/action/"analysis-status.json").read_text())
        require(status["status"] == "completed", f"Review {action} status")
    invoke("precision")
    folder = out/"precision"
    counts = {x["metric"]:int(x["value"]) for x in rows(folder/"summary.tsv")}
    for key in ("export_rows","eligible","complete","stable_pass","stable_fail","unresolved"):
        require(stats[key] == counts.get(key,counts.get(key.upper())), key)
    require((counts["zero_reporters"], counts["positive_reporters"], counts["using_all_digits"]) ==
            (3663,89137,80384), "Check reporter grid")
    errors = Counter()
    def close(k, a, b, tol=1.e-9):
        delta = abs(float(a)-float(b))
        require(delta<=tol, f"Check {k} at {a} vs {b}")
        errors[k] = max(errors[k], delta)
    checks = rows(folder/"precision.tsv")
    expected = reference["rows"]
    require([int(x["group_id"]) for x in checks] == list(expected), "Incomplete or reordered groups")
    for row in checks:
        key = int(row["group_id"])
        r = expected[key]
        for name in ("effect","se","p","q"):
            for suffix, value in zip(("_low","","_high"), r[name]):
                close(name+suffix,row[name+suffix],value,0 if name=="q" else 1.e-9)
        require(row["selected"] == str(r["selected"]).lower() and row["status"] == r["status"], key)
    with groups.open(encoding="utf8", newline="") as f:
        selected = {int(x["id"]):[float(x[f"Reporter intensity corrected {j}"]) for j in CHANNELS]
                    for x in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
                    if int(x["id"]) in expected}
    centers = rows(folder/"medians.tsv")
    results = rows(folder/"arithmetic.tsv")
    require(len(centers)==30 and len(results)==5*len(selected), "Missing arithmetic checks")
    profiles = {}
    for mode in MODES:
        m, fitted = arithmetic(selected, mode, orders)
        profiles[mode] = fitted
        for i, r in enumerate(x for x in centers if x["profile"]==mode):
            require(int(r["channel"])==CHANNELS[i], "Channel order")
            close("medians",r["median"],m[i])
            if mode=="DOUBLE":
                close("median_low",r["export_low"],reference["medians"][i][0])
                close("median_high",r["export_high"],reference["medians"][i][2])
        selected_rows = [x for x in results if x["profile"]==mode]
        require([int(x["group_id"]) for x in selected_rows] == list(expected), "Profile IDs")
        for r in selected_rows:
            value = fitted[int(r["group_id"])]
            for k, v in zip(("effect","se","p","q"),value):
                close("arithmetic_"+k,r[k],v,0 if k=="q" else 1.e-9)
            close("arithmetic_logp",r["logp"],-math.log10(value[2]))
            require(r["selected"]==str(value[4]).lower(), "Profile decision")

    # Freeze all tests first. Only the legacy name/effect reconciliation sees the figure.
    invoke("figure", "--figure", refs/"P144.xlsx")
    cells = figure.cells(refs/"P144.xlsx", "Figure 3r proteomics volc")
    points = {i: (cells.get(f"A{i}", ""), float(cells[f"B{i}"]), float(cells[f"C{i}"]))
              for i in range(2,8560)}
    links = list(figure.solve(figure.estimates(groups), points, .0000024))
    matched = rows(out/"figure/figure.tsv")
    require(len(matched)==len(links)==len(expected), "Figure count")
    by_id = {}
    for record, (i, kind, n, group) in zip(matched,links):
        require(record["group_id"]==group and record["match"]==kind and
                int(record["figure_row"])==i and n==1 and group, "Verify resolved pair")
        by_id[int(group)] = (i,kind,*points[i])
    require(by_id.keys()==expected.keys(), "Incomplete assignment")
    strata = {}
    for label, ids in [("unique",[k for k,v in by_id.items() if v[1]=="UNIQUE_NAME"]),
                       ("effect_assisted",[k for k,v in by_id.items() if v[1]!="UNIQUE_NAME"])]:
        details = {}
        for mode, fit in profiles.items():
            differences = [abs(fit[k][0]-by_id[k][4]) for k in ids]
            disagreements = [k for k in ids if abs(-math.log10(fit[k][2])-by_id[k][3])>.005]
            details[mode] = dict(max_abs_effect_error=max(differences),
                                 logp_mismatch_groups=sorted(disagreements),
                                 selected=sum(fit[k][4] for k in ids),
                                 changed_decisions=sum(fit[k][4]!=expected[k]["selected"] for k in ids))
        outside_effect = outside_logp = 0
        for k in ids:
            _, _, _, score, effect = by_id[k]
            lo, _, hi = expected[k]["effect"]
            outside_effect += not lo <= effect <= hi
            a, _, b = expected[k]["p"]
            outside_logp += (b < 10**(-score-.005) or a > 10**(-score+.005))
        strata[label] = dict(rows=len(ids), arithmetic=details, outside_effect=outside_effect,
                             disjoint_logp_intervals=outside_logp)
    require(strata["unique"]["rows"]==8223 and strata["effect_assisted"]["rows"]==335, "Check names")
    require(strata["unique"]["arithmetic"]["DOUBLE"]["logp_mismatch_groups"]==[488],
            "Unexpected nominal mismatch")
    review = []
    for row in checks:
        k = int(row["group_id"])
        if row["status"]=="UNRESOLVED" or k==488:
            i, kind, name, score, effect = by_id[k]
            review.append(dict(id=k, name=name, figure_row=i, match=kind, selected=expected[k]["selected"],
                               status=row["status"], q=[float(row[c]) for c in ("q_low","q","q_high")]))
    require([stats[k] for k in ["stable_pass","stable_fail","unresolved"]]==[53,8488,17], "Review sensitivity")
    bcat = expected[488]
    a, x, b = bcat["p"]
    files = {p.name:sha(p) for p in folder.glob("*.tsv")}
    report = dict(audit=stats, profile_counts=counts, max_absolute_error=dict(errors),
                  inputs=figure.SOURCES, independent_draws_sha256=sha(script), outputs=files,
                  figure=strata, review=review,
                  BCAT2=dict(effect=bcat["effect"], figure_effect=by_id[488][4],
                             logp=[-math.log10(v) for v in (b,x,a)], figure_logp=by_id[488][3],
                             profile_logp={mode:-math.log10(fit[488][2]) for mode,fit in profiles.items()}))
    figure.validate(refs)
    with (out/"comparison.json").open("x",encoding="utf8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print(stats)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    for name in ["jar","out","refs"]:
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--pwsh", default="pwsh")
    try:
        run(parser.parse_args())
    except FileNotFoundError as exc:
        print("SKIP3. Restore the P144 files, JAR and required tools.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, ArithmeticError, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the original inputs, dependencies and output path.", exc, file=sys.stderr)
        sys.exit(2)
