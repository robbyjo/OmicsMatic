#!/usr/bin/env python3
"""Independent P144 profile check against PRIDE exports and Figure 3r. Run without -O."""
import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import openpyxl
import pandas as pd
import scipy

HERE = Path(__file__).resolve().parent.parent
PINS = HERE / "maxquant-tmt/sources.json"
PERS = HERE / "perseus"
SPEC = importlib.util.spec_from_file_location("perseus_reference", PERS / "verify.py")
ref = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ref)
FIGURE = "e7afeb97a60d0f052a597a9837d357d22ec248bfe7993dce72c5a31bec82560e"
# Protein table digests from the independent reporter aggregation checks.
ROLLUPS = {
    "peptides": "69070bb77638fd46bb1f40789dcc00f5bb991f8f2716e9ccdc1cf711d6322ccb",
    "features": "73848fc12667cb4fb3ef49864188ba75434d04665f8b791d4af3182315837a94",
    "combined": "ef6be87090205886e8a7ecfdabb7300339dbc3584da67e37ca61694ad8874a5e",
    "razor": "a87941a3a30781b3b4c28706cff6350153b06202dcf9d842eb8ed86fcee91f91",
}
CHANNELS = [3, 5, 7, 2, 4, 6, 8, 9, 10]
GROUPS = ["group33"] * 3 + ["control"] * 3 + ["group10"] * 3
COLS = [f"Reporter intensity corrected {i}" for i in range(1, 11)]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    return pd.read_csv(path, sep="\t", quoting=csv.QUOTE_NONE, keep_default_na=False,
                       low_memory=False, float_precision="round_trip")


def validate(a):
    for name, pin in json.loads(PINS.read_bytes())["files"].items():
        path = a.inputs / name
        assert path.stat().st_size == pin["bytes"] and sha(path) == pin["sha256"], name
    assert sha(a.figure) == FIGURE


def generate(a, root):
    def run(name, *params):
        dest = root / name
        subprocess.run([a.java, "-Xmx2g", "-XX:ActiveProcessorCount=2", "-jar", a.jar, "maxquant-tmt",
                        *params, "--out", dest], cwd=root, check=True, timeout=900)
        assert json.loads((dest / "analysis-status.json").read_bytes()) == {"status": "completed", "exit_code": 0}
        assert "Licensed search skipped" in (dest / "WARNINGS.md").read_text(encoding="utf8")
        return dest

    raw = a.inputs / "proteinGroups.txt"
    profiles = {"published": table(raw).set_index("id")}
    lines = ["profile\tpolicy\tfile\n"]
    for name, expected in ROLLUPS.items():
        policy = "razor" if name == "razor" else "unique"
        params = ["aggregate", "--groups", raw, "--peptides", a.inputs / "peptides.txt", "--peptides-used", policy]
        if name in ("features", "combined"):
            params += ["--evidence", a.inputs / "evidence.txt"]
        if name == "combined":
            params += ["--msms", a.inputs / "msms.txt", "--mqpar", a.inputs / "mqpar.xml"]
        path = run(name, *params) / "protein-groups.tsv"
        assert sha(path) == expected, (name, sha(path))
        lines.append(f"{name}\t{policy}\t{name}/{path.name}\n")
        profiles[name] = table(path).set_index("id")
    (root / "profiles.tsv").write_text("".join(lines), encoding="utf8")
    design = "".join(f"{i}\t{g}\n" for i, g in zip(CHANNELS, GROUPS))
    (root / "design.tsv").write_text("channel\tgroup\n" + design, encoding="utf8")
    dest = run("results", "effects", "--groups", raw, "--profiles", root / "profiles.tsv",
               "--design", root / "design.tsv")
    return profiles, dest


def reference(x, orders):
    result = {"difference": x[:, :3].mean(axis=1) - x[:, 3:6].mean(axis=1)}
    for test, sizes, draws in [("t", [3, 3], orders[:250]), ("anova", [3, 3, 3], orders[250:])]:
        _, p, _, tails = ref.scores(x[:, :sum(sizes)], sizes, 0)
        null = np.sort(np.concatenate([ref.scores(x[:, order], sizes, 0)[3] for order in draws]))
        hits = np.searchsorted(null, tails, side="right")
        q = np.minimum(1., hits / (len(draws) * np.searchsorted(np.sort(tails), tails, side="right")))
        result[test + "_p"] = p
        result[test + "_q"] = q
        result[test + "_pass"] = tails <= np.max(tails[q <= .05], initial=-1.)
    return result


def near(actual, expected):
    error = float(np.max(np.abs(np.asarray(actual, float) - expected), initial=0.))
    assert error <= 1e-7, error
    return error


def transitions(left, right, report=None):
    shared = left.index.intersection(right.index)
    added = right.index.difference(left.index)
    removed = left.index.difference(right.index)
    a, b = left.loc[shared], right.loc[shared]
    counts = dict(paired=len(shared), added=len(added), removed=len(removed))
    if report is not None:
        assert report.index.is_unique and set(report.index) == set(left.index).union(right.index)
        for membership, ids in [("added", added), ("removed", removed), ("paired", shared)]:
            assert (report.loc[ids, "membership"] == membership).all()
        assert (report.loc[added.union(removed), ["difference_change", "published_t", "profile_t",
                                                "published_anova", "profile_anova"]] == "NA").all().all()
        near(report.loc[shared, "difference_change"], (b.difference - a.difference).values)
    for test in ("t", "anova"):
        col = test + "_pass"
        counts["paired_" + test + "_gained"] = int((~a[col] & b[col]).sum())
        counts["paired_" + test + "_lost"] = int((a[col] & ~b[col]).sum())
        if report is not None:
            for tag, frame in [("published", a), ("profile", b)]:
                actual = report.loc[shared, tag + "_" + test].astype(str).str.lower()
                assert actual.tolist() == frame[col].astype(str).str.lower().tolist()
    return counts


def figure(path, raw, selected):
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = list(book["Figure 3r proteomics volc"].values)
    book.close()
    assert sheet[0][:3] == ("Name", "logp1", "logFC1") and sheet[-1][:3] == (None, None, None)
    plotted = pd.DataFrame([row[:3] for row in sheet[1:-1]], columns=["name", "logp", "logfc"])
    plotted = plotted.astype({"logp": float, "logfc": float})
    frame = selected.assign(name=raw.loc[selected.index, "Gene names"], group_id=selected.index)
    matched = frame[frame.name.ne("") & ~frame.name.duplicated(False)].merge(
        plotted[plotted.name.notna() & ~plotted.name.duplicated(False)], on="name", validate="one_to_one")
    assert len(plotted) == len(selected) == 8558 and len(matched) == 8223
    log_error = abs(matched.logp + np.log10(matched.t_p))
    delta_error = abs(matched.logfc - matched.difference)
    assert delta_error.max() < 2.4e-6 and log_error.max() < .0051
    mismatch = matched[log_error > .005]
    assert mismatch.name.tolist() == ["BCAT2"] and mismatch.group_id.tolist() == [488]
    point = mismatch.iloc[0]

    # An illustrative rounding perturbation on a separate copy. Keep all observed results unchanged.
    x = raw.loc[selected.index, [COLS[i-1] for i in CHANNELS]].to_numpy(float, copy=True)
    i = selected.index.get_loc(488)
    original = float(x[i, 1])
    medians = np.median(np.log2(x), axis=0)
    candidate = original * 2 ** (3 * (float(point.logfc) - float(point.difference)))
    assert original == 58256 and abs(candidate - original) < .5
    x[i, 1] = candidate
    assert np.array_equal(medians, np.median(np.log2(x), axis=0))
    z = np.log2(x[i:i+1, :6]) - medians[:6]
    delta = float(z[0, :3].mean() - z[0, 3:].mean())
    logp = float(-np.log10(ref.scores(z, [3, 3], 0)[1][0]))
    assert abs(delta - point.logfc) < 5e-10 and abs(logp - point.logp) < .005
    return dict(unique_matches=len(matched), omitted=len(plotted) - len(matched),
                max_effect_error=float(delta_error.max()), max_logp_error=float(log_error.max()),
                outside_logp_rounding=len(mismatch), name="BCAT2", id=488,
                observed=[float(point.difference), float(-np.log10(point.t_p))],
                figure=[float(point.logfc), float(point.logp)], channel5=original,
                hypothetical_only=dict(channel5=candidate, effect=delta, logp=logp))


def compare(a, profiles, dest, orders):
    def read(name):
        return table(dest / (name + ".tsv"))

    raw = profiles["published"]
    summary = read("summary").set_index("metric", verify_integrity=True).value.to_dict()
    eligibility, selections, medians, changes = map(read, ["eligibility", "selections", "medians", "comparison"])
    assert raw.index.tolist() == list(range(9280)) and len(eligibility) == len(raw) * len(profiles)
    clean = raw[["Reverse", "Potential contaminant", "Only identified by site"]].eq("").all(axis=1)
    clean &= raw["Unique peptides"] >= 1
    assert clean.sum() == 8815
    complete, masks, results = {}, {}, {}
    for name, frame in profiles.items():
        assert frame.index.is_unique and set(frame.index) == set(raw.index)
        signal = frame.loc[raw.index, COLS].to_numpy(float) > 0
        one = clean & signal[:, np.array(CHANNELS) - 1].reshape(len(raw), 3, 3).all(axis=2).any(axis=1)
        full = clean & signal.all(axis=1)
        complete[name] = raw.index[full]
        observed = eligibility[eligibility.profile == name].set_index("id").loc[raw.index]
        for key, mask in [("eligible", clean), ("complete_group", one), ("complete_panel", full)]:
            assert np.array_equal(observed[key], mask)
        masks[name] = dict(eligible=int(clean.sum()), complete_group=int(one.sum()), full=int(full.sum()))
        for k in ("eligible", "complete_group"):
            assert masks[name][k] == summary[name + "/" + k]
    common = sorted(set.intersection(*(set(ids) for ids in complete.values())))
    assert len(common) == summary["common_groups"] and sum(map(len, complete.values())) == summary["tested_profile_rows"]
    assert len(medians) == 18 * len(profiles)
    cache, errors, panels = {}, {}, {}
    compared = tested = 0
    for panel in ("own", "common"):
        panels[panel] = {}
        for name, frame in profiles.items():
            ids = complete[name].tolist() if panel == "own" else common
            obs = selections[(selections.panel == panel) & (selections.profile == name)].set_index("id")
            assert obs.index.tolist() == ids and obs.protein_ids.tolist() == raw.loc[ids, "Protein IDs"].tolist()
            tested += len(ids)
            data = np.log2(frame.loc[ids, [COLS[i-1] for i in CHANNELS]].to_numpy(float))
            center = np.median(data, axis=0)
            mids = medians[(medians.panel == panel) & (medians.profile == name)]
            assert mids.channel.tolist() == CHANNELS and mids.group.tolist() == GROUPS
            near(mids.median_log2, center)
            key = hashlib.sha256(data.tobytes()).digest()
            if key not in cache:
                cache[key] = reference(data - center, orders)
            for metric, expected in cache[key].items():
                if metric.endswith("_pass"):
                    assert np.array_equal(obs[metric], expected), (panel, name, metric)
                else:
                    errors[metric] = max(errors.get(metric, 0), near(obs[metric], expected))
            results[name] = obs
            counts = dict(tested=len(ids), t_pass=int(obs.t_pass.sum()), anova_pass=int(obs.anova_pass.sum()))
            if name != "published":
                rows = changes[(changes.panel == panel) & (changes.profile == name)].set_index("id")
                counts.update(transitions(results["published"], obs, rows))
                compared += len(rows)
            for k, v in counts.items():
                assert summary[f"{panel}/{name}/{k}"] == v
            panels[panel][name] = counts
            print(panel, name, counts, flush=True)
        panels[panel]["razor_vs_peptides"] = transitions(results["peptides"], results["razor"])
        if panel == "own":
            check = figure(a.figure, raw, results["published"])
            assert panels[panel]["published"] == dict(tested=8558, t_pass=55, anova_pass=120)
    assert tested == len(selections) and compared == len(changes)
    changed = (profiles["peptides"][COLS] != profiles["razor"][COLS]).any(axis=1)
    return dict(masks=masks, panels=panels, errors=errors, figure=check, tested=tested, compared=compared,
                changed_corrected_groups=int(changed.sum()), distinct_matrices=len(cache))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so validation checks are enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "figure", "jar", "java", "out"):
        parser.add_argument("--" + arg, required=True, type=lambda s: Path(s).resolve())
    a = parser.parse_args()
    if a.out.exists():
        parser.error("Choose a new JSON receipt path")
    validate(a)
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        path = root / "draws.txt"
        subprocess.run([shutil.which("pwsh") or "powershell", "-NoProfile", "-File", PERS / "draws.ps1", path],
                       check=True, timeout=120)
        draws = path.read_text().splitlines()
        assert len(draws) == 100500 and draws[100000] == "1,0,3,2,4,5"
        orders = [[int(v) for v in row.split(",")] for row in draws[100000:]]
        profiles, dest = generate(a, root)
        result = compare(a, profiles, dest, orders)
        validate(a)
        result.update(status="verified", jar_sha256=sha(a.jar), verifier_sha256=sha(Path(__file__)),
                      sources_sha256=sha(PINS), figure_sha256=FIGURE, protein_sha256=ROLLUPS,
                      scores_sha256=sha(PERS / "verify.py"), draws_sha256=sha(path),
                      python=sys.version.split()[0], pandas=pd.__version__, numpy=np.__version__,
                      scipy=scipy.__version__, openpyxl=openpyxl.__version__,
                      outputs={p.name: sha(p) for p in sorted(dest.glob("*.tsv"))})
    with a.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Supply Java, PowerShell, both inputs and the sibling reference files.", exc, file=sys.stderr)
        sys.exit(3)
    except (AssertionError, OSError, ValueError, TypeError, KeyError, subprocess.SubprocessError):
        print("FAIL2. Check the pinned exports, figure, package, and first failed comparison.", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(2)
