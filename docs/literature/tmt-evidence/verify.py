# SPDX-License-Identifier: GPL-3.0-or-later
"""P144 sensitivity to MS/MS linkage. Compute in an empty private directory and audit the results."""
import argparse
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys

try:
    import numpy as np
    import pandas as pd
    import scipy
    import openpyxl
except ImportError as exc:
    sys.exit(print("SKIP3. Install the missing numerical dependency or skip this check.", exc, file=sys.stderr) or 3)


def module(name, folder):
    source = Path(__file__).resolve().parent.parent / folder / "verify.py"
    spec = importlib.util.spec_from_file_location(name, source)
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


mq = module("tmt_reference", "maxquant-tmt")
effects = module("p144_effects", "tmt-effects")
PROFILES = {
    # profile: (peptide policy, reporter source, evidence selection)
    "features": ("unique", "features", "all"),
    "linked": ("unique", "features", "linked"),
    "razor": ("razor", "features", "all"),
    "razor_linked": ("razor", "features", "linked"),
    "combined": ("unique", "ms2", "all"),
    "combined_linked": ("unique", "ms2", "linked"),
    "peptides": ("unique", "peptides", None),
}


def generate(args):
    args.out.mkdir()
    raw = args.inputs / "proteinGroups.txt"
    design = args.out / "design.tsv"
    sheet = args.out / "profiles.tsv"
    entries = ["profile\tpolicy\tfile\n"]
    for name, (owner, source, policy) in PROFILES.items():
        params = ["aggregate", "--peptides-used", owner, "--groups", raw,
                  "--peptides", args.inputs / "peptides.txt"]
        if policy:
            params += ["--evidence", args.inputs / "evidence.txt", "--evidence-policy", policy]
        if source == "ms2":
            params += ["--msms", args.inputs / "msms.txt", "--mqpar", args.inputs / "mqpar.xml"]
        dest = mq.run(args, args.out, name, params)
        if name in ("features", "combined", "peptides"):
            assert mq.sha(dest / "protein-groups.tsv") == effects.ROLLUPS[name]
        if policy == "linked":
            assert "Linked-only sensitivity" in (dest / "WARNINGS.md").read_text(encoding="utf8")
        entries.append(f"{name}\t{owner}\t{name}/protein-groups.tsv\n")
        print("Computed", name, flush=True)
    sheet.write_text("".join(entries), encoding="utf8")
    design.write_text("channel\tgroup\n" + "".join(f"{i}\t{g}\n" for i, g in
                      zip(effects.CHANNELS, effects.GROUPS, strict=True)), encoding="utf8")
    mq.run(args, args.out, "effects", ["effects", "--groups", raw, "--profiles", sheet, "--design", design])
    (args.out / "jar.sha256").write_text(mq.sha(args.jar))


def from_ms2(inputs, evidence):
    ms = mq.read(inputs / "msms.txt", ["PIF", "Evidence ID"] + mq.RAW)
    obs = mq.array(ms, mq.RAW)
    corrected, _ = mq.solve(obs, mq.emissions(inputs))
    single = (obs > 0).sum(axis=1) == 1
    corrected[single] = obs[single]
    valid = ms.PIF.replace({"NaN": np.nan, "": np.nan}).astype(float).to_numpy() >= .75
    assert len(ms) == 335307 and valid.sum() == 264608
    signals = np.column_stack([obs, corrected, corrected > 0])
    linked = evidence["MS/MS IDs"].ne("")
    assert set(ms["Evidence ID"]) == set(evidence.index[linked])
    rows = evidence.index.get_indexer(ms["Evidence ID"])
    result = mq.array(evidence, mq.ALL).copy()
    result[linked] = 0
    np.add.at(result, rows[valid], signals[valid])
    return result


def same(observed, expected):
    values = mq.array(observed, mq.ALL)
    assert np.array_equal(values[:, 20:], expected[:, 20:])
    assert np.array_equal(values > 0, expected > 0)
    np.testing.assert_allclose(values[:, :20], expected[:, :20], rtol=2e-11, atol=1e-7)


def breakdown(rows, values, table, keys, axis, policy):
    by_key = table.set_index(keys, verify_integrity=True)
    assert set(by_key.index) == set(axis)
    by_key = by_key.reindex(axis)
    assert np.array_equal(by_key.included, [policy == "all" or key[1] for key in axis])
    counts = np.zeros(len(axis), dtype=int)
    nonempty = np.zeros(len(axis), dtype=int)
    sums = np.zeros((len(axis), 30))
    mask = rows >= 0
    np.add.at(counts, rows[mask], 1)
    np.add.at(nonempty, rows[mask], np.any(values[mask] > 0, axis=1))
    np.add.at(sums, rows[mask], values[mask])
    assert np.array_equal(by_key.evidence_rows, counts)
    assert np.array_equal(by_key.nonempty_rows, nonempty)
    same(by_key, sums)
    return sums


def measurements(args, profiles):
    ev = mq.read(args.inputs / "evidence.txt", ["MS/MS IDs", "Type", "Peptide ID"] + mq.ALL)
    pep = mq.read(args.inputs / "peptides.txt", ["Unique (Groups)", "Protein group IDs"])
    raw = profiles["published"]
    assert (len(ev), len(pep), len(raw)) == (221513, 99225, 9280)
    linked = ev["MS/MS IDs"].ne("").to_numpy()
    assert linked.sum() == 200610
    ix = pep.index.get_indexer(ev["Peptide ID"])
    assert ix.min() >= 0
    owners = {}
    for group, seq, flags in raw[["Peptide IDs", "Peptide is razor"]].itertuples():
        for peptide, flag in zip(seq.split(";"), flags.split(";"), strict=True):
            if flag == "True":
                assert int(peptide) not in owners
                owners[int(peptide)] = group
    assert set(owners) == set(pep.index)
    group_index = raw.index.get_indexer([owners[i] for i in pep.index])
    assert group_index.min() >= 0
    unique = pep["Unique (Groups)"].eq("yes").to_numpy()
    assert np.array_equal(pep.loc[unique, "Protein group IDs"].astype(int), raw.index[group_index[unique]])
    type_keys = pd.MultiIndex.from_arrays([ev.Type, linked])
    type_axis = type_keys.unique()
    type_rows = type_axis.get_indexer(type_keys)
    group_axis = pd.MultiIndex.from_product([raw.index, [True, False]])
    data = {"features": mq.array(ev, mq.ALL), "ms2": from_ms2(args.inputs, ev)}
    totals = {}
    for name, (ownership, source, policy) in PROFILES.items():
        if not policy:
            continue
        values = data[source]
        folder = args.out / name
        allowed = unique if ownership == "unique" else np.ones(len(pep), dtype=bool)
        keep = linked if policy == "linked" else np.ones(len(ev), dtype=bool)
        peptide = np.zeros((len(pep), 30))
        np.add.at(peptide, ix[keep], values[keep])
        observed = mq.read(folder / "peptides.tsv", mq.ALL)
        assert observed.index.equals(pep.index)
        same(observed, peptide)
        assert (folder / "manifest.yaml").read_text(encoding="utf8").count("evidence_policy: " + policy + "\n") == 1
        groups = np.zeros((len(raw), 30))
        np.add.at(groups, group_index[allowed], peptide[allowed])
        assert profiles[name].index.equals(raw.index)
        same(profiles[name], groups)
        types = effects.table(folder / "evidence-types.tsv")
        breakdown(type_rows, values, types, ["type", "has_msms_ids"], type_axis, policy)
        rows = np.where(allowed[ix], 2 * group_index[ix] + (~linked).astype(int), -1)
        split = breakdown(rows, values, effects.table(folder / "group-evidence.tsv"),
                          ["group_id", "has_msms_ids"], group_axis, policy)
        direct = split[::2]
        unlinked = split[1::2]
        both = direct + unlinked
        same(profiles[name], direct if policy == "linked" else both)
        affected = (unlinked > 0).any(axis=1)
        lost = affected & ~(direct > 0).any(axis=1)
        summary = mq.summary(folder)
        assert summary["groups_with_unlinked_signal"] == affected.sum()
        assert summary["groups_with_only_unlinked_signal"] == lost.sum()
        assert summary["unlinked_with_signal"] == 1907 and summary["evidence_without_msms"] == 20903
        assert summary["groups_with_signal"] == (groups > 0).any(axis=1).sum()
        assert summary["evidence"] == len(ev) and summary["linked_spectra"] == 335307
        assert summary["peptides"] == len(pep) and summary["selected"] == allowed.sum()
        assert summary["groups"] == len(raw)
        totals[name] = dict(policy=policy, peptide_selection=ownership, source=source,
                            groups_affected=int(affected.sum()), groups_only_unlinked=int(lost.sum()),
                            groups_only_unlinked_ids=raw.index[lost].tolist(),
                            unlinked_corrected=float(unlinked[:, 10:20].sum()),
                            linked_corrected=float(direct[:, 10:20].sum()),
                            all_corrected=float(both[:, 10:20].sum()),
                            selected_corrected=float(groups[:, 10:20].sum()),
                            channels_lost_if_linked_only=int(((both[:, 10:20] > 0) & (direct[:, 10:20] == 0)).sum()),
                            groups_sha256=mq.sha(folder / "protein-groups.tsv"))
    return totals

def audit(args):
    assert (args.out / "jar.sha256").read_text() == mq.sha(args.jar)
    profiles = {"published": effects.table(args.inputs / "proteinGroups.txt").set_index("id")}
    for name in [*PROFILES, "effects"]:
        folder = args.out / name
        assert json.loads((folder / "analysis-status.json").read_bytes()) == {"status": "completed", "exit_code": 0}
        warning = (folder / "WARNINGS.md").read_text(encoding="utf8")
        assert "Licensed search skipped" in warning
        if name == "effects":
            continue
        if name in ("features", "combined", "peptides"):
            assert mq.sha(folder / "protein-groups.tsv") == effects.ROLLUPS[name]
        if PROFILES[name][2] == "linked":
            assert "Linked-only sensitivity" in warning
        profiles[name] = effects.table(args.out / name / "protein-groups.tsv").set_index("id")
    sums = measurements(args, profiles)
    print("Verified raw and corrected reporter intensities and channel counts", flush=True)
    draw_file = args.out / "draws.txt"
    if draw_file.exists():
        raise FileExistsError("Supply a clean work area for independent permutation draws")
    subprocess.run([shutil.which("pwsh") or "powershell", "-NoProfile", "-File", effects.PERS / "draws.ps1",
                    draw_file], check=True, timeout=120)
    draws = draw_file.read_text().splitlines()
    assert len(draws) == 100500 and draws[100000] == "1,0,3,2,4,5"
    orders = [[int(t) for t in row.split(",")] for row in draws[100000:]]
    folder = args.out / "effects"
    comparison = effects.compare(args, profiles, folder, orders)
    results = effects.table(folder / "selections.tsv")
    comparison.pop("changed_corrected_groups")  # The razor profiles here start at evidence, not peptides.
    for panel in ("own", "common"):
        counts = comparison["panels"][panel]
        for first, second in [("features", "linked"), ("razor", "razor_linked"), ("combined", "combined_linked")]:
            left, right = [results[(results.panel == panel) & (results.profile == p)].set_index("id") for p in (first, second)]
            comparison_key = second + "_vs_all"
            counts[comparison_key] = effects.transitions(left, right)
            shared = left.index.intersection(right.index)
            for test in ("t_pass", "anova_pass"):
                flip = left.loc[shared, test] != right.loc[shared, test]
                counts[comparison_key][test + "_changed_ids"] = shared[flip].tolist()
    effects.validate(args)
    report = dict(study="P144", source="PXD057390", licensed_search=False, jar_sha256=mq.sha(args.jar),
                  verifier_sha256=mq.sha(Path(__file__)), figure_sha256=effects.FIGURE,
                  evidence_rows=221513, spectra=335307, peptides=99225, protein_groups=9280,
                  profiles=sums, downstream=comparison, outputs={p.name: mq.sha(p) for p in sorted(folder.glob("*.tsv"))},
                  versions=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__,
                                scipy=effects.scipy.__version__, openpyxl=effects.openpyxl.__version__))
    with (args.out / "results.json").open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "figure", "jar", "java", "out"):
        parser.add_argument("--" + key, required=True, type=lambda x: Path(x).resolve())
    parser.add_argument("--phase", choices=["generate", "audit", "both"], default="both")
    args = parser.parse_args()
    effects.validate(args)
    if args.phase != "audit":
        generate(args)
    if args.phase != "generate":
        audit(args)


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the named input or dependency before retrying.", exc, file=sys.stderr)
        sys.exit(3)
    except (AssertionError, OSError, ValueError, KeyError, subprocess.SubprocessError):
        print("FAIL2. Do not use partial results. Check versions, assignments and controls.", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(2)
