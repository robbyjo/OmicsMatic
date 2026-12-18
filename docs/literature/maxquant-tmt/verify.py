"""Compare the packaged Java workflow against PXD057390 and independent matrix and relational calculations."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit(print("SKIP3. Supply NumPy and pandas, or skip the comparison.", file=sys.stderr) or 3)

RAW, CORRECTED, COUNTS = [
    ["Reporter intensity"+part+" "+str(j) for j in range(1, 11)]
    for part in ("", " corrected", " count")]
ALL = RAW + CORRECTED + COUNTS


def check(condition, what):
    if not condition:
        raise ValueError(what)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path, names, index="id"):
    table = pd.read_csv(path, sep="\t", usecols=[index]+names, quoting=csv.QUOTE_NONE, keep_default_na=False)
    check(table[index].is_unique, "Duplicate index in "+path.name)
    return table.set_index(index).sort_index()


def array(table, columns):
    return table[columns].to_numpy(dtype=float)


def run(args, directory, name, command):
    out = directory / name
    p = subprocess.run([args.java, "-Xmx2g", "-XX:ActiveProcessorCount=2", "-jar", args.jar,
                        "maxquant-tmt", *command, "--out", out], cwd=directory, timeout=900,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    check(p.returncode == 0, name+" failed "+p.stderr[-500:].decode(errors="replace"))
    check(json.loads((out / "analysis-status.json").read_text()) == {"status": "completed", "exit_code": 0}, name)
    check("Licensed search skipped" in (out / "WARNINGS.md").read_text(), "Runtime skip missing")
    return out


def summary(folder):
    with (folder / "summary.tsv").open() as f:
        return {r["metric"]: int(r["value"]) for r in csv.DictReader(f, delimiter="\t")}


def half_unit(x):
    # Published intensities have five significant digits. Printed zero is exact.
    return np.where(x > 0, 0.5 * 10.0**(np.floor(np.log10(np.where(x > 0, x, 1))) - 4), 0)


def compare_signals(calculated, reference, radius, what):
    check(calculated.shape == reference.shape and reference.shape[1] == 30, what+" dimensions")
    check(np.all(np.isfinite(calculated)) and np.all(np.isfinite(reference)), what+" nonfinite")
    check(np.array_equal(calculated[:, 20:], reference[:, 20:]), what+" count mismatch")
    values, target = calculated[:, :20], reference[:, :20]
    delta = np.abs(values-target)
    bounds = radius[:, :20]+half_unit(target)
    check(np.array_equal(values > 0, target > 0), what+" zero pattern")
    check(np.all(delta <= bounds+1e-10*np.maximum(1, target)), what+" beyond printed precision")
    rel = delta/np.where(target == 0, 1, np.maximum(values, target))
    return dict(rows=len(target), counts_exact=int(reference[:, 20:].size),
                intensity_exact=int(np.sum(delta == 0)), intensity_within_precision=int(delta.size),
                max_relative_error=float(rel.max()))


def aggregate(args, directory):
    folder = args.inputs
    evidence = read(folder/"evidence.txt", ["Peptide ID", "MS/MS IDs", "Type"]+ALL)
    peptides = read(folder/"peptides.txt", ["Unique (Groups)", "Protein group IDs"]+ALL)
    groups = read(folder/"proteinGroups.txt", ["Peptide IDs", "Peptide is razor", "Unique peptides",
                                               "Razor + unique peptides", "Protein IDs", "Reverse",
                                               "Potential contaminant", "Only identified by site"]+ALL)
    check((len(evidence), len(peptides), len(groups)) == (221513, 99225, 9280), "P144 dimensions")
    # The independent calculation uses the child-to-parent link. Java traverses the opposite way.
    parent = evidence["Peptide ID"]
    expected = evidence[ALL].groupby(parent).sum().reindex(peptides.index, fill_value=0)
    uncertainty = pd.DataFrame(half_unit(array(evidence, ALL)), index=evidence.index, columns=ALL)
    radii = uncertainty.groupby(parent).sum().reindex(peptides.index, fill_value=0)
    unique = peptides["Unique (Groups)"].eq("yes")
    owners = peptides.loc[unique, "Protein group IDs"].astype(int)
    shared = {}
    for gid, seq, flags in groups[["Peptide IDs", "Peptide is razor"]].itertuples():
        for pid, flag in zip(str(seq).split(";"), flags.split(";"), strict=True):
            if flag == "True":
                check(int(pid) not in shared, "Ambiguous razor peptide")
                shared[int(pid)] = gid
    check(len(shared) == len(peptides), "Razor assignments")
    results = {}
    for tag, policy, use_evidence in [("features", "unique", True), ("peptides", "unique", False),
                                      ("razor", "razor", False)]:
        params = ["aggregate", "--peptides", folder/"peptides.txt", "--groups", folder/"proteinGroups.txt",
                  "--peptides-used", policy]
        if use_evidence:
            params.extend(["--evidence", folder/"evidence.txt"])
        product = run(args, directory, tag, params)
        pep = read(product/"peptides.tsv", ALL)
        group = read(product/"protein-groups.tsv", ALL+["Protein IDs", "Reverse", "Potential contaminant",
                                                       "Only identified by site", "Selected peptides"])
        check(group.index.equals(groups.index) and pep.index.equals(peptides.index), tag+" IDs")
        for col in ["Protein IDs", "Reverse", "Potential contaminant", "Only identified by site"]:
            check(group[col].equals(groups[col]), tag+" flags or names")
        base = expected if use_evidence else peptides[ALL]
        np.testing.assert_allclose(array(pep, ALL), array(base, ALL), rtol=1e-12, atol=1e-10)
        assign = owners if policy == "unique" else pd.Series(shared)
        truth = base.loc[assign.index].groupby(assign).sum().reindex(groups.index, fill_value=0)
        np.testing.assert_allclose(array(group, ALL), array(truth, ALL), rtol=1e-12, atol=1e-10)
        counts = assign.value_counts().reindex(groups.index, fill_value=0)
        check(np.array_equal(group["Selected peptides"].values, counts.values), "Selected counts")
        report = dict(totals=summary(product), protein_sha256=sha(product/"protein-groups.tsv"),
                      assignments_sha256=sha(product/"assignments.tsv"))
        if policy == "unique":
            uncertainty = radii if use_evidence else pd.DataFrame(half_unit(base.values), index=base.index, columns=ALL)
            group_error = uncertainty.loc[assign.index].groupby(assign).sum().reindex(groups.index, fill_value=0)
            report["proteins"] = compare_signals(array(group, ALL), array(groups, ALL), group_error.values, tag)
            if use_evidence:
                report["peptides"] = compare_signals(array(pep, ALL), array(peptides, ALL), radii.values, "peptide")
        else:
            report["groups_with_different_counts"] = int((group[COUNTS] != groups[COUNTS]).any(axis=1).sum())
        results[tag] = report
    return results

def emissions(inputs):
    root = ET.parse(inputs/"mqpar.xml")
    check(root.findtext(".//maxQuantVersion") == "1.6.14.0", "Version")
    check(root.findtext(".//reporterNormalization") == "0", "Normalization")
    check(float(root.findtext(".//reporterPif")) == .75, "PIF threshold")
    check(float(root.findtext(".//reporterMassTolerance")) == .003, "MS2 tolerance")
    check("Peptides used for protein quantification\tUnique" in (inputs/"parameters.txt").read_text(), "Peptide filter")
    rtf = (inputs/"TMT-composition.rtf").read_text(errors="replace")
    check("TMT10_lot_TE264412" in rtf, "Expected TMT10 lot")
    channel_names = "126C 127N 127C 128N 128C 129N 129C 130N 130C 131N".split()
    # Independent calculation from the manufacturer's RTF and nominal masses.
    matrix = np.eye(10)*100
    for j, (name, entry) in enumerate(zip(channel_names, root.iter("IsobaricLabelInfo"), strict=True)):
        tag = "TMT10plex-Lys" + name
        line, = [s.split(tag)[1] for s in rtf.splitlines() if tag in s]
        parts = [float(x) for x in re.findall(r"\b[0-9]+\.[0-9]+\b", line)]
        check(tag == entry.findtext("internalLabel"), "Channel order")
        check(parts == [float(entry.findtext("correctionFactor"+k)) for k in ("M2", "M1", "P1", "P2")], "Lot mismatch")
        for offset, value in zip((-2, -1, 1, 2), parts, strict=True):
            target = str(int(name[:3])+offset)+name[-1]
            if target in channel_names:
                matrix[channel_names.index(target), j] = value
        matrix[:, j] /= 100+sum(parts)
    return matrix


def solve(observed, matrix):
    # Independent inverse per unique set of observed channels. Track rounding for each solve.
    masks = (observed > 0) @ (1 << np.arange(observed.shape[1]))
    computed = np.zeros_like(observed)
    error = np.zeros_like(observed)
    for mask in np.unique(masks):
        if not mask:
            continue
        rows = np.flatnonzero(masks == mask)
        cols = np.flatnonzero(mask & (1 << np.arange(observed.shape[1])))
        ix = np.ix_(rows, cols)
        inverse = np.linalg.inv(matrix[np.ix_(cols, cols)])
        computed[ix] = (observed[ix] @ inverse.T).clip(min=0)
        error[ix] = half_unit(observed[ix]) @ np.abs(inverse.T)
    return computed, error


def compare_matches(args, directory):
    folder = args.inputs
    ms = read(folder/"msms.txt", ["PIF", "Peptide ID", "Evidence ID"]+RAW+CORRECTED)
    check(len(ms) == 335307, "MS/MS table")
    matrix = emissions(folder)
    mode = ["--msms", folder/"msms.txt", "--mqpar", folder/"mqpar.xml"]
    run_dir = run(args, directory, "combined", ["aggregate", "--peptides-used", "unique", *mode,
                   "--peptides", folder/"peptides.txt", "--groups", folder/"proteinGroups.txt",
                   "--evidence", folder/"evidence.txt"])
    got = read(run_dir/"spectra.tsv", ["Peptide ID", "Evidence ID", "decision"]+CORRECTED)
    check(got.index.equals(ms.index) and got["Evidence ID"].equals(ms["Evidence ID"]) and
          got["Peptide ID"].equals(ms["Peptide ID"]), "ID changes")
    pif = ms["PIF"].replace({"NaN": np.nan, "": np.nan}).astype(float).values
    keep = pif >= .75
    decisions = np.where(np.isnan(pif), "MISSING_PIF", np.where(keep, "KEEP", "LOW_PIF"))
    check(np.array_equal(got["decision"], decisions), "PIF rule")
    obs, printed = array(ms, RAW), array(ms, CORRECTED)
    fit, error = solve(obs, matrix)
    singleton = (obs > 0).sum(axis=1) == 1
    check(np.array_equal(printed[singleton], obs[singleton]), "P144 single-channel behavior")
    fit[singleton] = obs[singleton]
    error[singleton] = half_unit(obs[singleton])
    np.testing.assert_allclose(array(got, CORRECTED), fit, rtol=1e-11, atol=1e-7)
    delta = np.abs(printed-fit)
    outside = delta > error + half_unit(printed) + 1e-9*np.maximum(printed, 1)
    details = dict(rows=len(got), intensities=int(fit.size), outside_precision=int(outside.sum()),
                   zero_changes=int(np.sum((printed > 0) != (fit > 0))),
                   max_abs_error=float(delta.max()), totals=summary(run_dir),
                   different_ids=ms.index[outside.any(axis=1)].tolist()[:30])
    # The source table can contain unlinked match-between-runs measurements. Retain each exactly once.
    ev = read(folder/"evidence.txt", ["Peptide ID", "MS/MS IDs"]+ALL)
    units = ms["Evidence ID"].values
    ix = ev.index.get_indexer(units)
    check((ix >= 0).all(), "Orphan MS/MS evidence")
    signals = np.column_stack((obs, fit, fit > 0))
    radii = np.column_stack((half_unit(obs), error, np.zeros_like(fit)))
    calculated = np.zeros((len(ev), 30))
    margin = np.zeros_like(calculated)
    np.add.at(calculated, ix[keep], signals[keep])
    np.add.at(margin, ix[keep], radii[keep])
    linked = ev["MS/MS IDs"].ne("").values
    reconstructed = read(run_dir/"linked-evidence.tsv", ALL)
    check(np.array_equal(reconstructed.index, ev.index[linked]), "Missing directly linked features")
    np.testing.assert_allclose(array(reconstructed, ALL), calculated[linked], rtol=1e-11, atol=1e-7)
    actual = array(ev, ALL)
    calculated[~linked] = actual[~linked]
    margin[~linked] = half_unit(actual[~linked])
    parent = ev["Peptide ID"].values
    pep = read(folder/"peptides.txt", ["Unique (Groups)", "Protein group IDs"]+ALL)
    groups = read(folder/"proteinGroups.txt", ALL)
    unique = pep["Unique (Groups)"].eq("yes")
    for tag, source, path in [("evidence", ev, None), ("peptides", pep, "peptides.tsv"),
                              ("groups", groups, "protein-groups.tsv")]:
        if tag == "peptides":
            ix = pep.index.get_indexer(parent)
        elif tag == "groups":
            ix = groups.index.get_indexer(pep.loc[unique, "Protein group IDs"].astype(int))
            calculated, margin = calculated[unique], margin[unique]
        if path:
            check((ix >= 0).all(), "Orphan "+tag)
            sums = np.zeros((len(source), 30))
            errors = np.zeros_like(sums)
            np.add.at(sums, ix, calculated)
            np.add.at(errors, ix, margin)
            calculated, margin = sums, errors
            test = read(run_dir/path, ALL)
            check(test.index.equals(source.index), tag+" order")
            np.testing.assert_allclose(array(test, ALL), calculated, rtol=1e-11, atol=1e-7)
        reference = array(source, ALL)
        diff = np.abs(calculated-reference)
        over = diff > margin+half_unit(reference)+1e-9*np.maximum(reference, 1)
        details[tag] = dict(rows=len(source), differences_over_precision=int(over[:, :20].sum()),
                            count_changes=int(np.count_nonzero(diff[:, 20:])),
                            changed_ids=source.index[over[:, :20].any(axis=1)].tolist()[:30])
    check(sha(run_dir/"assignments.tsv") == sha(directory/"features/assignments.tsv"), "Assignments")
    # Standalone and chained calculations must produce exactly the same linked rows.
    direct = run(args, directory, "direct", ["spectra", *mode])
    for name in ["spectra.tsv", "linked-evidence.tsv", "response.tsv"]:
        check(sha(direct/name) == sha(run_dir/name), "Standalone mismatch "+name)
    details["sha256"] = {name: sha(run_dir/name) for name in ("spectra.tsv", "protein-groups.tsv", "linked-evidence.tsv")}
    return details

def standalone(args, directory):
    # Different normalization convention. Include reduced systems and negative unconstrained values.
    rng = np.random.default_rng(144)
    n = 10
    weights = rng.uniform(0, 1, size=(n, n)) + 9*np.eye(n)
    measured = rng.uniform(0, 1000, size=(1024, n))
    measured[(np.arange(1024)[:, None] & (1 << np.arange(n))) == 0] = 0
    columns = [f"R{i+1}" for i in range(n)]
    source, matrix = directory/"measurements.tsv", directory/"matrix.tsv"
    pd.DataFrame(measured, columns=columns).to_csv(source, sep="\t", index_label="id")
    pd.DataFrame(weights, columns=columns, index=columns).to_csv(matrix, sep="\t", index_label="channel")
    target = run(args, directory, "modern", ["correct", "--matrix", matrix, "--input", source])
    result = read(target/"corrected.tsv", columns)
    expected, _ = solve(measured, weights/weights.sum(axis=1, keepdims=True))
    np.testing.assert_allclose(result.values, expected, rtol=1e-11, atol=1e-8)
    return dict(sets=len(result), clipped=int(np.sum((measured > 0) & (expected == 0))),
                max_error=float(np.max(np.abs(result.values-expected))))


def verify(args):
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose a new report file")
    args.jar = args.jar.resolve(strict=True)
    args.inputs = args.inputs.resolve(strict=True)
    manifest = Path(__file__).with_name("sources.json")
    pins = json.loads(manifest.read_text())
    for name, record in pins["files"].items():
        check(sha(args.inputs/name) == record["sha256"], "Unexpected input file "+name)
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                      sources_sha256=sha(manifest), aggregation=aggregate(args, directory),
                      msms=compare_matches(args, directory), correction=standalone(args, directory))
    historical = report["msms"]
    check(historical["outside_precision"] == 0 and historical["zero_changes"] == 0,
          "Check historical correction against P144")
    for tag in ("evidence", "peptides", "groups"):
        result = historical[tag]
        check(result["differences_over_precision"] == 0 and result["count_changes"] == 0,
              "Unexpected P144 discrepancy in " + tag + " " + str(result))
    report["status"] = "PASS"
    with args.out.open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "inputs", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    try:
        verify(parser.parse_args())
    except (PermissionError, FileNotFoundError) as exc:
        print("SKIP3. Supply readable inputs, Java and the JAR or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, IndexError, OSError, AssertionError, subprocess.TimeoutExpired, ET.ParseError) as exc:
        print("FAIL2. Check program, report path and pinned source tables.", exc, file=sys.stderr)
        sys.exit(2)
