# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic P144 and P230 numerical controls and actual protein-groups handoffs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy.optimize import nnls


COMMIT = "e88b12057c220219159457da333f936c6e5c63c0"
FILE = "TMTTenPlexQuantitationMethod.cpp"
SHA = "4511beaec28be00b66303700f3eb9da219fdee04b65657241889b44888c3cf15"


def check(valid, message):
    if not valid:
        raise ValueError(message)


def write(path, header, data):
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(data)
    return path


def read(path):
    with path.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def method(source):
    data = (source / FILE).read_bytes()
    check(hashlib.sha256(data).hexdigest() == SHA, "Restore the pinned OpenMS channel definition")
    entries = re.findall(r'channels_\.push_back\(IsobaricChannelInformation\("([^"]+)",\s*(\d+), "",'
                         r'\s*([\d.]+), \{([^}]+)\}', data.decode())
    check([int(row[1]) for row in entries] == list(range(10)), "unexpected channel order")
    names = [row[0] for row in entries]
    masses = np.array([float(row[2]) for row in entries])
    destinations = np.array([list(map(int, row[3].split(","))) for row in entries])
    return names, masses, destinations


def verify(args, root):
    names, masses, destinations = method(args.source)

    def run(label, mode, table, *opts, downstream=False, status=0):
        out = root / label
        command = "protein-groups" if downstream else "reporter-quant"
        result = subprocess.run([args.java, "-jar", args.jar, command, mode, "--input", table, *opts,
                                 "--out", out, "--no-log", "--no-config"], cwd=root,
                                timeout=120, text=True, capture_output=True)
        check(result.returncode == status, result.stdout + result.stderr)
        check(json.loads((out / "analysis-status.json").read_text())["exit_code"] == status, label)
        if status:
            marker = {2: "FAIL2", 3: "SKIP3"}[status]
            check(marker in result.stderr and marker in (out / "WARNINGS.md").read_text(), label)
            check(not any(out.glob("*.tsv")), "partial output")
        return out

    rng = np.random.default_rng(144230)
    factors = rng.integers(1, 50, size=(10, 4)) / 10
    lot = write(root / "lot.tsv", ["channel", "minus2", "minus1", "plus1", "plus2"],
                [[names[i], *factors[i]] for i in reversed(range(10))])
    proteins = write(root / "groups.tsv",
                     ["Protein IDs", "Unique peptides", "Reverse", "Potential contaminant", "Only identified by site"],
                     [["A", 2, "", "", ""], ["B", 1, "", "", ""], ["flag", 1, "+", "", ""],
                      ["low", 1, "", "", ""], ["empty", 1, "", "", ""]])
    assignments = write(root / "assign.tsv", ["spectrum", "protein_id", "pif"],
                        [["s0", "A", .75], ["s1", "A", .9], ["s2", "B", .82], ["s3", "flag", .85],
                         ["s4", "low", .749], ["s5", "empty", 1], ["s6", "empty", .9]])
    sample_names = ["Reporter intensity corrected " + str(i) for i in range(10)]
    design = write(root / "design.tsv", ["sample", "group"], [[s, i // 5] for i, s in enumerate(sample_names)])
    expected_headers = ["observed", *names]
    result = {}
    for basis in ("total", "relative"):
        # Each column models a unit source channel. Out-of-panel impurities remain losses.
        matrix = np.zeros((10, 10))
        for j, row in enumerate(factors):
            matrix[j, j] = 100 - sum(row) if basis == "total" else 100
            for target, amount in zip(destinations[j], row):
                if target >= 0:
                    matrix[target, j] = amount
            matrix[:, j] /= 100 if basis == "total" else 100 + sum(row)
        known = rng.integers(40, 650, size=(5, 10)).astype(float)
        observed = known @ matrix.T
        observed[1] = [100, 2, 0, 0, 60, 20, 3, 0, 5, 0]
        spectra = []
        for i, measurements in enumerate(observed):
            for j, signal in enumerate(measurements):
                # Fixed decimal centroids. Zero-intensity centroids must be ignored.
                spectra.append([f"s{i}", "%.6f" % (masses[j] + .0005), signal])
                spectra.append([f"s{i}", "%.6f" % masses[j], 0])
                if signal > 0:
                    spectra.append([f"s{i}", "%.6f" % (masses[j] - .002), 9000])
        spectra.extend([["s5", "126.130726", 10000], ["s5", "130.138145", 10000]])
        rng.shuffle(spectra)
        peaks = write(root / "peaks.tsv", ["spectrum", "mz", "intensity"], spectra)
        output = run(basis, "tmt", peaks, "--proteins", proteins, "--assignments", assignments,
                     "--correction", lot, "--basis", basis, "--min-pif", ".75")
        response = read(output / "response.tsv")
        check(list(response[0]) == expected_headers, "response labels")
        np.testing.assert_allclose([[float(r[c]) for c in names] for r in response], matrix, atol=1e-15)
        qc = read(output / "spectra.tsv")
        check([r["status"] for r in qc] == ["included"]*4 + ["below_pif", "no_reporters", "no_peak_rows"],
              "PIF or peak selection")
        measured = read(output / "reporters.tsv")
        check(len(measured) == 70 and all(r["corrected"] == "NA" for r in measured[40:]), "exclusions")
        np.testing.assert_allclose([float(r["target_mz"]) for r in measured[:10]], masses)
        np.testing.assert_allclose([float(r["raw"]) for r in measured[:50]], observed.ravel())
        solutions = [nnls(matrix, row) for row in observed[:4]]
        fits = np.array([x for x, _ in solutions])
        np.testing.assert_allclose(fits[[0, 2, 3]], known[[0, 2, 3]], rtol=1e-12)
        actual = np.array([float(r["corrected"]) for r in measured[:40]]).reshape(4, 10)
        np.testing.assert_allclose(actual, fits, atol=1e-10, rtol=1e-12)
        np.testing.assert_allclose([float(r["relative_residual"]) for r in qc[:4]],
                                   [res / np.linalg.norm(row) for (_, res), row in zip(solutions, observed)],
                                   atol=1e-12)
        groups = output / "protein-groups.tsv"
        prepared = read(groups)
        check(all(r[c] == "NA" for r in prepared[3:] for c in sample_names), "missing protein signal")
        filtered = run(basis + "-handoff", "tmt", groups, "--design", design, downstream=True)
        retained = read(filtered / "matrix.tsv")
        check([r["protein_id"] for r in retained] == ["A", "B"], "TMT downstream filter")
        np.testing.assert_allclose([[float(r[c]) for c in sample_names] for r in retained],
                                   [fits[0]+fits[1], fits[2]], rtol=1e-12)
        result[basis] = dict(corrected=40, handoff_values=20,
                             max_error=float(np.max(np.abs(actual-fits))))
    # Distinct supplied counts. One partially observed protein and one below the inclusion rule.
    counts = write(root / "counts.tsv", ["Protein IDs", "observable_peptides"],
                   [["A", 5], ["B", 12], ["C", 4], ["D", 10]])
    samples = [f"sample-{i}" for i in range(6)]
    targets = np.array([[10, 20, 30, 40, 50, 60], [1, 2, 3, 4, 5, 6], [8, 4, 2, 16, 0, 64], [100, 0, 0, 0, 0, 0]])
    measurements = []
    for i, num in enumerate([5, 12, 4, 10]):
        for j, sample in enumerate(samples):
            total = num * targets[i, j]
            for uid, weight in enumerate([.75, .25]):
                measurements.append([sample, "ABCD"[i], str(2*i+uid), total*weight if total else "NA"])
    values = write(root / "values.tsv", ["sample", "protein_id", "measurement", "intensity"], measurements)
    raw = run("ibaq", "ibaq", values, "--proteins", counts) / "protein-groups.tsv"
    groups = read(raw)
    np.testing.assert_allclose([[0 if r[c] == "NA" else float(r[c]) for c in samples] for r in groups], targets)
    design = write(root / "i-design.tsv", ["sample", "group"], [[s, i//3] for i, s in enumerate(samples)])
    filtered = run("ibaq-handoff", "ibaq", raw, "--design", design, downstream=True)
    kept = read(filtered / "matrix.tsv")
    check([r["protein_id"] for r in kept] == list("ABC"), "iBAQ group completeness")
    expected = np.log2(np.where(targets[:3] > 0, targets[:3], np.nan))
    expected[2, 4] = np.quantile(expected[:2, 4], .01)
    np.testing.assert_allclose([[float(r[c]) for c in samples] for r in kept], expected, atol=1e-12)
    run("missing", "tmt", root / "missing", status=3)
    bad = write(root / "bad_counts.tsv", ["Protein IDs", "observable_peptides"], [["A", 0]])
    run("bad", "ibaq", values, "--proteins", bad, status=2)
    return dict(tmt=result, ibaq_values=24, ibaq_handoff_values=18, missing_input=3, invalid_denominator=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.java = args.java.absolute()
    args.jar = args.jar.absolute()
    check(not args.out.exists(), "Choose a new report path")
    with TemporaryDirectory(dir=args.source.absolute()) as temp:
        result = verify(args, Path(temp))
    with args.jar.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    result.update(command="reporter-quant", status="PASS", source_commit=COMMIT, source_sha256=SHA,
                  numpy=np.__version__, scipy=scipy.__version__, jar_sha256=digest)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, sort_keys=True, indent=2)
        f.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
