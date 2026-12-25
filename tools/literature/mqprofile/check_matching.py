# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent calibration, decision, provenance and held-out feature checks for maxlfq match."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import sys
from zipfile import ZipFile

from reference import align

HEADER = "id run sample set fraction charge mass time intensity protein feature".split()
ZIP_SHA = "4ba737fe62d3c2b8f1990cf03b733c2cb15baa491a56615a30c185fd6dba14ed"
EVIDENCE_SHA = "96dc192f3da4be6ac4bc3edd505e8d00c3655294a78f643fdc660f826a25a56e"
PEAKS_SHA = "352940588a10fbd028456c8d1d59fea1be5afb955d725adb921d5faa83700f8d"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def run(args, name, data, *opts, expected=0):
    src = args.out/(name+".tsv")
    if data is not None:
        with src.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, HEADER, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    out = args.out/name
    command = [args.java, "-Xmx2g", "-jar", args.jar, "maxlfq", "match", "--input", src,
               "--out", out, "--no-config", "--no-log", *opts]
    p = subprocess.run(command, cwd=args.out, capture_output=True, timeout=300)
    check(p.returncode == expected, f"{name} exit {p.returncode} / {p.stderr[-1000:]}")
    status = json.loads((out/"analysis-status.json").read_bytes())
    check(status["exit_code"] == expected, f"{name} incorrect status")
    warnings = (out/"WARNINGS.md").read_text(encoding="utf-8")
    if expected:
        check(not list(out.glob("*.tsv")), "Unexpected partial tables")
        check(("SKIP3" if expected == 3 else "FAIL2") in warnings, "Missing failure explanation")
    else:
        check("FDR" in warnings, "Missing transfer warning")
    return out


def decision(rows, idx, times, components):
    """All-pairs reference. No mass index or Java candidate lists."""
    def label(x):
        return x["protein"], x["feature"], x["charge"]
    target = rows[idx]
    if target["protein"]:
        return "DIRECT", None
    candidates = []
    for j, source in enumerate(rows):
        if (not source["protein"] or target["run"] == source["run"]
                or target["charge"] != source["charge"] or target["set"] != source["set"]
                or abs(target["fraction"]-source["fraction"]) > 1 or components[idx] != components[j]):
            continue
        a, b = target["mass"], source["mass"]
        ppm = abs(a-b)/min(a, b)*1e6
        dt = abs(times[idx]-times[j])
        if ppm <= 5 and dt < .5:
            candidates.append((math.hypot(ppm/5, dt/.5), source["id"], j))
    if not candidates:
        return "NO_MATCH", None
    if len({label(rows[j]) for _, _, j in candidates}) > 1:
        return "AMBIGUOUS", None
    j = min(candidates)[2]
    if any(x["run"] == target["run"] and label(x) == label(rows[j]) for x in rows):
        return "PRESENT", None
    return "TRANSFER", j


def controls(args):
    rng = random.Random(32025)
    features = []
    for r in range(5):
        for i in range(86):
            # Different subsets give a nontrivial hierarchy. Run 4 stays disconnected.
            if (r == 1 and i < 15) or (r == 2 and i > 65):
                continue
            t = 4+i*.85
            time = t + r*.78 + .52*math.sin(t*.16+r) + rng.gauss(0, .013)
            if i in (8, 42, 69) and r == 1:
                time += 6
            mass = (600+7*i)*(1+rng.gauss(0, .4e-6))
            seen = (i+2*r) % 5 < 3
            features.append(dict(id=f"r{r}p{i}", run=f"R{r}", sample=f"S{r}", set="Y" if r == 4 else "X",
                                 fraction=1+r//2, charge=2+i%2, mass=mass, time=time, intensity=2+i+r,
                                 protein=f"G{i//5}" if seen else "", feature=f"P{i}" if seen else ""))
    rng.shuffle(features)
    times, components = align(features, 5, 20, 10)
    decisions = [decision(features, i, times, components) for i in range(len(features))]
    def key(i, j):
        x = features[j]
        return features[i]["run"], x["protein"], x["feature"], x["charge"]
    wanted = Counter(key(i, j) for i, (_, j) in enumerate(decisions) if j is not None)
    out = run(args, "nonlinear", features)
    observed = list(table(out/"matches.tsv"))
    check(len(observed) == len(features), "Wrong feature count")
    delta = 0.
    for i, (x, z) in enumerate(zip(features, observed)):
        state, j = decisions[i]
        if j is not None and wanted[key(i, j)] > 1:
            state, j = "COMPETING", None
        check(x["id"] == z["id"] and state == z["status"], f"Transfer decision at {i}")
        check(z["donor"] == (features[j]["id"] if j is not None else ""), f"Donor at {i}")
        check(int(z["component"]) == components[i], f"Component at {i}")
        delta = max(delta, abs(times[i]-float(z["aligned_time"])))
    check(delta < 1e-8 and len(list(table(out/"merges.tsv"))) == 3, "KDE or tree mismatch")
    reverse = run(args, "reversed", reversed(features))
    check({x["id"]: x for x in observed} == {x["id"]: x for x in table(reverse/"matches.tsv")},
          "Different results after reordering input")
    run(args, "missing", None, expected=3)
    run(args, "duplicate", features+[features[0]], expected=2)
    return dict(features=len(features), max_time_error=delta, reverse_identical=True,
                counts=Counter(r["status"] for r in observed), missing=3, duplicate=2)

def raw_tables(path):
    check(sha(path) == ZIP_SHA, "Use the original PXD002370 Ratio2_txt.zip")
    coordinates = []
    by_peak = defaultdict(list)
    with ZipFile(path) as z:
        h = hashlib.sha256()
        with z.open("txt/allPeptides.txt") as f:
            header = f.readline()
            h.update(header)
            columns = header.decode("utf-8-sig").strip().split("\t")
            indices = [columns.index(k) for k in ("Raw file", "Charge", "m/z", "Retention time",
                                                  "Intensity", "MS/MS IDs")]
            for i, line in enumerate(f):
                h.update(line)
                fields = line.rstrip(b"\r\n").split(b"\t")
                run_id, charge, mz, rt, intensity, scan = [fields[j].decode() for j in indices]
                zc = int(charge)
                # Use the measured peak m/z. Avoid the predicted Mass, modified
                # sequence, evidence m/z and aligned or match-derived coordinates.
                mass = (float(mz)-1.0072764666)*zc
                check(mass > 0 and zc > 0 and float(intensity) > 0, "Unexpected invalid peak")
                coordinates.append((run_id, zc, mass, float(rt), intensity, scan))
                by_peak[run_id, charge, intensity].append(i)
        check(h.hexdigest() == PEAKS_SHA and len(coordinates) == 427634, "Wrong detected peaks")
        b = z.read("txt/evidence.txt")
        check(hashlib.sha256(b).hexdigest() == EVIDENCE_SHA, "Wrong evidence export")
    direct, vendor = {}, {}
    runs = {}
    reasons = Counter()
    for row in csv.DictReader(io.StringIO(b.decode("utf-8-sig")), delimiter="\t", quoting=csv.QUOTE_NONE):
        run_id = row["Raw file"]
        sample = runs.setdefault(run_id, row["Experiment"])
        check(sample == row["Experiment"], "Unexpected mixed samples")
        group = row["Protein group IDs"]
        typ = row["Type"]
        if (typ not in ("MULTI-MSMS", "MULTI-MATCH") or row["Reverse"] or row["Potential contaminant"]
                or not group.isdecimal() or float(row["Intensity"]) <= 0):
            reasons["not_eligible"] += 1
            continue
        # Preserve identity as opaque group, modified peptide ID and charge.
        label = (group, row["Mod. peptide ID"], int(row["Charge"]))
        check(label[1].isdecimal(), "Missing modified peptide key")
        hits = by_peak[run_id, row["Charge"], row["Intensity"]]
        if typ == "MULTI-MSMS":
            check(int(row["MS/MS Count"]) > 0, "Unverified tandem evidence")
            scans = set(row["MS/MS IDs"].split(";"))
            hits = [i for i in hits if coordinates[i][5] != "-1" and coordinates[i][5] in scans]
            target = direct
        else:
            # A historical transfer is only a separate agreement check.
            hits = [i for i in hits if abs(coordinates[i][3]-float(row["Retention time"])) <= .00501]
            target = vendor
        if len(hits) != 1:
            reasons[typ+"_unresolved"] += 1
            continue
        i = hits[0]
        if i in target:
            target[i] = None
            reasons[typ+"_repeat"] += 1
        else:
            target[i] = label
    vendor = {i: v for i, v in vendor.items() if v and i not in direct}
    direct = {i: v for i, v in direct.items() if v}
    check(len(runs) == 6 and len(direct) > 55000, "Insufficient linked direct peaks")
    return coordinates, direct, vendor, runs, reasons


def masked(rows, direct, samples, held):
    for i, (r, z, mass, time, intensity, _) in enumerate(rows):
        label = direct.get(i) if r != held else None
        yield dict(id=str(i), run=r, sample=samples[r], set="Ratio2", fraction=1, charge=z,
                   mass=mass, time=time, intensity=intensity, protein=label[0] if label else "",
                   feature=label[1] if label else "")


def assess(folder, peaks, direct, vendor, held):
    eligible = {v for i, v in direct.items() if peaks[i][0] != held}
    counts, states = Counter(), Counter()
    observed = 0
    for i, row in enumerate(table(folder/"matches.tsv")):
        observed += 1
        run_id, z, mass, rt, intensity, _ = peaks[i]
        status = row["status"]
        check(str(i) == row["id"] and row["run"] == run_id and int(row["charge"]) == z, "Changed order or key")
        check(float(row["intensity"]) == float(intensity), "Changed target intensity")
        check((status == "DIRECT") == (i in direct and run_id != held), "Leaked or dropped direct evidence")
        called = None
        if status == "TRANSFER":
            j = int(row["donor"])
            called = (row["protein"], row["feature"], z)
            check(peaks[j][0] not in (run_id, held) and direct.get(j) == called, "Indirect donor or leaked identity")
            check(abs(float(row["delta_ppm"])) <= 5 and abs(float(row["delta_minutes"])) < .5,
                  "Outside transfer window")
        if run_id != held:
            continue
        states[status] += 1
        if i in direct:
            counts["direct"] += 1
            counts["recoverable"] += int(direct[i] in eligible)
            if called:
                counts["correct" if called == direct[i] else "incorrect"] += 1
                counts["incorrect_recoverable"] += int(called != direct[i] and direct[i] in eligible)
        elif i in vendor:
            counts["historical"] += 1
            if called:
                counts["agree" if called == vendor[i] else "disagree"] += 1
        elif called:
            counts["unverified"] += 1
    check(observed == len(peaks) and counts["correct"] > 0 and counts["direct"] > 0, "Missing held-out data")
    check(states["TRANSFER"] == sum(counts[k] for k in ("correct", "incorrect", "agree", "disagree", "unverified")),
          "Unaccounted transfers")
    return dict(held=held, states=states, counts=counts)


def benchmark(args):
    peaks, direct, vendor, samples, reasons = raw_tables(args.archive)
    folds = []
    for i, held in enumerate(sorted(samples)):
        print("Holding out", held, flush=True)
        out = run(args, f"fold{i}", masked(peaks, direct, samples, held))
        folds.append(assess(out, peaks, direct, vendor, held))
        if i == 0:
            # Feed the matched linear measurements to the existing native quantifier.
            dest = args.out/"quantified"
            subprocess.run([args.java, "-Xmx2g", "-jar", args.jar, "maxlfq", "quantify", "--input",
                            out/"measurements.tsv", "--out", dest, "--no-log", "--no-config"],
                           cwd=args.out, timeout=300, check=True)
            profiles = sum(1 for _ in table(dest/"profiles.tsv"))
            check(profiles > 0, "No downstream protein profiles")
    total = sum((fold["counts"] for fold in folds), Counter())
    check(total["direct"] == len(direct) and total["historical"] == len(vendor), "Wrong truth totals")
    return dict(archive_sha256=ZIP_SHA, peaks_sha256=PEAKS_SHA, evidence_sha256=EVIDENCE_SHA,
                total_peaks=len(peaks), evidence_exclusions=reasons, folds=folds, totals=total,
                downstream_profile_rows=profiles, licensed_execution=False)


def complete(args):
    """Independently import both source tables and compare unmasked calls."""
    design = args.out/"design.tsv"
    names = {}
    with ZipFile(args.archive) as z:
        for name in ("allPeptides.txt", "evidence.txt"):
            with z.open("txt/"+name) as f, (args.out/name).open("xb") as out:
                shutil.copyfileobj(f, out)
    for row in table(args.out/"evidence.txt"):
        names[row["Raw file"]] = row["Experiment"]
    with design.open("x", encoding="utf-8", newline="") as f:
        print("run\tsample\tset\tfraction", file=f)
        for run_id, sample in sorted(names.items()):
            print(run_id, sample, "Ratio2", 1, sep="\t", file=f)
    prepared = args.out/"prepared"
    subprocess.run([sys.executable, "-B", Path(__file__).with_name("prepare.py").resolve(),
                    "--peaks", args.out/"allPeptides.txt", "--evidence", args.out/"evidence.txt",
                    "--design", design, "--out", prepared], cwd=args.out, check=True)
    peaks, direct, _, samples, _ = raw_tables(args.archive)
    output = run(args, "complete", masked(peaks, direct, samples, None))
    check(sha(prepared/"features.tsv") == sha(args.out/"complete.tsv"), "Import mismatch")
    runs = list(table(output/"runs.tsv"))
    counts = {k: sum(int(r[k]) for r in runs)
              for k in ("direct", "transfers", "unmatched", "ambiguous", "present", "competing")}
    check(sum(counts.values()) == len(peaks) and counts["direct"] == len(direct), "Incomplete run totals")
    return dict(runs=runs, counts=counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.java = shutil.which(args.java)
    if not args.java or not args.jar.is_file() or (args.archive and not args.archive.is_file()):
        parser.exit(3, "SKIP3. Restore Java, the JAR and the requested public archive.\n")
    args.jar = args.jar.resolve()
    args.out = args.out.resolve()
    args.out.mkdir()
    result = dict(controls=controls(args))
    print(result, flush=True)
    if args.archive:
        result["public"] = benchmark(args)
        result["complete"] = complete(args)
    (args.out/"checks.json").write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n",
                                        encoding="utf-8")


if __name__ == "__main__":
    main()
