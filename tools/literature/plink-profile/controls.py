"""Portable cross-check of native profiles against an installed PLINK 1.9."""
import csv
import math
import os
from pathlib import Path
import random
import shutil
import subprocess


def _check(ok, detail):
    if not ok:
        raise ValueError(detail)


def _write(path, rows):
    with path.open("x", encoding="ascii", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def _fixture(root):
    # Duplicate IIDs across families make an IID-only join detectable.
    samples = []
    for i in range(12):
        fid = "family" + str(i)
        samples.extend([(fid, "p1", "0", "0", 1, -9), (fid, "p2", "0", "0", 2, -9),
                        (fid, "child", "p1", "p2", 1 + i % 2, -9)])
    samples.append(("uncalled", "p1", "0", "0", 2, -9))
    _write(root / "panel.fam", samples)
    keep = [s[:2] for s in samples if s[0] not in {"family1", "family4", "family5", "family9"}
            and s[:2] != ("family0", "child")]
    _write(root / "keep.txt", reversed(keep))
    rng = random.Random(481949)
    bim, weights = [], []
    body = bytearray(b"\x6c\x1b\x01")
    alleles = [("A", "C"), ("T", "G"), ("AT", "A"), ("G", "GT"), ("C", "T"), ("A", "G")]
    for j in range(40):
        a1, a2 = alleles[j % len(alleles)]
        marker = "v" + str(j)
        bim.append((1 + j // 20, marker, 0, 100 + 10 * (j % 20), a1, a2))
        calls = []
        for i in range(12):
            p1, p2 = rng.randrange(3), rng.randrange(3)
            child = int(rng.randrange(2) < p1) + int(rng.randrange(2) < p2)
            for dosage in (p1, p2, child):
                if j < 2:
                    calls.append(2 * j)  # Monomorphic in both orientations.
                elif j < 4:
                    calls.append(None)  # No calls in any sample.
                elif j == 4:
                    calls.append(2 if len(calls) % 3 == 2 else 1)
                else:
                    calls.append(None if rng.randrange(7) == 0 else dosage)
        calls.append(None)
        # Variant-major BED, low bits first. Input calls count BIM A1.
        codes = {2: 0, 1: 2, 0: 3, None: 1}
        for start in range(0, len(samples), 4):
            body.append(sum(codes[v] << (2*k) for k, v in enumerate(calls[start:start+4])))
        if j < 38:
            coefficient = (1 + j % 11) * (-1 if j % 3 == 0 else 1) / 16
            weights.append((marker, a1 if j % 2 == 0 else a2, coefficient))
    _write(root / "panel.bim", bim)
    (root / "panel.bed").write_bytes(body)
    rng.shuffle(weights)
    matched = len(weights)
    # v38 has a mismatched allele, v39 is unweighted, one ID is absent.
    weights.extend([("v38", "C", 71), ("not_in_bim", "G", -67)])
    _write(root / "plain.txt", weights)
    _write(root / "wide.txt", [("row", "variant", "unused", "effect", "other", "beta")] +
           [(i, marker, ".", ea, ".", w) for i, (marker, ea, w) in enumerate(weights, 1)])
    return {s[:2] for s in samples}, set(keep), matched, sum(2 * abs(w) for _, _, w in weights[:matched])


def _tool(value):
    path = Path(value)
    return str(path.resolve() if path.is_file() else Path(shutil.which(str(value)) or value).resolve(strict=True))


def _run(command, root):
    env = dict(os.environ, TEMP=str(root), TMP=str(root), TMPDIR=str(root))
    p = subprocess.run(command, cwd=root, env=env, capture_output=True, timeout=180)
    _check(p.returncode == 0, (command[0], p.returncode, (p.stdout + p.stderr)[-800:]))


def _profile(path, native):
    with path.open(encoding="utf-8", newline="") as stream:
        if native:
            rows = csv.DictReader(stream, delimiter="\t")
        else:
            header = next(stream).split()
            rows = (dict(zip(header, line.split(), strict=True)) for line in stream if line.strip())
        records = {}
        for row in rows:
            sample = row["FID"], row["IID"]
            _check(sample not in records, ("Duplicate score", sample))
            records[sample] = row
        return records


def verify(java, jar, plink, root):
    """Use a fresh scratch directory and return only aggregate comparison fields."""
    java, plink = _tool(java), _tool(plink)
    jar, root = str(Path(jar).resolve(strict=True)), Path(root).resolve(strict=True)
    _check(root.is_dir() and not any(root.iterdir()), "Supply a new, empty control directory")
    identities, selected, n, scale = _fixture(root)
    results = {}
    cases = {
        "average": (),
        "sum": ("sum",),
        "center": ("center",),
        "omit": ("omit",),
        "nonfounders": ("nonfounders",),
        "subset": ("keep",),
        "wide_sum": ("wide", "sum"),
        "subset_omit": ("wide", "keep", "omit"),
        "subset_center": ("wide", "keep", "center", "nonfounders"),
    }
    for key, modes in cases.items():
        case = root / key
        case.mkdir()
        prefix = str(root / "panel")
        wide = "wide" in modes
        weights = str(root / ("wide.txt" if wide else "plain.txt"))
        upstream = [plink, "--bfile", prefix, "--memory", "128", "--threads", "1", "--out", "original"]
        native = [java, "-Djava.io.tmpdir=" + str(case), "-jar", jar, "plink-tools",
                  "--task", "score", "--bfile", prefix, "--weights", weights,
                  "--out", "native", "--no-config", "--no-log"]
        if "keep" in modes:
            for cmd in (upstream, native):
                cmd.extend(["--keep", str(root / "keep.txt")])
        if "nonfounders" in modes:
            upstream.append("--nonfounders")
            native.extend(["--nonfounders", "true"])
        upstream.extend(["--score", weights])
        if wide:
            upstream.extend(["2", "4", "6", "header"])
            native.extend(["--columns", "2,4,6", "--header", "true"])
        else:
            upstream.extend(["1", "2", "3"])
        if "sum" in modes:
            upstream.append("sum")
            native.extend(["--mode", "sum"])
        if "center" in modes:
            upstream.append("center")
            native.extend(["--center", "true"])
        if "omit" in modes:
            upstream.append("no-mean-imputation")
            native.extend(["--missing", "omit"])
        _run(upstream, case)
        _run(native, case)
        expected = _profile(case / "original.profile", False)
        actual = _profile(case / "native" / "scores.tsv", True)
        _check(set(actual) == set(expected) == (selected if "keep" in modes else identities),
               (key, "FID/IID membership"))
        metric = "SCORESUM" if "sum" in modes else "SCORE"
        worst = 0.0
        zero_calls = 0
        for sample, row in expected.items():
            java_row = actual[sample]
            for field in ("CNT", "CNT2"):
                _check(int(row[field]) == int(java_row[field]), (key, sample, field, row[field], java_row[field]))
            count = int(row["CNT"])
            denominator = count if "omit" in modes else 2 * n
            _check(int(java_row["DENOM"]) == denominator, (key, sample, "DENOM", java_row["DENOM"], denominator))
            if count == 0:
                zero_calls += 1
                _check(bool(java_row["status"].strip()), (key, sample, "missing status"))
            reference, measured = float(row[metric]), float(java_row[metric])
            # PLINK .profile prints six significant digits. Allow half a unit
            # at that precision plus roundoff in the weighted contributions.
            unit = 10 ** (math.floor(math.log10(abs(reference))) - 5) if reference else 0
            delta = abs(measured - reference)
            _check(math.isfinite(measured) and delta <= unit / 2 + 128 * math.ulp(scale),
                   (key, sample, metric, reference, measured))
            worst = max(worst, delta)
        _check(zero_calls == 1, (key, "uncalled samples", zero_calls))
        results[key] = dict(metric=metric, rows=len(actual), all_missing=zero_calls,
                            max_abs_error_vs_printed=worst)
    return dict(samples=len(identities), matched_variants=n, cases=results,
                compared_profiles=sum(r["rows"] for r in results.values()))
