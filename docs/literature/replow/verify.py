"""Independent P165 numerical checks. Requires Python >=3.11 and openpyxl."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import random
import statistics
import subprocess
import tempfile
import urllib.request
from decimal import Decimal as D, localcontext
from pathlib import Path

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447109.1/41588_2026_2673_MOESM4_ESM.xlsx"
SHA = "17d231345e14383942b464c205648a05aa6922e72dc7aaacd981ecaeb8d91860"
PI = D("3.14159265358979323846264338327950288419716939937510582097494459")


def write(file, header, rows):
    with file.open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)
    return file


def data(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def summary(folder):
    return {r["metric"]: r["value"] for r in data(folder / "summary.tsv")}


def run(opts, root, name, op, file, *flags, code=0):
    folder = root / name
    cmd = [opts.java, "-jar", opts.jar.resolve(), "replow", op, "--input", file, *flags,
           "--out", folder, "--no-config", "--no-log"]
    p = subprocess.run(cmd, cwd=root, capture_output=True, timeout=90)
    assert p.returncode == code, (name, p.returncode, p.stderr[:300])
    assert json.loads((folder / "analysis-status.json").read_text())["exit_code"] == code
    if code:
        assert not (folder / "summary.tsv").exists()
        assert ("SKIP3" if code == 3 else "FAIL2") in (folder / "WARNINGS.md").read_text()
    return folder


def ratio(x, mean, n, rate):
    # Direct density ratio in 50-digit decimal arithmetic, independent of the Java log implementation.
    variance = mean * (1 - mean) / n
    normal = (-((x - mean)**2) / (2 * variance)).exp() / (2 * PI * variance).sqrt()
    null = rate * (-rate * x).exp()
    return normal / null


def model(opts, root):
    rng = random.Random(165)
    rate, background, controls = {}, [], []
    for j in (1, 2):
        eligible = 20000 + 1000*j
        positive = 1200 + 300*j
        background.append(D(positive) / eligible)
        for g in range(6):
            size = positive // 6
            total = D(rng.randrange(2800, 26000)) / 100000
            controls.append([g, j, eligible, positive, size, total])
            rate[g, j] = D(size) / total
    config = write(root / "bg.tsv", "group replicate eligible positive group_positive sum_fraction", controls)
    samples, expected = [], []
    prior = D("0.000003")
    for i in range(360):
        g = i % 6
        row = [i, g]
        fractions, totals = [], []
        for j in (1, 2):
            n = rng.randrange(500, 8000)
            k = rng.randrange(1, 35)
            e = D(rng.randrange(0, 999)) / 1000
            row.extend([n, k, e])
            fractions.append((k - e) / n)
            totals.append(n)
        samples.append(row)
        mean = sum(fractions) / 2
        individual = [ratio(x, x, totals[j], rate[g, j+1]) * prior / background[j]
                      for j, x in enumerate(fractions)]
        contributions = [ratio(x, mean, totals[j], rate[g, j+1]) for j, x in enumerate(fractions)]
        joint = contributions[0] * contributions[1] * prior / (sum(background)/2)
        expected.append((joint.ln(), [r.ln() for r in contributions], [r.ln() for r in individual], fractions))
    header = "id group total_1 observed_1 expected_1 total_2 observed_2 expected_2"
    pairs = write(root / "pairs.tsv", header, samples)
    report = {}
    for mode in ("component", "standalone"):
        folder = run(opts, root, mode, "score", pairs, "--background", config, "--individual", mode)
        rows = data(folder / "scores.tsv")
        assert len(rows) == len(expected)
        errors = []
        retained = 0
        for i, (r, (joint, c, s, x)) in enumerate(zip(rows, expected)):
            assert int(r["id"]) == i
            a, b = c if mode == "component" else s
            for key, ref in zip(("joint", "component_1", "component_2", "individual_1",
                                 "individual_2", "fraction_1", "fraction_2"), [joint, *c, a, b, *x]):
                errors.append(abs(float(r[key]) - float(ref)))
            keep = min(joint, a, b) > 0
            retained += keep
            assert r["retained"] == ("yes" if keep else "no")
        assert max(errors) < 1e-11
        assert int(summary(folder)["retained"]) == retained
        report[mode] = dict(retained=retained, rows=len(rows), checked=len(errors), max_error=max(errors))
    missing = root / "absent.tsv"
    run(opts, root, "no-model", "score", pairs, "--background", missing, "--individual", "standalone", code=3)
    malformed = write(root / "bad.tsv", header, [samples[0], samples[0]])
    run(opts, root, "bad", "score", malformed, "--background", config, "--individual", "component", code=2)
    return report


def decisions(opts, root):
    rows = list(itertools.product((-1, 0, 1), repeat=3))
    records = write(root / "signs.tsv", "id joint individual_1 individual_2",
                    ([i, *values] for i, values in enumerate(rows)))
    result = run(opts, root, "signs", "retain", records)
    assert [r["retained"] for r in data(result / "decisions.tsv")] == [
        "yes" if min(x) > 0 else "no" for x in rows]
    return summary(result)


def published(opts, root):
    import openpyxl
    source = opts.source / "p165.xlsx"
    if source.exists():
        payload = source.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=100) as r:
            payload = r.read(16_000_000)
    assert hashlib.sha256(payload).hexdigest() == SHA
    book = openpyxl.load_workbook(io.BytesIO(payload), read_only=True, data_only=True)
    try:
        rows = iter(book["Supp. Table 5"].values)
        columns = next(rows)
        fields = [columns.index(k) for k in ("BAF", "BAF_ampseq")]
        pairs = [(row[fields[0]], row[fields[1]]) for row in rows]
    finally:
        book.close()
    assert len(pairs) == 844
    source = write(root / "fractions.tsv", "BAF BAF_ampseq", pairs)
    result = run(opts, root, "compare", "fractions", source)
    observed = data(result / "pairs.tsv")
    assert len(observed) == len(pairs)
    for (a, b), row in zip(pairs, observed):
        assert float(row["difference"]) == a - b
        assert row["above_10pct"] == str(a > .1).lower()
        assert row["ampseq_above_10pct"] == str(b > .1).lower()
    q = summary(result)
    a, b = zip(*pairs)
    assert [int(q[k]) for k in ("higher", "lower", "equal")] == [485, 328, 31]
    assert [int(q[k]) for k in ("above_10pct", "ampseq_above_10pct", "both_above_10pct")] == [10]*3
    assert abs(float(q["pearson"]) - statistics.correlation(a,b)) < 1e-13
    assert abs(float(q["mean_difference"]) - statistics.mean(x-y for x,y in pairs)) < 1e-14
    assert abs(float(q["mean_absolute_difference"]) - statistics.mean(abs(x-y) for x,y in pairs)) < 1e-14
    return q


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions for verification")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder, localcontext() as context:
        context.prec = 50
        dest = Path(folder)
        result = dict(jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                      source=URL, sha256=SHA, model=model(args,dest), signs=decisions(args,dest),
                      table5=published(args,dest), scope="Analytical controls and released pairs. No replicate scores released in Table 5.")
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
