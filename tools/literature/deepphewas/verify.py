"""Compare both Java classification policies with unmodified R counts on synthetic data."""
import argparse
import collections
import csv
import datetime
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request

REV = "5674e9c5c9ef7936a05a5917664d2c3ba787ae74"
BASE = "https://raw.githubusercontent.com/Richard-Packer/DeepPheWAS/" + REV + "/"
MAP = "phecode_map_rollup_ICD10.gz"
DEFS = "phecode_definitions.gz"
PINS = {
    "R/phecode_generating.R": "111b72245787dc72034a92858fc84ef1924826b7795212c1bd8f759e320a6134",
    "inst/extdata/" + MAP: "6359c8fa9224ff455e6f7dfc3ee14c60c01d435e93507ccbe7c77aa488583a8b",
    "inst/extdata/" + DEFS: "a4b9a5015db948df4aff9c99fcbdd4d07492f8c35ae16d9553a2abb4282332ea",
}


def read(path, sep="\t"):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def prepare(root, local):
    for name, digest in PINS.items():
        file = Path(name).name
        if local:
            data = (local / file).read_bytes()
        else:
            with urllib.request.urlopen(BASE + name, timeout=60) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Unexpected source file " + file)
        (root / file).write_bytes(data)
    mapping = read(root / MAP, ",")
    codes = list(dict.fromkeys(r["ICD10"] for r in mapping))
    assert len(codes) == 9060 and len(mapping) == 14649
    patients = ["s%03d" % i for i in range(84)]
    (root / "people.tsv").write_text("eid\n" + "\n".join(patients) + "\n", encoding="utf-8")
    events = ["eid\tcode\tdate\tsource"]
    for i, code in enumerate(codes):
        date = datetime.date(2023, 1, 1) - datetime.timedelta(days=i % 2200)
        source = ("ICD10_1", "ICD10_2", "MD")[i % 3]
        events.append(f"{patients[i % 80]}\t{code}\t{date}\t{source}")
    events.extend(["s080\tE119\t2020-03-03\tICD10_1", "s080\tE119\t2020-03-03\tICD10_1",
                   "s080\tE111\t2010-04-05\tMD", "s081\tE109\t2011-04-05\tICD10_2",
                   "s082\tB83\t2015-02-03\tMD", "s083\tE119\tNA\tMD",
                   "s083\tE119\t2020-01-01\tcancer", "s083\tno-match\t2020-01-01\tMD"])
    (root / "events.tsv").write_text("\n".join(events) + "\n", encoding="utf-8")


def reference(root, rscript):
    subprocess.run([rscript, "--vanilla", Path(__file__).with_name("reference.R").resolve()],
                   cwd=root, check=True, stdout=sys.stderr)

def compare(root, java, jar, label):
    expected = read(root / "expected.tsv")
    targets = list(dict.fromkeys(r["phecode"] for r in expected))
    by_key = {(r["phecode"], r["eid"]): (r["package_count"], r["earliest_date"]) for r in expected}
    assert len(by_key) == len(expected) == 84 * len(targets)
    assert by_key["134", "s082"] == ("2", "2015-02-03")
    assert by_key["250.2", "s080"] == ("3", "2010-04-05")
    assert by_key["250.2", "s081"] == ("NA", "NA")
    unique = collections.defaultdict(set)
    for row in read(root / MAP, ","):
        unique[row["ICD10"]].add(row["PHECODE"])
    records = collections.Counter()
    for row in read(root / "events.tsv"):
        if row["date"] != "NA" and row["source"] in {"ICD10_1", "ICD10_2", "MD"}:
            records.update((p, row["eid"]) for p in unique[row["code"]])
    report = dict(source_commit=REV, sha256=PINS, icd10_keys=9060, mapped_links=14649,
                  extra_links=14649-sum(map(len, unique.values())), roster=84,
                  targets=len(targets), comparisons_per_run=len(by_key), policies={})
    for minimum in (1, 2):
        dest = root / (label + str(minimum))
        cmd = [java, "-jar", jar, "phewas", "deep", "--input", "events.tsv", "--roster", "people.tsv",
               "--map", MAP, "--definitions", DEFS, "--phecodes", ",".join(targets),
               "--out", dest]
        if minimum > 1:
            cmd.extend(["--min-records", str(minimum)])
        run = subprocess.run(cmd, cwd=root, capture_output=True, text=True)
        if run.returncode:
            raise RuntimeError(run.stderr[-2000:])
        assert "Duplicate map links" in run.stderr
        observed = read(dest / "phenotypes.tsv")
        assert len(observed) == len(expected)
        seen = set()
        counts = collections.defaultdict(collections.Counter)
        for row in observed:
            key = row["phecode"], row["eid"]
            assert key not in seen
            seen.add(key)
            package, date = by_key[key]
            assert (row["package_count"], row["earliest_date"]) == (package, date), key
            n = records[key]
            assert int(row["source_records"]) == n, key
            status = ("excluded" if package == "NA" else "control" if package == "0" else
                      "case" if n >= minimum else "below_threshold")
            assert row["classification"] == status, key
            counts[key[0]][status] += 1
            if n:
                counts[key[0]]["extra_map_matches"] += int(package) - n
        totals = read(dest / "summary.tsv")
        assert [r["phecode"] for r in totals] == targets
        for row in totals:
            for name in ("cases", "controls", "excluded", "below_threshold", "extra_map_matches"):
                key = name[:-1] if name in ("cases", "controls") else name
                assert int(row[name]) == counts[row["phecode"]][key]
        report["policies"][str(minimum)] = dict(sorted(sum(counts.values(), collections.Counter()).items()))
    return report


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--sources", type=Path, help="Flat directory containing all three pinned files")
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        prepare(work, args.sources)
        reference(work, args.rscript)
        print(json.dumps(compare(work, args.java, args.jar.resolve(), "java"), indent=2))
