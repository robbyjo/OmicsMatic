#!/usr/bin/env python3
"""Check native report export using public GWASdata HapMap controls. Python 3.9+."""
import argparse
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

REVISION = "e2b1d2ba07377bcf1a21a6634ab45e4c1189c405"
URL = f"https://raw.githubusercontent.com/bioc/GWASdata/{REVISION}/inst/extdata/"
SCANS = ["illumina_raw_data/GENEVA_1M_HapMap_%d.csv" % n for n in (5, 37, 58)]
PINS = {
    SCANS[0]: "e86244c5e10674e8ecf4b625125e530356a60b00c453f8c41bc4fd135d692fdd",
    SCANS[1]: "8e18c4b25e44e20b2cad853590d5ded319391c58e62eb8f29e99b91c4edcdc08",
    SCANS[2]: "a8675feee2466ba5ebc7baff459583163e490d0594039343b020bc5f443ff7bf",
    "illumina_subj.map": "9582b39ff33630580ce4b38f3b8a9b4178cf5a6b2d899c34420e8292b0e05aff",
}


class Unavailable(Exception):
    pass


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def sources(data, download):
    for name, expected in PINS.items():
        path = data / name
        if download:
            path.parent.mkdir(exist_ok=True, parents=True)
            try:
                with urllib.request.urlopen(URL + name, timeout=60) as src:
                    path.write_bytes(src.read())
            except OSError as exc:
                raise Unavailable(f"Could not fetch {name}. Supply --data with the pinned files. {exc}") from exc
        if not path.is_file():
            raise Unavailable(f"Missing {path}. Supply inst/extdata from GWASdata {REVISION} or use --download.")
        require(digest(path) == expected, f"Unexpected file content in {name}. Restore revision {REVISION}.")


def table(path):
    return [row.split() for row in path.read_text(encoding="utf-8").splitlines()]


def read_scan(path):
    with path.open(encoding="utf-8", newline="") as f:
        next(line for line in f if line.strip() == "[Data]")
        rows = list(csv.DictReader(f))
    require(len({r["Sample.ID"] for r in rows}) == 1, "Expected one assay per CSV")
    calls = {}
    for r in rows:
        calls[r["SNP.Name"]] = {}
        for strand in ("Top", "Forward"):
            pair = (r[f"Allele1...{strand}"], r[f"Allele2...{strand}"])
            calls[r["SNP.Name"]][strand] = ("0", "0") if pair == ("-", "-") else pair
    require(len(calls) == len(rows) == 3300, "Unexpected marker count")
    return rows[0]["Sample.ID"], calls


def verify(args, data):
    scans = dict(read_scan(data / name) for name in SCANS)
    coords = {fields[1]: fields for fields in table(data / "illumina_subj.map")}
    sample_ids = list(scans)
    markers = list(scans[sample_ids[0]])
    require(len(scans) == 3 and all(s.keys() == coords.keys() for s in scans.values()),
            "All three assay scans must cover the supplied MAP")

    def run(name, options, expected=0, warning=None):
        dest = args.out / name
        cmd = [args.java, "-jar", str(args.jar), "genomestudio", "plink-report", "--no-config",
               "--no-log", "--out", str(dest), *map(str, options)]
        p = subprocess.run(cmd, capture_output=True, text=True, errors="replace", timeout=180)
        if p.returncode == 3 and expected != 3:
            raise Unavailable(f"{name} skipped. Check the packaged SQLite runtime. {p.stderr}")
        require(p.returncode == expected, f"{name} returned {p.returncode} instead of {expected}. {p.stderr}")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        label = {2: "failed", 3: "skipped"}.get(expected, "completed-with-warnings" if warning else "completed")
        require(status == {"status": label, "exit_code": expected}, f"{name} status mismatch")
        if warning:
            notes = (dest / "WARNINGS.md").read_text(encoding="utf-8")
            require(warning in notes and warning in p.stderr, f"{name} omitted warning {warning}")
        if expected:
            require(not any(dest.glob("genotypes.*")), f"{name} published partial genotypes")
        return dest

    reports = args.out / "reports.txt"
    reports.write_text("".join(str(data / name) + "\n" for name in SCANS), encoding="utf-8")
    common = ["--report-list", reports, "--map", data / "illumina_subj.map"]
    pedigree = {sid: [sid, sid, "0", "0", "0", "-9"] for sid in scans}
    checks = {}

    def compare(dest, strand, people, snps):
        require(table(dest / "genotypes.map") == [coords[m] for m in snps], f"{dest.name} MAP mismatch")
        actual = table(dest / "genotypes.ped")
        require([line[:6] for line in actual] == list(people.values()), f"{dest.name} pedigree mismatch")
        for sid, line in zip(people, actual):
            require(line[6:] == [a for m in snps for a in scans[sid][m][strand]], f"{dest.name} PED mismatch")
        checks[dest.name] = len(people) * len(snps)

    compare(run("top", common, warning="No --fam supplied"), "Top", pedigree, markers)
    compare(run("forward", common + ["--strand", "forward"], warning="No --fam supplied"),
            "Forward", pedigree, markers)

    # Retain two scans in report order despite the reversed FAM rows.
    chosen = {sid: ["group", sid, "0", "0", "2", "-9"] for sid in sample_ids[::2]}
    fam = args.out / "selected.fam"
    fam.write_text("".join(" ".join(fields) + "\n" for fields in reversed(list(chosen.values()))),
                   encoding="utf-8")
    exclude = args.out / "excluded.txt"
    exclude.write_text(markers[0] + "\n" + markers[-1] + "\n", encoding="utf-8")
    compare(run("selected", common + ["--fam", fam, "--exclude-markers", exclude],
                warning="outside the supplied FAM"), "Top", chosen, markers[1:-1])

    # Small, constructed cases exercise conditions absent from the study controls.
    header = "SNP Name\tSample ID\tChr\tPosition\tAllele1 - Top\tAllele2 - Top\n"
    first = "m1\ts1\t1\t10\tA\tG\n"

    def report(name, rows):
        path = args.out / (name + ".txt.gz")
        with gzip.open(path, "wt", encoding="utf-8") as file:
            file.write(header + rows)
        return ["--report", path]

    tri = run("triallelic", report("triallelic", first + "m1\ts2\t1\t10\tC\tC\n"),
              warning="more than two observed alleles")
    require(table(tri / "multiallelic-markers.tsv") == [["marker", "observed_alleles"], ["m1", "ACG"]]
            and [line[6:] for line in table(tri / "genotypes.ped")] == [["A", "G"], ["C", "C"]],
            "Expected all three observed alleles to survive with a warning")
    run("partial", report("partial", "m1\ts1\t1\t10\tA\t-\n"), 2, "Unsupported or partial genotype")
    run("duplicate", report("duplicate", first * 2), 2, "Duplicate sample and SNP")
    run("incomplete", report("incomplete", first + "m2\ts2\t1\t20\tT\tT\n"), 2, "Incomplete report")
    run("conflict", report("conflict", first + "m1\ts2\t1\t11\tT\tT\n"), 2, "Conflicting chromosome")
    run("unavailable", ["--report", args.out / "absent.txt"], 3, "SKIP3")

    pairs = [pair for scan in scans.values() for pair in scan.values()]
    no_calls = sum(pair["Top"] == ("0", "0") for pair in pairs)
    differences = sum(pair["Top"] != pair["Forward"] for pair in pairs)
    require((no_calls, differences) == (612, 4525), "Unexpected source calls or strand differences")
    return {"result": "passed", "operation": "genomestudio plink-report",
            "revision": REVISION, "inputs_sha256": PINS, "jar_sha256": digest(args.jar),
            "assays": len(scans), "markers": len(markers), "verified_pairs": checks,
            "no_calls_per_full_export": no_calls, "ordered_top_forward_differences": differences,
            "synthetic_controls": {"warning": ["triallelic"],
                                   "failed_as_expected": ["partial", "duplicate", "incomplete", "conflict"],
                                   "skipped_as_expected": ["unavailable"]}}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--out", type=Path, required=True, help="new directory")
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--data", type=Path, help="GWASdata inst/extdata directory")
    source.add_argument("--download", action="store_true", help="fetch four pinned public files temporarily")
    args = ap.parse_args()
    if not args.jar.is_file() or not shutil.which(args.java):
        raise Unavailable("Provide --jar with the full CLI and --java with a Java executable.")
    require(not args.out.exists(), "Use a new --out directory")
    args.out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=args.out) as temp:
        data = args.data.resolve() if args.data else Path(temp).resolve()
        sources(data, args.download)
        result = verify(args, data)
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"PASS. Reviewed TOP and Forward PED/MAP exports and expected warnings. See {args.out / 'summary.json'}.")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print(f"SKIP3. {exc}", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc} Review the cause and retry in a fresh directory.", file=sys.stderr)
        sys.exit(2)
