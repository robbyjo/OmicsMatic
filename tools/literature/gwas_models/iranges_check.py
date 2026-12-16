"""Replay the two published IRanges coordinate analyses and test diagnostic behavior."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(value, message):
    if not value:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def diagnostics(args):
    directory = args.out / "diagnostics"
    directory.mkdir()
    example = directory / "interval.tsv"
    other = directory / "other.tsv"
    bad = directory / "reversed.tsv"
    header = "id\tseqnames\tstart\tend\tstrand\n"
    example.write_text(header + "peak\tchr12\t85279786\t85280928\t*\n")
    other.write_text(header + "point\tchr12\t85280929\t85280929\t*\n")
    bad.write_text(header + "wrong\tchr12\t12\t10\t*\n")
    missing = directory / "absent"
    cases = [
        ("missing-file", "resize", ["--input", missing, "--width", "160"], 3),
        ("missing-r", "resize-original", ["--input", example, "--width", "160", "--rscript", missing], 3),
        ("invalid-range", "resize", ["--input", bad, "--width", "1"], 2),
        ("one-beyond", "overlaps", ["--query", example, "--subject", other], 0),
    ]
    result = {}
    for name, operation, options, exit_code in cases:
        target = directory / name
        proc = subprocess.run(["java", "-jar", args.jar, "iranges", operation,
                               *options, "--out", target, "--no-config", "--no-log"],
                              capture_output=True, text=True, timeout=120)
        require(proc.returncode == exit_code, (name, proc.returncode, proc.stderr[-400:]))
        status = read(target / "analysis-status.json")
        require(status["exit_code"] == exit_code, (name, status))
        if exit_code:
            diagnostic = "SKIP3" if exit_code == 3 else "FAIL2"
            require(diagnostic in proc.stdout + proc.stderr and not (target / "ranges.tsv").exists(),
                    (name, diagnostic))
        else:
            diagnostic = "zero hits, retained query count"
            with (target / "counts.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            require(len(rows) == 1 and rows[0]["hits"] == "0" and rows[0]["query_id"] == "peak",
                    (name, rows))
            require("No overlapping pairs" in (target / "WARNINGS.md").read_text(), name)
        result[name] = {"code": exit_code, "diagnostic": diagnostic}
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for item in ("jar", "rscript", "r-library", "windows", "plots", "historical", "current", "peaks", "out"):
        p.add_argument("--" + item, type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    require(sha(args.jar) == args.jar_sha256, "Unexpected executable")
    require(args.workers > 0, "Choose a positive worker count")
    args.out.mkdir(parents=True)
    tools = Path(__file__).resolve().parents[1]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    evidence = {"jar_sha256": args.jar_sha256, "diagnostics": diagnostics(args)}
    windows = args.out / "windows"
    subprocess.run([sys.executable, "-B", tools / "iranges_p013_compare.py", "--prepared", args.windows,
                    "--plots", args.plots, "--historical", args.historical, "--current", args.current,
                    "--jar", args.jar, "--jar-sha256", args.jar_sha256,
                    "--rscript", args.rscript, "--r-library", args.r_library,
                    "--workers", str(args.workers), "--out", windows], check=True, env=env)
    audit = read(windows / "P013-RESULTS.json")
    data = audit["input"]
    require(audit["jar_sha256"] == args.jar_sha256 and audit["all_five_tables_byte_identical"],
            "The window comparisons were incomplete")
    expected = {"all_rows": 673597, "all_retained": 673596, "all_dropped": 1,
                "complete_baseline_records": 14561317, "distinct_across_jobs": 504242,
                "baseline_distinct_selected_coordinates_absent": 0}
    require(all(data[key] == count for key, count in expected.items()), "Changed dyad counts")
    require(len(audit["checks"]) == 9 and len(data["jobs"]) == 8, "Missing source calls")
    drops = [(j["line"], j["dropped_input_row_numbers"]) for j in data["jobs"] if j["named_mm9_dropped"]]
    require(drops == [(123, [147872])], drops)
    for row in audit["checks"]:
        for mode in ("native", "original"):
            target = windows / row["case"] / mode
            status = read(target / "analysis-status.json")
            require(status["exit_code"] == 0 and status["status"].startswith("completed"), status)
            require(sha(target / "ranges.tsv") == row["coordinate_table_sha256"], row["case"])
    require("Dropped 1 out-of-bounds" in (windows / "line123/native/WARNINGS.md").read_text(),
            "Missing boundary warning")
    evidence["P013"] = {**expected, "historical": audit["historical_r"], "second": audit["second_r"],
                        "excluded": drops, "checks": audit["checks"],
                        "width160_placement_confirmed_by_authors": False}

    prepare = read(args.peaks / "PREPARE.json")
    require(prepare["workbook_sha256"] == "cc5101918e2377eedac6ad9bc73a0ce7aaccf441ec0ffa6412efb97675e6c689",
            "Wrong P094 workbook")
    counts = {"cage-adjusted": 12944, "cage-unadjusted": 11974, "snp": 871, "h3k27ac": 6883, "cs17": 100039}
    require({s: item["hit_pairs"] for s, item in prepare["series"].items()} == counts, "Changed overlap counts")
    require(prepare["series"]["cage-adjusted"]["calculated_pairs_absent_in_workbook"] == 0 and
            prepare["series"]["cage-adjusted"]["workbook_pairs_absent_in_calculated"] == 0,
            "Published CAGE pairs differ")
    with (args.peaks / "snp-absent.tsv").open() as f:
        absent = list(csv.DictReader(f, delimiter="\t"))
    require(absent == [{"peak": "chr12-85279786-85280928", "subject": "chr12-85280929-85280929"}],
            "The one-base discrepancy changed")
    records = {}
    for mode in ("native", "original"):
        target = args.out / mode
        cmd = [sys.executable, "-B", tools / "iranges_p094_run.py", "--jar", args.jar,
               "--prepared", args.peaks, "--out", target, "--mode", mode]
        if mode == "original":
            cmd.extend(["--rscript", args.rscript, "--r-library", args.r_library, "--runtime-version", "2.40.0"])
        subprocess.run(cmd, check=True, env=env)
        run = read(target / "RUN.json")
        require(run["jar_sha256"] == args.jar_sha256, "Changed JAR")
        records[mode] = {key: row["output_sha256"] for key, row in run["series"].items()}
    require(records["native"] == records["original"] and set(records["native"]) == set(counts),
            "Native and original tables differ")
    evidence["P094"] = {"preparation": prepare, "one_beyond": absent, "hashes": records["native"]}
    sources = [Path(__file__), tools / "iranges_p013_compare.py", tools / "iranges_p094_run.py"]
    evidence["code"] = {x.name: sha(x) for x in sources}
    write(args.out / "comparison.json", evidence)
    print("Checked 9 window tables, 5 overlap comparisons and 4 diagnostic cases")


if __name__ == "__main__":
    main()
