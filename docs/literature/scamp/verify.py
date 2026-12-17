"""Compare scamp sleep against original SCAMP 2024_v4 numerical functions under GNU Octave."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import zipfile
import os

ARCHIVE_SHA256 = "05dd13b00edf8e50cbbc5431b11eb2d2980334e157baa78c05a9c7c483364844"
COLUMNS = ("stdur sfreq smax smeandur smedian oamean atcounts namean ameandur afreq atdur "
           "latency MeanWakeningsDur wmax WSdiff Pdoze Pwake").split()
HALF_HOUR = "amean s30 Pdoze30 Pwake30".split()
SCRIPTS = {"fly_histo.m", "fly_acthisto.m", "fly_sleepthresh.m", "sleepcalc3.m",
           "nanmax.m", "nansum.m", "nanmedian.m", "nanmean.m"}


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fixture(folder):
    n = 4 * 1440
    edge = [1] * n
    for start, end in [(0, 4), (14, 19), (27, 35), (716, 725), (1439, 1444),
                       (2140, 2150), (2222, 2229), (3520, 4370), (n - 7, n)]:
        edge[start:end] = [0] * (end - start)
    matrix = [edge, [0] * n, [1] * n]
    rng = random.Random(196)
    for p in (10, 25, 50, 75, 95):
        matrix.append([rng.randrange(1, 100) if rng.randrange(100) < p else 0 for _ in range(n)])
    with (folder / "activity.tsv").open("x", encoding="ascii", newline="") as stream:
        print("fly\tminute\tactivity", file=stream)
        for i, col in enumerate(matrix):
            for minute, value in enumerate(col, 1):
                print("ID" + str(i + 1), minute, value, sep="\t", file=stream)
    with (folder / "input.txt").open("x") as stream:
        for row in zip(*matrix):
            print(*row, file=stream)
    return len(matrix)


def reference(source, folder, exe):
    archive = source / "SCAMP.zip"
    check(digest(archive) == ARCHIVE_SHA256, "Download the pinned SCAMP 2024_v4 archive as SCAMP.zip")
    with zipfile.ZipFile(archive) as release:
        for name in SCRIPTS:
            member, = [x for x in release.namelist() if not x.startswith("__MACOSX/")
                       and x.endswith("/" + name) and x.split("/")[-2] in ("fset", "MeanWakeDur_v2", "sleepcalc")]
            (folder / name).write_bytes(release.read(member))
    # Direct numerical routines from the authors. No edits to the .m files.
    (folder / "comparison.m").write_text("""
file.f = dlmread('input.txt');
half = sleepcalc3(file,5,720);
full = sleepcalc3(file,5,1440);
for i = 1:21
    dlmwrite(sprintf('h%d.csv',i),half{i},'precision','%.17g');
    if i > 4
        dlmwrite(sprintf('f%d.csv',i),full{i},'precision','%.17g');
        means = [nanmean(half{i}(1:2:end,:),1); nanmean(half{i}(2:2:end,:),1); nanmean(full{i},1)];
        dlmwrite(sprintf('a%d.csv',i),means,'precision','%.17g');
    end
end
disp(version);
""", encoding="ascii")
    env = dict(os.environ, HOME=str(folder), OCTAVE_HISTFILE=os.devnull, OPENBLAS_NUM_THREADS="1")
    if (exe.parent.parent / "share" / "octave").exists():
        env["OCTAVE_HOME"] = str(exe.parent.parent)
    env["PATH"] = str(exe.parent) + os.pathsep + env["PATH"]
    p = subprocess.run([exe, "--no-init-file", "--no-history", "--no-gui", "--quiet", "comparison.m"],
                       env=env, cwd=folder, capture_output=True, timeout=240, text=True)
    check(p.returncode == 0, p.stderr[-1000:])
    return p.stdout.strip().splitlines()[-1]


def compare(folder, result, count):
    seen = nan = 0
    max_error = 0.0
    files = sorted(folder.glob("*.csv"))
    direct = {}
    for file in files:
        with file.open("r", encoding="ascii") as f:
            direct[file.stem] = list(csv.reader(f))
    check(len(direct) == 21 + 17 * 2, "incomplete original results")

    def check_table(name, bins, labels, first):
        nonlocal seen, nan, max_error
        with (result / name).open(encoding="utf8") as stream:
            records = list(csv.DictReader(stream, delimiter="\t"))
        check(len(records) == len(bins) * count, name)
        for pos, row in enumerate(records):
            fly, number = divmod(pos, len(bins))
            prefix, idx, day, phase = bins[number]
            check(row["fly"] == "ID" + str(fly + 1), "fly order")
            if day:
                check(int(row["day"]) == day, "day")
            else:
                check(row["days"] == "4", "average days")
            check(row["phase" if phase else "bin"] == (phase or str(idx % 48 + 1)), name)
            for offset, metric in enumerate(labels, first):
                expected = float(direct[prefix + str(offset)][idx][fly])
                value = float(row[metric])
                seen += 1
                if math.isnan(expected):
                    check(row[metric] == "NaN", "missing value " + metric)
                    nan += 1
                else:
                    check(abs(value - expected) < 1e-11, (name, pos, metric, expected, value))
                    max_error = max(max_error, abs(value - expected))

    check_table("half-hour.tsv", [("h", k, k // 48 + 1, "") for k in range(192)], HALF_HOUR, 1)
    periods = []
    for day in range(4):
        periods.extend([("h", day * 2, day + 1, "light"), ("h", day * 2 + 1, day + 1, "dark"),
                        ("f", day, day + 1, "full")])
    check_table("periods.tsv", periods, COLUMNS, 5)
    check_table("averages.tsv", [("a", i, 0, name) for i, name in enumerate(("light", "dark", "full"))],
                COLUMNS, 5)
    warning = (result / "WARNINGS.md").read_text()
    check("zero activity" in warning and "empty denominator" in warning, "missing data warnings")
    return dict(flies=count, days=4, metrics=len(HALF_HOUR) + len(COLUMNS), fields=seen, undefined=nan,
                max_abs_error=max_error)


def main():
    parser = argparse.ArgumentParser()
    for name in ("java", "jar", "source", "work", "receipt"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--octave", type=Path)
    args = parser.parse_args()
    source, folder, jar = args.source.resolve(), args.work.resolve(), args.jar.resolve()
    exe = (args.octave or source / "oct/bin/octave-cli.exe").resolve()
    folder.mkdir()
    count = fixture(folder)
    version = reference(source, folder, exe)
    codes = {}

    def run(name, file, expected):
        target = folder / name
        p = subprocess.run([args.java.resolve(), "-jar", jar, "scamp", "sleep",
                            "--activity", file, "--out", target, "--no-log", "--no-config"],
                           cwd=folder, capture_output=True, timeout=90)
        check(p.returncode == expected, (name, p.returncode, p.stderr[-500:]))
        check(json.loads((target / "analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            check(not list(target.glob("*.tsv")), "partial results")
            check(("SKIP3" if expected == 3 else "FAIL2") in (target / "WARNINGS.md").read_text(), name)
        codes[name] = expected
        return target

    actual = run("valid", folder / "activity.tsv", 0)
    data = compare(folder, actual, count)
    run("missing", folder / "absent.tsv", 3)
    invalid = folder / "incomplete.tsv"
    invalid.write_text("fly\tminute\tactivity\nA\t1\t0\nA\t3\t0\n", encoding="ascii")
    run("gap", invalid, 2)
    report = dict(jar_sha256=digest(jar), scamp_2024_v4_sha256=ARCHIVE_SHA256, octave=version,
                  synthetic_activity_sha256=digest(folder / "activity.tsv"), comparison=data, exit_codes=codes)
    with args.receipt.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
