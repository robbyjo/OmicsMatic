# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the packaged native MaxLFQ workflow against the six PXD002370 Ratio2 exports."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from benchmark import (ARCHIVE_SHA256, FILES, check_profiles, compare, factors, read_export,
                       require, rows, sha)


def verify(args, root, folder):
    result = {"jar_sha256": sha(args.jar), "licensed_execution": False, "source_files": FILES,
              "scripts": {n: sha(Path(__file__).with_name(n)) for n in ("benchmark.py", "verify.py")}}
    design, groups, refs = read_export(folder)
    cases = {}

    def call(name, mode, path, *options, code=0):
        target = root / name
        command = [args.java, "-Xmx2g", "-jar", args.jar, "maxlfq", mode,
                   "--input", path, *options, "--out", target, "--no-config", "--no-log"]
        p = subprocess.run(command, cwd=root, capture_output=True, timeout=240)
        require(p.returncode == code, f"{name} unexpected exit {p.returncode}")
        state = json.loads((target / "analysis-status.json").read_bytes())
        require(state["exit_code"] == code and (target / "WARNINGS.md").stat().st_size > 0, "Diagnostics")
        if code:
            marker = b"SKIP3" if code == 3 else b"FAIL2"
            require(marker in p.stdout+p.stderr and not list(target.glob("*.tsv")), "Failed input handling")
        return target

    for key, extra, delayed, minimum, stabilize, msms in [
            ("default", [], True, 2, False, False),
            ("msms", ["--msms", "required"], True, 2, False, True),
            ("stabilized", ["--stabilize", "yes"], True, 2, True, False),
            ("no_normalization", ["--normalization", "none"], False, 2, False, False),
            ("one_ratio", ["--min-ratios", "1"], True, 1, False, False)]:
        dest = call(key, "evidence", folder / "evidence.txt", "--peptides", folder / "peptides.txt", *extra)
        f, objective = factors(dest, design, groups, delayed)
        profiles, checked = check_profiles(dest, groups, f, minimum, stabilize, msms)
        cases[key] = dict(normalization=objective, checks=checked, released=compare(profiles, refs),
                          tables={n.name: sha(n) for n in dest.glob("*.tsv")})
    require(cases["stabilized"]["checks"]["stabilized"] > 0, "No eligible stabilized edge")
    require(cases["default"]["checks"]["edges"] > cases["msms"]["checks"]["edges"], "MS/MS test")
    require(cases["one_ratio"]["checks"]["edges"] > cases["default"]["checks"]["edges"], "Minimum test")
    result["cases"] = cases

    # An independently constructed, identifiable summed-fraction design. Each feature has
    # an exact two-sample match after correction by (2, 1/2, 1), with geometric mean one.
    header = "protein\tfeature\trun\tsample\tintensity\tmsms\n"
    data = root / "fractions.tsv"
    with data.open("x", encoding="utf8") as f:
        f.write(header)
        for i, (x, y) in enumerate([(1, 4), (7, 2), (13, 22), (0, 10), (4, 0)]):
            for run, sample, value in [("r1", "A", x), ("r2", "A", y), ("r3", "B", 2*x + y/2)]:
                f.write(f"G\tF{i}\t{run}\t{sample}\t{value}\t1\n")
    dest = call("fractions", "quantify", data)
    actual = {r["run"]: float(r["factor"]) for r in rows(dest / "normalization.tsv")}
    require(set(actual) == {"r1", "r2", "r3"} and
            max(abs(actual[key]-value) for key, value in zip(sorted(actual), [2, 0.5, 1])) < 1e-7,
            "Fractionated normalization")
    fitted = list(rows(dest / "profiles.tsv"))
    require(len(fitted) == 2 and {r["sample"]: float(r["raw_sum"]) for r in fitted} == {"A": 63, "B": 69}
            and len({r["component"] for r in fitted}) == 1
            and all(r["protein"] == "G" and int(r["component"]) > 0 and abs(float(r["lfq"])-66) < 1e-5
                    for r in fitted), "Fractionated protein and conserved raw sum")
    result["fraction_lfq"] = {r["sample"]: float(r["lfq"]) for r in fitted}
    result["fraction_factors"] = actual
    call("absent", "quantify", root / "missing.tsv", code=3)
    bad = root / "bad.tsv"
    bad.write_text(header+"p\tx\tr1\tA\t10\t1\np\ty\tr2\tB\t8\t1\n", encoding="ascii")
    call("disconnected", "quantify", bad, code=2)
    isolated = call("no_edge", "quantify", bad, "--normalization", "none")
    require("NO_RESULT" in (isolated / "WARNINGS.md").read_text(), "Empty graph")
    require(sha(args.jar) == result["jar_sha256"] and all(sha(folder / k) == v for k, v in FILES.items()),
            "Input changed during validation")
    result.update(status="PASS", skip_exit=3, invalid_exit=2, no_result=True, commands=9)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", type=Path)
    source.add_argument("--tables", type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Use a new path for the aggregate report.\n")
    if not shutil.which(args.java) or not args.jar.is_file() or (
            not args.archive.is_file() if args.archive else not all((args.tables / k).is_file() for k in FILES)):
        parser.exit(3, "SKIP3. Restore Java, the JAR and the five original Ratio2 tables.\n")
    args.java = str(Path(shutil.which(args.java)).resolve())
    args.jar = args.jar.resolve()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.archive:
            require(sha(args.archive) == ARCHIVE_SHA256, "Wrong archive")
            folder = root / "original"
            folder.mkdir()
            with ZipFile(args.archive) as z:
                for name in FILES:
                    (folder / name).write_bytes(z.read("txt/" + name))
        else:
            folder = args.tables.resolve()
        report = verify(args, root, folder)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
