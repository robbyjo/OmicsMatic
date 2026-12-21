# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline PLINK --het controls. Provide verified binaries and the pinned public inputs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import statistics
import subprocess
import sys

from controls import controls, printed, require


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(args, folder, expected=0):
    result = subprocess.run(args, cwd=folder, capture_output=True, timeout=600)
    if result.returncode != expected:
        raise RuntimeError(f"{Path(args[0]).name} returned {result.returncode}. "
                           f"{result.stderr[-650:]!r} {result.stdout[-350:]!r}")
    return result


def tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_panel(folder, command, plink, small):
    name = "small" if small else "ordinary"
    extra = ["small-sample"] if small else []
    run([plink, "--bfile", "panel", "--het", *extra, "--out", name, "--threads", "1", "--memory", "256"], folder)
    dest = folder / ("java-" + name)
    run([*command, "--bfile", "panel", "--small-sample", str(small).lower(), "--out", dest,
         "--sd", "sample", "--cutoff", "3", "--boundary", "strict"], folder)
    raw = [line.split() for line in (folder / (name + ".het")).read_text().splitlines()]
    require(raw[0] == ["FID", "IID", "O(HOM)", "E(HOM)", "N(NM)", "F"], "PLINK header")
    result = tsv(dest / "het.tsv")
    screen = tsv(dest / "screen.tsv")
    require(len(screen) == len(result) == len(raw) - 1 == 445, "GEUVADIS sample count")
    rates = []
    for row, data in zip(raw[1:], result):
        fid, iid, obs, exp, calls, f = row
        require([data[k] for k in ("FID", "IID", "O(HOM)", "N(NM)", "STATUS")] ==
                [fid, iid, obs, calls, "OK"], "PLINK sample identity, order or counts differ")
        printed(exp, float(data["E(HOM)"]), "Check PLINK E(HOM)")
        printed(f, float(data["F"]), "Check PLINK F")
        rate = (int(calls) - int(obs)) / int(calls)
        require(float(data["HET_RATE"]) == rate, "Check observed rate")
        rates.append(rate)
    mean, sd = statistics.mean(rates), statistics.stdev(rates)
    flagged = 0
    max_error = 0.0
    for row, check, rate in zip(result, screen, rates):
        require((row["FID"], row["IID"]) == (check["FID"], check["IID"]), "Check screen identity")
        z = (rate - mean) / sd
        max_error = max(max_error, abs(z - float(check["Z"])))
        expected = "REVIEW" if abs(z) > 3 else "KEEP"
        require(check["DECISION"] == expected, "Check population screen")
        flagged += expected == "REVIEW"
    require(max_error < 1e-10, "Z differs from independent calculation")
    return dict(matched=len(result), mean=mean, sd=sd, review=flagged, max_z_error=max_error,
                smallest_n=min(int(r["N(NM)"]) for r in result),
                largest_n=max(int(r["N(NM)"]) for r in result),
                het_sha256=sha(dest / "het.tsv"), screen_sha256=sha(dest / "screen.tsv"),
                upstream_sha256=sha(folder / (name + ".het")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["refs", "jar", "java", "plink", "plink2", "work"]:
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    folder, refs, jar, java, plink, plink2 = (p.resolve() for p in
        (args.work, args.refs, args.jar, args.java, args.plink, args.plink2))
    here = Path(__file__).resolve().parent
    meta = json.loads((here / "references.json").read_text(encoding="utf-8"))
    lock = json.loads((here.parent / "plink-runtime-lock.json").read_text(encoding="utf-8"))
    for exe, key, member in [(plink, "plink1", "plink.exe"), (plink2, "plink2", "plink2.exe")]:
        require(sha(exe) == lock["archives"][key]["members"][member], "Use pinned PLINK executables")
    for name, source in meta["sources"].items():
        require(sha(refs / name) == source["sha256"], "Check " + name)
    folder.mkdir(parents=True)
    result = dict(jar_sha256=sha(jar), plink=sha(plink), plink2=sha(plink2),
                  sources=meta["sources"], articles=meta["article_ids"])
    result["controls"] = controls(folder / "synthetic", plink, java, jar)
    source, = (refs / name for name in meta["sources"] if name.endswith(".pgen"))
    run([plink2, "--pfile", source.with_suffix(""), "--make-bed", "--out", "panel",
         "--threads", "1", "--memory", "800"], folder)
    with (folder / "panel.bim").open(encoding="utf-8") as f:
        result["markers"] = sum(1 for line in f if line.strip())
    result["bed"] = {k: sha(folder / ("panel." + k)) for k in ("bed", "bim", "fam")}
    command = [java, "-jar", jar, "plink-tools", "--task", "het", "--no-log", "--no-config"]
    for small in [False, True]:
        result["small" if small else "ordinary"] = check_panel(folder, command, plink, small)
    require(result["small"]["screen_sha256"] == result["ordinary"]["screen_sha256"],
            "GEUVADIS screen changed with small-sample correction")
    for name, status, flags in [("missing", 3, ["--bfile", "absent"]),
                                ("invalid", 2, ["--bfile", "panel", "--cutoff", "3"])]:
        dest = folder / name
        run([*command, "--out", dest, *flags], folder, status)
        require(("SKIP3" if status == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text(),
                "Missing recovery instructions")
        require(not (dest / "het.tsv").exists(), "Partial report on skip or failure")
    result["negative"] = [3, 2]
    (folder / "comparison.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(result["markers"], result["ordinary"], result["controls"]["matched_java_rows"])


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as e:
        print(f"SKIP3. Restore {e.filename} and retry in a new directory.", file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print(f"FAIL2. {e}. Check versions and inputs. Use a new work directory.", file=sys.stderr)
        sys.exit(2)
