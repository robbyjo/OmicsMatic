# SPDX-License-Identifier: GPL-3.0-or-later
"""Reproduce and verify the native R051 partition and locus comparison."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import study


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def verify(java, jar, refs, out):
    original = sha(jar)
    out.mkdir()
    codes, tables = {}, {}

    def run(label, args, expected=0):
        dest = out / label
        proc = subprocess.run([java, "-Xmx512m", "-jar", jar, "lava", *args,
                               "--out", dest, "--no-config"], capture_output=True)
        check(proc.returncode == expected, f"{label}: {proc.returncode}, {proc.stderr[-700:]!r}")
        codes[label] = proc.returncode
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        check(status["exit_code"] == expected and not (dest / "work").exists(), label)
        tables[label] = {p.name: sha(p) for p in sorted(dest.glob("*.tsv"))}
        if expected:
            msg = "SKIP3" if expected == 3 else "FAIL2"
            check(msg.encode() in proc.stderr and msg in (dest / "WARNINGS.md").read_text(encoding="utf-8")
                  and not tables[label], f"Missing warning or partial results for {label}")
        return dest

    panels = {"nonpar": "1000G_EUR_full_female_chrX", "par1": "1000G.sex.combine.eur.PAR1",
              "par2": "1000G.sex.combine.eur.PAR2"}
    args = ["r051"]
    for region, name in panels.items():
        run(region, ["partition", "--ref-prefix", refs / name], 3 if region == "par2" else 0)
        args.extend(["--"+region, refs / name])
    audit = study.verify(refs, out/"nonpar", out/"par1", out/"par2")
    loc = refs / "locdef.locfile.eur.complete.par1.par2"
    joint = run("joint", args + ["--loci", loc])
    for region in ("nonpar", "par1"):
        for name, h in tables[region].items():
            check(tables["joint"][region+"-"+name] == h, f"{region} differs in combined analysis")
    check(not (joint / "par2-blocks.tsv").exists(), "Unobserved PAR2 partition")
    rows = table(joint / "verified-X.tsv")[1:]
    check([r[:4] for r in rows] == [r for r in table(loc)[1:] if r[1]=="23"], "X intervals")
    check([r[4] for r in rows] == ["computed_PAR1"]*4+["computed_nonPAR"]*71+["supplied_PAR2"],
          "Incorrect origin for a chromosome X interval")
    ratios = table(joint / "influence.tsv")[1:]
    for row, key, basis in zip(ratios, ("complete_archive", "article_excluding_MHC"),
                               ("complete_file", "reported_excluding_MHC"), strict=True):
        v = audit[key]
        check(row[:3] == [basis, str(v["x_blocks"]), str(v["autosomal_blocks"])], "Counts")
        expected = [v["phi"]] + [v["expected_XI"][model][sex] for model in ("X=AA", "X=A")
                                 for sex in ("male", "female", "combined")]
        for x, y in zip(row[3:], expected, strict=True):
            check(math.isclose(float(x), y, rel_tol=1e-14), "Unexpected ratio")
    check("2,479" in (joint / "WARNINGS.md").read_text(encoding="utf-8"), "Missing MHC caveat")
    run("missing", ["partition","--ref-prefix",out/"absent"], 3)
    run("invalid", ["partition","--ref-prefix",refs/panels["par1"],"--maf","0.5"], 2)
    check(sha(jar) == original, "Package changed")
    result = dict(status="PASS", jar_sha256=original, paper=audit, exit_codes=codes, tables=tables,
                  command_count=len(codes), verified_intervals=len(rows), ratios=ratios)
    (out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar","refs","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    try:
        result = verify(**vars(args))
        print(f"Verified {result['verified_intervals']} chromosome X intervals. See {args.out / 'comparison.json'}")
    except (ValueError, OSError, ImportError, csv.Error) as exc:
        parser.exit(2, f"FAIL2. {exc}\nCheck the pinned study files, JAR, Java runtime and pypdf installation.\n")
