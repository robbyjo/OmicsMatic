# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare VerifyBamID 1.x and VerifyBamID2 with their original Linux builds on external human controls.

This script operates offline on prepared inputs. Keep the working tree and all outputs private.
See docs/literature/gwas-models/VERIFYBAMID.md for layout and limitations.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys

TOOLS = Path(__file__).resolve().parent.parent
PINS = {
    "verifybamid/1.1.1/bin/verifyBamID": "480dba52d3ccf2b1f7823a511a9771ad7cce34b8e70f2e3bec353eb0524f7995",
    "verifybamid/1.1.3/bin/verifyBamID": "d87c34e94633661100564158086710fd4daa6effbd5995da94e7408c2ea159a9",
    "verifybamid2/2.0.1/bin/VerifyBamID": "d7f90ed995ea756ed29cc962a6ed1cf9bf9eaf7eb7f5a46d1a3898c49621d1f1",
    "verifybamid2/2.0.1-system-htslib/bin/VerifyBamID": "2d1e9e6a31100f4a871be366100ebabcaac94997ac1976873575f14c88c1faba",
}


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["work", "bam", "runtime", "out", "jar"]:
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--stage", choices=["controls", "hgdp"], required=True)
    a = parser.parse_args()
    if not __debug__:
        parser.error("Use standard Python without -O or PYTHONOPTIMIZE.")
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    w, bam, rt, dest, jar = (p.resolve() for p in (a.work, a.bam, a.runtime, a.out, a.jar))
    dest.mkdir(parents=True)
    for f, expected in PINS.items():
        check(sha(rt/f) == expected, "Unexpected executable "+f)
    release, source = [rt/p for p in PINS if p.startswith("verifybamid2/")]

    def run(name, cmd, code=0):
        with (dest/(name+".log")).open("wb") as log:
            p = subprocess.run(cmd, stdout=log, stderr=log, cwd=dest, timeout=1500)
        check(p.returncode == code, f"Expected exit {code}, received {p.returncode}. Read {name}.log")

    def script(name, *args):
        run(name, [sys.executable, "-B", TOOLS/(name+".py"), *args])

    def omni():
        folder = dest/"omni"
        for v in ("1.1.1", "1.1.3"):
            for mode in ("site", "self", "best"):
                prefix = dest/(v+"-"+mode)
                run(prefix.name, [rt/"verifybamid"/v/"bin/verifyBamID", "--noPhoneHome", "--vcf",
                                  w/"omni/NA12878-omni-exome.vcf", "--bam", bam, "--"+mode,
                                  "--ignoreRG", "--out", prefix])
                for suffix in ["selfSM", "depthSM"]+(["bestSM"] if mode == "best" else []):
                    historical = w/"omni/stock"/v/mode/("verify."+suffix)
                    check(sha(historical) == sha(Path(str(prefix)+"."+suffix)), "Changed original "+suffix)
        script("verifybamid_array_compare", "--stage", w/"omni", "--bam", bam, "--jar", jar,
               "--runtime-root", rt/"verifybamid", "--out", folder)
        report = load(folder/"results.json")
        same = sum(t["identical_table_bytes"] for r in report["runs"] for t in r["checks"].values())
        check(same == report["comparisons"] == 28, "Exome and chip table mismatch")
        return dict(identical_tables=same, runs=len(report["runs"]))

    def mixtures():
        folder = dest/"mixtures"
        for sub in ["public", "mixtures"]:
            shutil.copytree(w/"mixtures"/sub, folder/sub)
        for f in ["NATIVE-REFERENCES.json", "input-provenance.json"]:
            shutil.copyfile(w/"mixtures"/f, folder/f)
        script("verifybamid_native_controls", "compare", "--work", folder, "--jar", jar,
               "--runtimes", rt/"verifybamid")
        report = load(folder/"NATIVE-CONTROLS.json")
        check(report["summary_fields"] == report["exact_displayed_summary_fields"] == 912,
              "First-generation native comparison changed")
        check(report["depth_rows"] == 4718 and report["pairwise_direct_native_comparisons"] == 38,
              "Depth checks incomplete")
        return {k: report[k] for k in ["pairwise_direct_native_comparisons", "depth_rows", "summary_fields",
                                      "exact_displayed_summary_fields", "no_observations"]}

    def example():
        script("verifybamid2_original_example", "--example", w/"example", "--release", release,
               "--source-build", source, "--jar", jar, "--out", dest/"example", "--receipt", dest/"example.json")
        result = {}
        for build, row in load(dest/"example.json")["cases"].items():
            result[build] = {k: row[k] for k in ["accepted_direct", "accepted_packaged",
                                                 "zero_exit_direct_and_package_fully_compared"]}
        compiled = result["unmodified_source_system_htslib"]
        check(compiled["accepted_direct"] == compiled["accepted_packaged"] == 3,
              "Incomplete HG00098 source controls")
        return result

    def java(name, code, *args):
        folder = dest/name
        run(name, ["java", "-Xmx2g", "-jar", jar, *args, "--out", folder, "--no-config", "--no-log"], code)
        if code:
            check((folder/"WARNINGS.md").is_file() and not list(folder.glob("result.*")) and
                  not (folder/"decisions.tsv").exists() and not (folder/"selfSM.tsv").exists(),
                  "Missing warning or exposed failure output for "+name)
        return folder

    def diagnostics():
        sample = dest/"boundary.selfSM"
        header = "#SEQ_ID\tFREEMIX\tFREELK0\tFREELK1\n"
        sample.write_text(header+"a\t0.0299999999999999999\t1\t2\nb\t0.03\t1\t2\n"
                          "c\t0.0300000000000000001\t1\t2\nd\tNA\t1\t2\ne\t0\t0\t0\n")
        folder = java("boundary", 0, "verifybamid2", "filter", "--input", sample)
        decisions = [r["decision"] for r in rows(folder/"decisions.tsv")]
        check(decisions == ["retain", "retain", "exclude", "unavailable", "unavailable"]
              and (folder/"WARNINGS.md").is_file(), "Decimal or missing estimate handling changed")
        bad = dest/"duplicate.selfSM"
        bad.write_text(header+"a\t0\t1\t2\na\t0\t1\t2\n")
        java("duplicate", 2, "verifybamid2", "filter", "--input", bad)
        java("absent", 3, "verifybamid2", "filter", "--input", dest/"absent.selfSM")
        java("missing-first", 3, "verifybamid", "estimate-original", "--bam", bam,
             "--vcf", w/"omni/NA12878-omni-exome.vcf", "--executable", dest/"missing")
        java("missing-second", 3, "verifybamid2", "estimate-original", "--bam", w/"example/test.bam",
             "--reference", w/"example/chr20.fa.gz", "--svd-prefix", w/"example/hapmap_3.3.b37.dat",
             "--executable", dest/"missing")
        return dict(decisions=decisions, unavailable_runs=3, invalid_runs=1)

    def fixed():
        # An archived upstream grid. For new inputs regenerate the grid from the tagged C++ evaluator.
        prefix = w/"fixed/wes/sites"
        pileup = w/"fixed/wes/stock.Pileup"
        cases = [("shared", "0,0", "0,0", ".03", "all"),
                 ("different", "0.012,-0.016", "-0.009,0.018", ".13", "source"),
                 ("reversed", "-0.009,0.018", "0.012,-0.016", ".87", "source"),
                 ("shared-source", "0,0", "0,0", ".03", "source")]
        errors, controls = [], {}
        for name, contaminant, intended, alpha, policy in cases:
            label = "WES-chr20-"+name
            original = w/"fixed/qualification-final"/label/"source.tsv"
            controls[label] = sha(original)
            grid = {round(float(r["alpha"]), 4): float(r["negative_log_likelihood"]) for r in rows(original)}
            check(len(grid) == 101, "Incomplete original likelihood grid")
            folder = java(label, 0, "verifybamid2", "likelihood", "--pileup", pileup,
                          "--sites-bed", str(prefix)+".bed", "--sites-ud", str(prefix)+".UD",
                          "--sites-mu", str(prefix)+".mu", "--intended-pcs", intended,
                          "--contaminant-pcs", contaminant, "--alpha", alpha, "--depth-policy", policy)
            fit, = rows(folder/"likelihood.tsv")
            profile = rows(folder/"profile.tsv")
            check(len(profile) == 51 and int(fit["panel_sites"]) == 2613, "Profile or panel mismatch")
            errors.extend(abs(float(r["negative_log_likelihood"])-grid[round(float(r["alpha"]), 4)])
                          for r in profile)
            errors.extend([abs(float(fit["negative_log_likelihood"])-grid[float(alpha)]),
                           abs(float(fit["null_negative_log_likelihood"])-grid[0])])
        check(all(e <= 2e-5 for e in errors), "Fixed-ancestry likelihood error exceeds 2e-5")
        return dict(profiles=len(cases), values=len(errors), maximum_absolute_error=max(errors),
                    control_sha256=controls, pileup_sha256=sha(pileup))

    def hgdp():
        output = dest/"source"
        script("verifybamid2_hgdp_source", "--stage", w, "--stock", source, "--jar", jar, "--output", output)
        result = load(output/"source-sensitivity.private.json")
        check(result["counts"] == {"verified": 10}, "Source-build comparison incomplete")
        counts = result["filter"]
        observed = sum(Decimal(r["freemix"]) > Decimal(".03") for r in result["outcomes"])
        check(observed == counts["exclude"] == 8 and counts["retain"] == 2, "Unexpected HGDP decisions")
        return dict(tables=sum(len(r["comparisons"]) for r in result["outcomes"]),
                    samples=len(result["outcomes"]), excluded=observed, retained=counts["retain"],
                    observations=sum(r["observations"] for r in result["outcomes"]),
                    asset_successes=sum(r["stock_asset_succeeded"] for r in result["outcomes"]))

    jobs = [omni, mixtures, example, diagnostics, fixed] if a.stage == "controls" else [hgdp]
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = {job.__name__: r for job, r in zip(jobs, pool.map(lambda f: f(), jobs))}
    report = dict(jar_sha256=sha(jar), checker_sha256=sha(Path(__file__)), results=results)
    (dest/"aggregate.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
