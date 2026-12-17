# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the packaged INCOMMON posterior on independent quadrature and public fits."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

COMMIT = "9255146e1d667c168bd0ac777889b939b26f70d4"
SOURCES = {
    "inst/cmdstan/model.stan": ("stan.txt", "ee7e35433d2db9af1402334a24ed3da338a7267a0a7b5be43f7977fb6016e4ff"),
    "R/classify.R": ("classify.R", "07e4555a5cdb2c1735125743793c64464d0fd2c1f355a51ef2f17b79b430fbfc"),
    "R/utils_new.R": ("utils_new.R", "13c8f3981f4c8ed7f1228c7a8c41817912117b35c0d0ecdddacf378482e7bb69"),
    "data/MSK_PAAD_output.rda": ("MSK_PAAD_output.rda", "6be11af1eab54b394ab7f7bb63e1978dde1537572e90077ef85f5792c778ed8a"),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda: f.read(1 << 20), b""):
            h.update(data)
    return h.hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def one(path):
    item, = rows(path)
    return item


def number(row, key):
    x = float(row[key])
    check(math.isfinite(x), f"Nonfinite {key}")
    return x


def checked_fit(folder, name, states):
    summary = one(folder / "sample.tsv")
    calls = rows(folder / "calls.tsv")
    obs = rows(folder.parent / (name + ".counts"))
    check(len(calls) == len(obs) == int(summary["mutations"]), "Mutation count changed")
    check(0 < number(summary, "purity_mean") < 1 and 0 < number(summary, "purity_median") < 1
          and number(summary, "eta_mean") > 0 and number(summary, "eta_median") > 0, "Invalid fit")
    table = rows(folder / "states.tsv")
    keys = [(str(k), str(m)) for k in range(1, states+1) for m in range(1, k+1)]
    check(len(table) == len(keys)*len(obs), "Missing state")
    for i, (mutation, call) in enumerate(zip(obs, calls)):
        group = table[i*len(keys):(i+1)*len(keys)]
        check([(r["k"], r["m"]) for r in group] == keys, "Unexpected state order")
        for r in group + [call]:
            check(r["mutation"] == mutation["mutation"] and r["sample"] == mutation["sample"]
                  and r["sample"] == summary["sample"], "Unexpected sample or mutation")
            check(0 <= number(r, "probability") <= 1, "Invalid state probability")
        check(abs(sum(float(r["probability"]) for r in group)-1) < 1e-12, "Unnormalized mass")
        best = max(group, key=lambda r: float(r["probability"]))
        check((best["k"], best["m"], best["probability"]) ==
              (call["map_k"], call["map_m"], call["probability"]), "Wrong state call")
    return summary, calls, table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("java", "jar", "rscript", "source", "work", "receipt"):
        parser.add_argument("--"+opt, type=Path, required=True)
    args = parser.parse_args()
    source = args.source.resolve()
    jar = args.jar.resolve()
    base = args.work.resolve()
    check(not args.receipt.exists(), "Choose a new receipt")
    ref = Path(__file__).with_name("reference.R").resolve()
    pinned = {}
    for path, (alias, expected) in SOURCES.items():
        candidate = source / path
        if not candidate.is_file():
            candidate = source / alias
        check(digest(candidate) == expected, "Expected unmodified " + path + " from " + COMMIT)
        pinned[path] = candidate
    base.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, TMP=str(base), TEMP=str(base), TMPDIR=str(base), R_USER=str(base),
               LANG="C", LC_ALL="C")
    report = dict(tool="incommon", jar_sha256=digest(jar), verifier_sha256=digest(Path(__file__)),
                  reference_sha256=digest(ref), upstream_commit=COMMIT, cmdstan_executed=False,
                  upstream_sha256={k: v[1] for k, v in SOURCES.items()})
    subprocess.run([args.rscript.resolve(), "--vanilla", ref, pinned["data/MSK_PAAD_output.rda"]],
                   cwd=base, env=env, check=True, timeout=180)

    def run(name, nodes=4096, expected=0):
        options = one(base / (name+".options"))
        directory = base / f"{name}-{nodes}-{expected}"
        counts = base / (name+".counts")
        if expected:
            counts = base / f"failure-{expected}.counts"
            if expected == 2:
                counts.write_text("sample\tmutation\tDP\tNV\ns\tv1\t1\t2\n", encoding="utf8")
        cmd = [args.java.resolve(), "-jar", jar, "incommon", "fit", "--counts", counts,
               "--prior", base / (name+".prior"), "--purity", options["purity"],
               "--purity-error", options["error"], "--alpha-eta", options["shape"],
               "--beta-eta", options["rate"], "--k-max", options["maximum"],
               "--nodes", str(nodes), "--out", directory, "--no-config", "--no-log"]
        p = subprocess.run(cmd, cwd=base, env=env, capture_output=True, timeout=180)
        check(p.returncode == expected, f"{directory.name} exit {p.returncode}, expected {expected}. "
              + p.stderr.decode(errors="replace")[-800:])
        status = {0: "completed-with-warnings", 3: "skipped", 2: "failed"}[expected]
        result = json.loads((directory / "analysis-status.json").read_bytes())
        check(result == {"exit_code": expected, "status": status}, "Inconsistent status")
        warnings = (directory / "WARNINGS.md").read_text(encoding="utf8")
        marker = {0: "quadrature", 3: "SKIP3", 2: "FAIL2"}[expected]
        check(marker in warnings, "Missing warning or remediation")
        if expected:
            check(marker.encode() in p.stdout+p.stderr and not list(directory.glob("*.tsv")),
                  "No prominent failure or partial results left behind")
            check(("Restore" if expected == 3 else "NV <= DP") in warnings, "Wrong failure reason")
            return expected
        return checked_fit(directory, name, int(options["maximum"]))

    summary, _, fitted = run("oracle")
    truth = one(base / "oracle.summary")
    golden = rows(base / "oracle.states")
    check([(r["mutation"], r["k"], r["m"]) for r in golden] ==
          [(r["mutation"], r["k"], r["m"]) for r in fitted], "Oracle keys differ")
    errors = {k: abs(number(summary, k)-number(truth, k)) for k in truth}
    errors["state_probability"] = max(abs(number(a, "probability")-number(b, "probability"))
                                      for a, b in zip(fitted, golden))
    for key, value in errors.items():
        check(value < (1e-5 if key == "purity_median" else 1e-8), "Failed R oracle for "+key)
    report["oracle"] = dict(joint_assignments=27, comparisons=len(fitted), absolute_errors=errors)

    total = matches = 0
    purity = eta = stability = median_change = 0.0
    for i in range(1, 6):
        name = f"example{i}"
        summary, calls, fitted = run(name)
        refined, _, dense = run(name, nodes=8192)
        stability = max(stability, max(abs(number(a,"probability")-number(b,"probability"))
                                       for a,b in zip(fitted, dense)))
        median_change = max(median_change, abs(number(summary,"purity_median")-number(refined,"purity_median")))
        golden = rows(base / (name+".calls"))
        check([r["mutation"] for r in calls] == [r["mutation"] for r in golden], "Call order changed")
        total += len(golden)
        matches += sum((a["map_k"],a["map_m"]) == (b["map_k"],b["map_m"]) for a,b in zip(calls,golden))
        truth = one(base / (name+".summary"))
        purity = max(purity, abs(number(summary,"purity_median")-number(truth,"purity_median")))
        eta = max(eta, abs(number(summary,"eta_median")/number(truth,"eta_median")-1))
    check(matches == total == 16, "Published state calls differ")
    check(purity < .01 and eta < .01, "Public fit median error exceeds regression bounds")
    check(stability < 1e-7 and median_change < 1e-4, "Grid refinement check failed")
    report["public_fits"] = dict(samples=5, mutations=total, map_matches=matches,
                                 max_absolute_purity_median_error=purity, max_relative_eta_median_error=eta,
                                 max_state_probability_change=stability, max_purity_median_change=median_change,
                                 nodes=[4096,8192])
    report["missing_exit"] = run("oracle", expected=3)
    report["invalid_exit"] = run("oracle", expected=2)
    check(digest(jar) == report["jar_sha256"], "JAR changed during verification")
    for key, file in pinned.items():
        check(digest(file) == SOURCES[key][1], "Reference changed during verification")
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    with args.receipt.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print(f"Verified INCOMMON. {matches}/{total} published calls matched. "
          "The CmdStan comparison used saved public fits.")


if __name__ == "__main__":
    main()
